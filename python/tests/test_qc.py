"""qc.py on its own: the per-chromosome QC table (chrom_qc) and the derived columns of the merged table (finalize_qc),
on hand-built fragment arrays with known answers and on a fresh scan of the synthetic BAM (conftest.py)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from conftest import CELL_A, CELL_B
from lasco.bam import (F_BLACKLIST, F_HAS_SA, F_MAPQ60, F_PEAK, F_PIECE_MULTI, F_TRF, FLAG_BITS, LOOP_COUNTERS,
                       MAPQ_BUCKETS, ChromFragments, LoopCounters, flag_fragments, scan_chrom)
from lasco.qc import chrom_qc, finalize_qc

CELLS = ["c1", "c2", "c3"]
BASE_COLS = (LOOP_COUNTERS + MAPQ_BUCKETS + ["n_clean"] + [f"n_{k}" for k in FLAG_BITS]
             + ["n_short_lt300", "n_long_ge1000", "span_sum", "n_peak_clean"])
HAP_COLS = ["n_hapA", "n_hapB", "n_hap_ambig", "n_snp_obs"]


def frags(cell, start, end, flags, hap, nsnp):
    n = len(cell)
    return ChromFragments(chrom="chr1", length=1_000_000, cell=np.array(cell, dtype=np.int32),
                          start=np.array(start, dtype=np.int64), end=np.array(end, dtype=np.int64),
                          strand=np.zeros(n, dtype=np.int8), mapq=np.full(n, 60, dtype=np.uint8),
                          flags=np.array(flags, dtype=np.uint16), piece=np.zeros(n, dtype=np.int32),
                          npieces=np.ones(n, dtype=np.int32), read_id=np.arange(n, dtype=np.uint64),
                          hap=np.array(hap, dtype=np.int8), nsnp=np.array(nsnp, dtype=np.int16),
                          ps=np.full(n, -1, dtype=np.int64))


def counters(per_cell, mapq_hist):
    pc = np.array(per_cell, dtype=np.int64)
    return LoopCounters(len(pc), pc, np.array(mapq_hist, dtype=np.int64))


# c1: f0 [0, 200) MAPQ60 + peak, hapA, 2 SNPs; f1 [1000, 2500) MAPQ60 + SA, hapB, 1 SNP; f2 [5000, 5400) blacklist +
#     peak, ambiguous, 1 SNP (not clean). c2: f3 [100, 1100) TRF + MAPQ60, no SNP. c3: no fragment.
FR = frags(cell=[0, 0, 0, 1], start=[0, 1000, 5000, 100], end=[200, 2500, 5400, 1100],
           flags=[F_MAPQ60 | F_PEAK, F_MAPQ60 | F_HAS_SA, F_BLACKLIST | F_PEAK, F_TRF | F_MAPQ60],
           hap=[1, 2, 3, 0], nsnp=[2, 1, 1, 0])
# LOOP_COUNTERS: n_records, n_secondary, n_supplementary, n_duplicate, n_primary, n_mapq_fail, n_pass, n_qcfail
CTR = counters([[5, 0, 1, 0, 4, 1, 3, 0], [2, 1, 0, 0, 1, 0, 1, 0], [2, 0, 0, 1, 0, 0, 0, 1]],
               [[1, 0, 0, 3], [0, 0, 0, 1], [0, 0, 0, 0]])


def test_chrom_qc_columns_and_known_counts():
    q = chrom_qc(FR, CTR, CELLS)
    assert list(q.columns) == BASE_COLS + HAP_COLS
    assert list(q.index) == CELLS and q.index.name == "cell"
    # the loop counters and the MAPQ histogram are copied per cell
    assert q[LOOP_COUNTERS].to_numpy().tolist() == CTR.per_cell.tolist()
    assert q[MAPQ_BUCKETS].to_numpy().tolist() == CTR.mapq_hist.tolist()
    expect = {
        "c1": dict(n_clean=2, n_blacklist=1, n_peak=2, n_peak_clean=1, n_mapq60=2, n_has_SA=1, n_trf=0, n_piece_multi=0,
                   n_centromere=0, n_short_lt300=1, n_long_ge1000=1, span_sum=1700, n_hapA=1, n_hapB=1, n_hap_ambig=1,
                   n_snp_obs=4),
        "c2": dict(n_clean=1, n_blacklist=0, n_peak=0, n_peak_clean=0, n_mapq60=1, n_has_SA=0, n_trf=1, n_piece_multi=0,
                   n_centromere=0, n_short_lt300=0, n_long_ge1000=1, span_sum=1000, n_hapA=0, n_hapB=0, n_hap_ambig=0,
                   n_snp_obs=0),
    }
    for cell, e in expect.items():
        assert q.loc[cell, list(e)].to_dict() == e, cell
    # a cell without fragments: all fragment columns 0
    assert (q.loc["c3", BASE_COLS[len(LOOP_COUNTERS) + len(MAPQ_BUCKETS):] + HAP_COLS] == 0).all()
    # integer columns throughout (span_sum and n_snp_obs come from weighted bincounts)
    assert all(np.issubdtype(t, np.integer) for t in q.dtypes)


def test_chrom_qc_without_hap_counts_and_without_fragments():
    q = chrom_qc(FR, CTR, CELLS, hap_counts=False)
    assert list(q.columns) == BASE_COLS
    assert q.equals(chrom_qc(FR, CTR, CELLS)[BASE_COLS])
    # no passing fragment on the chromosome: one row per cell, the counters kept, every fragment column 0
    empty = frags([], [], [], [], [], [])
    q0 = chrom_qc(empty, CTR, CELLS)
    assert list(q0.columns) == BASE_COLS + HAP_COLS and len(q0) == 3
    assert q0["n_records"].tolist() == [5, 2, 2]
    assert (q0[["n_clean", "span_sum", "n_peak_clean", "n_snp_obs"] + [f"n_{k}" for k in FLAG_BITS]] == 0).all().all()


def test_chrom_qc_piece_and_length_boundaries():
    # lengths 299 / 300 and 999 / 1000 sit on the class boundaries (< 300 short, >= 1000 long); a multi-piece read
    fr = frags(cell=[0, 0, 0, 0], start=[0, 0, 0, 0], end=[299, 300, 999, 1000],
               flags=[0, 0, F_PIECE_MULTI, F_PIECE_MULTI | F_BLACKLIST], hap=[0, 0, 0, 0], nsnp=[0, 0, 0, 0])
    q = chrom_qc(fr, counters([[4, 0, 0, 0, 4, 0, 4, 0]], [[0, 0, 0, 4]]), ["c1"])
    assert q.loc["c1", "n_short_lt300"] == 1
    assert q.loc["c1", "n_long_ge1000"] == 0          # the 1000 bp fragment is blacklisted: not clean
    assert q.loc["c1", "n_piece_multi"] == 2 and q.loc["c1", "n_clean"] == 3
    assert q.loc["c1", "span_sum"] == 299 + 300 + 999


def test_finalize_qc_derived_columns():
    q = chrom_qc(FR, CTR, CELLS, hap_counts=False)
    before = q.copy()
    f = finalize_qc(q, {"chrM": np.array([1, 0, 0]), "chrX": np.array([2, 1, 0])}, peaks_given=True)
    pd.testing.assert_frame_equal(q, before)                      # the input is not modified
    assert "n_peak_clean" not in f                                # the FRiP numerator is not written
    assert f["n_pass_chrM"].tolist() == [1, 0, 0] and f["n_pass_chrX"].tolist() == [2, 1, 0]
    assert f["n_pass_chrY"].tolist() == [0, 0, 0]                 # a chromosome not extracted: 0
    c1, c2, c3 = (f.loc[c] for c in CELLS)
    assert c1["frac_duplicate"] == 0 and c3["frac_duplicate"] == 1   # c3: one duplicate, no primary
    assert c1["frac_mapq60"] == pytest.approx(2 / 3) and c2["frac_mapq60"] == 1
    assert c1["frac_has_SA"] == pytest.approx(1 / 3) and c1["frac_blacklist"] == pytest.approx(1 / 3)
    assert c1["frac_piece_multi"] == 0
    assert c1["mean_span"] == pytest.approx(850) and c2["mean_span"] == 1000
    assert c1["frac_chrM"] == pytest.approx(1 / 3) and c2["frac_chrM"] == 0
    assert c1["frip"] == pytest.approx(1 / 2) and c2["frip"] == 0       # clean peak fragments / clean fragments
    # c3 has no passing and no clean fragment: the per-pass and per-clean fractions are NaN, not 0
    for k in ("frac_mapq60", "frac_has_SA", "frac_piece_multi", "frac_blacklist", "mean_span", "frac_chrM", "frip"):
        assert np.isnan(c3[k]), k
    # no peaks given: no frip column
    g = finalize_qc(q, {}, peaks_given=False)
    assert "frip" not in g and "n_peak_clean" not in g
    assert (g[["n_pass_chrM", "n_pass_chrX", "n_pass_chrY"]] == 0).all().all()


def test_finalize_qc_without_duplicates_or_primaries_and_legacy_partials():
    q = chrom_qc(FR, CTR, CELLS, hap_counts=False)
    q.loc["c3", ["n_duplicate", "n_primary"]] = 0
    assert np.isnan(finalize_qc(q, {}, peaks_given=True).loc["c3", "frac_duplicate"])
    # a table without n_peak_clean (partials written before it): FRiP falls back to n_peak / n_clean
    old = q.drop(columns="n_peak_clean")
    f = finalize_qc(old, {}, peaks_given=True)
    assert f.loc["c1", "frip"] == pytest.approx(2 / 2)
    assert "n_peak" in f


def test_chrom_qc_on_a_scan_matches_the_extract_partial(extracted, bam, genome):
    """chrom_qc of a fresh scan of chr1 (masks flagged as `extract` flags them) is the partial's qc.tsv; the counter
    identities hold per cell, and the CELL_A facts of the conftest docstring."""
    from lasco.bins import read_bed_intervals, read_centromere
    part = Path(extracted) / "partials" / "chr1"
    cells = (part / "cells.txt").read_text().split()
    fr, ctr = scan_chrom(str(bam), "chr1", cells)
    flag_fragments(fr, read_bed_intervals(str(genome / "blacklist.bed"), "chr1"),
                   read_bed_intervals(str(genome / "trf.bed"), "chr1"), read_centromere(str(genome / "centromeres.tsv"), "chr1"),
                   read_bed_intervals(str(genome / "peaks.bed"), "chr1"))
    q = chrom_qc(fr, ctr, cells, hap_counts=False)
    ref = pd.read_csv(part / "qc.tsv", sep="\t", index_col=0)
    pd.testing.assert_frame_equal(q, ref, check_dtype=False)
    # record accounting: every record is secondary, supplementary, duplicate, QC-fail or primary; primaries pass or
    # fail MAPQ; passing records are the fragments, clean or blacklisted; the MAPQ histogram counts the primaries
    assert (q["n_records"] == q[["n_secondary", "n_supplementary", "n_duplicate", "n_qcfail", "n_primary"]].sum(axis=1)).all()
    assert (q["n_primary"] == q["n_mapq_fail"] + q["n_pass"]).all()
    assert (q["n_pass"] == q["n_clean"] + q["n_blacklist"]).all()
    assert (q["n_primary"] == q[MAPQ_BUCKETS].sum(axis=1)).all()
    assert q["n_pass"].sum() == len(fr)
    a = q.loc[CELL_A]
    assert a["n_records"] == 22 and a["n_qcfail"] == 1 and a["n_pass"] == 17 and a["n_mapq_fail"] == 1
    assert a["n_blacklist"] == 1 and a["n_trf"] == 1 and a["n_has_SA"] == 1 and a["n_piece_multi"] == 2
    assert a["n_peak"] == 1 and a["n_peak_clean"] == 1               # a only: b starts at the peak's end (half-open)
    assert a["n_short_lt300"] == 2                                    # m (200), o (250)
    assert q.loc[[c for c in cells if c.startswith(CELL_B)][0], "n_pass"] == 2   # v, w


def test_chrom_qc_hap_counts_on_the_snp_reads(bam, vcf):
    """chr2: R1 (CELL_A) votes A on 3 SNPs, R2 (CELL_B) votes B on 2; R3 (low BQ), R4 (deletion) and R5 (other base)
    give no SNP observation."""
    from lasco.alleles import AlleleAccumulator, load_snps
    cells = [CELL_A, CELL_B]
    acc = AlleleAccumulator(load_snps(str(vcf), "chr2", phased=True))
    fr, ctr = scan_chrom(str(bam), "chr2", cells, alleles=acc)
    q = chrom_qc(fr, ctr, cells)
    assert q.loc[CELL_A, HAP_COLS].tolist() == [1, 0, 0, 3]
    assert q.loc[CELL_B, HAP_COLS].tolist() == [0, 1, 0, 2]
    assert q["n_pass"].sum() == len(fr)
