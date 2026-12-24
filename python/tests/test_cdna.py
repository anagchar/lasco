"""alleles-cdna / merge-cdna: the cDNA allele layer on a small synthetic cDNA BAM (expected counts in `cdna_bam`)."""
from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from conftest import CELL_A, CELL_B, qpos_of, sample_args, write_bam, write_vcf
from lasco.cli import main
from lasco.writers import load_csr_dict

GEX_A = "TTTTGGGGCCCCAAAA"   # GEX barcode of CELL_A (barcode map)
GEX_B = "ACGTACGTACGTACGT"   # GEX barcode of CELL_B
GEX_X = "GTGTGTGTGTGTGTGT"   # not in the map, not a listed cell


@pytest.fixture(scope="module")
def cdna_vcf(tmp_path_factory):
    """chr2 SNPs (1-based): 1001 A>G 0|1 PS1000; 1501 C>T 1|0 PS1000; 2001 G>A 0/1 (unphased); 3001 A>C 0|1 PS3000
    (other phase set, same 100 kb bin); 150201 G>A 0|1 PS1000 (same phase set, next bin)."""
    rows = [("chr2", 1001, "A", "G", "PASS", ["0|1:1000"]), ("chr2", 1501, "C", "T", "PASS", ["1|0:1000"]),
            ("chr2", 2001, "G", "A", "PASS", ["0/1:."]), ("chr2", 3001, "A", "C", "PASS", ["0|1:3000"]),
            ("chr2", 150201, "G", "A", "PASS", ["0|1:1000"])]
    return write_vcf(tmp_path_factory.mktemp("cdna_vcf") / "snps.vcf", rows)


@pytest.fixture(scope="module")
def barcode_map(tmp_path_factory):
    p = tmp_path_factory.mktemp("cdna_map") / "barcode_mapping.tsv"
    p.write_text(f"index\tatac_barcode\trna_barcode\n0\t{CELL_A}-1\t{GEX_A}-1\n1\t{CELL_B}-1\t{GEX_B}-1\n")
    return p


@pytest.fixture(scope="module")
def cdna_bam(tmp_path_factory):
    """Reads on chr2 (CB = GEX barcode unless stated, UB = UMI). Expected after UMI collapse:

      CELL_A  U1 "AAAA": two reads [900,1600): SNP 1001 ref (hap A), 1501 alt T (hap A)      -> one molecule, vote A
              U2 "CCCC": spliced 200M149000N800M from 900: 1001 alt (B), 1501 inside the intron (not observed),
                         150201 alt (B)                                                    -> votes B in bins 0 and 1
              U3 "GGGG": two reads, 1001 ref and alt: a tie, no call
              no-UMI read, duplicate, QC-fail, MAPQ 10 reads: skipped
      CELL_B  U4 "AAAA" (same UMI as U1, other cell): [950,3100): 1001 alt (B), 1501 ref (B), 2001 ref (unphased),
                         3001 ref (A, phase set 3000)                                       -> B (PS1000), A (PS3000)
              U5 "TTTT": [950,1600): 1001 ref (A), 1501 ref (B)                             -> a tie, no vote
              U6 "DDDD": CB = the ATAC barcode itself (not in the map): 1001 ref (A)        -> vote A
      GEX_X  one read (unmapped barcode)
    DP / AD: CELL_A 1001 2 / 1, 1501 1 / 1, 150201 1 / 1; CELL_B 1001 3 / 1, 1501 2 / 0, 2001 1 / 0, 3001 1 / 0."""
    d = tmp_path_factory.mktemp("cdna_bam")
    U = lambda u: [("UB", u)]
    sp = "200M149000N800M"
    specs = [
        (("u1a", "chr2", 900, "700M"), dict(cb=GEX_A, bases={600: "T"}, tags=U("AAAA"))),
        (("u1b", "chr2", 900, "700M"), dict(cb=GEX_A + "-1", bases={600: "T"}, tags=U("AAAA"))),
        (("u2", "chr2", 900, sp), dict(cb=GEX_A, bases={qpos_of(sp, 900, 1000): "G", qpos_of(sp, 900, 150200): "A"},
                                       tags=U("CCCC"))),
        (("u3a", "chr2", 950, "150M"), dict(cb=GEX_A, tags=U("GGGG"))),
        (("u3b", "chr2", 950, "150M"), dict(cb=GEX_A, bases={50: "G"}, tags=U("GGGG"))),
        (("noumi", "chr2", 950, "150M"), dict(cb=GEX_A)),
        (("dup", "chr2", 950, "150M"), dict(cb=GEX_A, flag_extra=1024, tags=U("HHHH"))),
        (("qcf", "chr2", 950, "150M"), dict(cb=GEX_A, flag_extra=512, tags=U("IIII"))),
        (("mq10", "chr2", 950, "150M"), dict(cb=GEX_A, mapq=10, tags=U("JJJJ"))),
        (("u4", "chr2", 950, "2150M"), dict(cb=GEX_B, bases={50: "G", 550: "C", 1050: "G"}, tags=U("AAAA"))),
        (("u5", "chr2", 950, "650M"), dict(cb=GEX_B, bases={550: "C"}, tags=U("TTTT"))),
        (("u6", "chr2", 950, "150M"), dict(cb=CELL_B, tags=U("DDDD"))),
        (("gx", "chr2", 950, "150M"), dict(cb=GEX_X, tags=U("KKKK"))),
    ]
    return write_bam(d / "cdna.bam", specs)


def cdna_args(genome, bam, vcf, bmap, out, chrom="chr2", extra=()):
    return ["alleles-cdna", "--bam", str(bam), "--snps", str(vcf), "--phased", "--barcodes",
            str(genome / "whitelist.tsv"), "--barcode-map", str(bmap), "--out", str(out), "--chrom", chrom,
            "--umi-tag", "UB", *extra]


def snp_counts(pdir):
    al = load_csr_dict(pdir / "alleles.npz")
    snps = pd.read_csv(pdir / "snps.tsv", sep="\t", index_col=0)
    cells = (pdir / "cells.txt").read_text().split()
    out = {}
    for m in ("DP", "AD"):
        x = al[m].tocoo()
        for i, j, v in zip(x.row, x.col, x.data):
            out[(m, cells[i], int(snps["pos"].iloc[j]))] = int(v)
    return out


def test_alleles_cdna_counts_and_votes(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path):
    assert main(cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path)) == 0
    pdir = tmp_path / "partials_cdna" / "chr2"
    assert (pdir / "DONE").exists()
    got = snp_counts(pdir)
    exp = {("DP", CELL_A, 1001): 2, ("AD", CELL_A, 1001): 1, ("DP", CELL_A, 1501): 1, ("AD", CELL_A, 1501): 1,
           ("DP", CELL_A, 150201): 1, ("AD", CELL_A, 150201): 1,
           ("DP", CELL_B, 1001): 3, ("AD", CELL_B, 1001): 1, ("DP", CELL_B, 1501): 2, ("DP", CELL_B, 2001): 1,
           ("DP", CELL_B, 3001): 1}
    assert got == exp
    v = pd.read_csv(pdir / "votes.tsv", sep="\t")
    assert list(v.columns) == ["cell", "chrom", "ps", "bin_start", "nA", "nB"]
    rows = {(r.cell, r.ps, r.bin_start): (r.nA, r.nB) for r in v.itertuples()}
    assert rows == {(CELL_A, 1000, 0): (1, 1), (CELL_A, 1000, 100_000): (0, 1),
                    (CELL_B, 1000, 0): (1, 1), (CELL_B, 3000, 0): (1, 0)}
    c = json.loads((pdir / "params.json").read_text())["counts"]
    assert c["n_no_umi"] == 1 and c["n_skipped_flag"] == 2 and c["n_mapq_fail"] == 1
    assert c["n_unmapped_barcode"] == 1 and c["n_mapped_direct"] == 1 and c["n_mapped_via_map"] == 7
    assert c["n_umi_votes"] == 6


def test_alleles_cdna_umi_tag(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path, capsys):
    args = cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path)
    i = args.index("--umi-tag")
    with pytest.raises(SystemExit):              # no default: the option is required
        main(args[:i] + args[i + 2:])
    bad = args[:i + 1] + ["UR"] + args[i + 2:]   # a tag no read carries: a clear error
    with pytest.raises(SystemExit, match="UR tag"):
        main(bad)


def test_alleles_cdna_rna_space_whitelist(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path):
    """A whitelist of GEX barcodes is translated with the map: the same counts as with the ATAC whitelist."""
    wl = tmp_path / "gex_whitelist.tsv"
    wl.write_text(f"{GEX_A}\n{GEX_B}-1\n")
    a = cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path / "rna")
    a[a.index("--barcodes") + 1] = str(wl)
    assert main(a) == 0
    assert main(cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path / "atac")) == 0
    p = lambda o: tmp_path / o / "partials_cdna" / "chr2"
    assert snp_counts(p("rna")) == snp_counts(p("atac"))
    assert (p("rna") / "votes.tsv").read_text() == (p("atac") / "votes.tsv").read_text()


def _digest(d: Path) -> dict:
    return {str(f.relative_to(d)): hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(d.rglob("*")) if f.is_file()}


def test_merge_cdna_layout_and_dna_untouched(genome, extracted, bam, cdna_bam, cdna_vcf, barcode_map, tmp_path):
    import anndata as ad
    out = tmp_path / "x"
    shutil.copytree(extracted, out)
    before = _digest(out)
    for c in ("chr1", "chr2"):
        assert main(cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, out, chrom=c)) == 0
    assert main(["merge-cdna", "--out", str(out)]) == 0
    after = _digest(out)
    assert {k: v for k, v in after.items() if k in before} == before   # every DNA output byte-identical
    new = sorted(set(after) - set(before))
    assert {"alleles_cdna.h5ad", "cdna_votes.tsv.gz", "summary_cdna.json"} <= set(new)
    assert all(k.startswith("partials_cdna/") or k in ("alleles_cdna.h5ad", "cdna_votes.tsv.gz", "summary_cdna.json")
               for k in new)
    c = ad.read_h5ad(out / "alleles_cdna.h5ad")
    d = ad.read_h5ad(out / "alleles_dna.h5ad")
    # newer anndata lists X under the layer key None: compare the named layers only
    named = lambda x: [k for k in x.layers.keys() if k is not None]
    assert list(c.var.columns) == list(d.var.columns) and named(c) == named(d) == ["AD"]
    assert list(c.obs_names) == list(d.obs_names)
    assert c.uns["format_version"] == d.uns["format_version"] and int(c.uns["params"]["binsize"]) == 100_000
    assert c.n_vars == 5 and int(c.X.sum()) == 11 and int(c.layers["AD"].sum()) == 4
    v = pd.read_csv(out / "cdna_votes.tsv.gz", sep="\t")
    assert list(v.columns) == ["cell", "chrom", "ps", "bin_start", "nA", "nB"] and int(v.nA.sum() + v.nB.sum()) == 6
    s = json.loads((out / "summary_cdna.json").read_text())
    assert s["chroms"] == ["chr1", "chr2"] and s["votes"]["n_umi_votes"] == 6 and s["binsize"] == 100_000
    # with the SNP VCF and the chromosomes (in their order) of the DNA extraction, the SNP table is that of the DNA
    # layer: contents and row order (SNPs on two chromosomes, so the chromosome order counts too)
    y = tmp_path / "y"
    snps2 = write_vcf(tmp_path / "snps2.vcf", [("chr1", 5001, "C", "T", "PASS", ["0|1:5000"]),
                                               ("chr1", 9001, "G", "A", "PASS", ["0/1:."]),
                                               ("chr2", 1001, "A", "G", "PASS", ["0|1:1000"]),
                                               ("chr2", 1501, "C", "T", "PASS", ["1|0:1000"])])
    dna = sample_args(genome, bam, snps2, y)
    for ch in ("chr1", "chr2"):
        assert main(["extract", "--chrom", ch] + dna) == 0
        assert main(cdna_args(genome, cdna_bam, snps2, barcode_map, y, chrom=ch)) == 0
    assert main(["merge", "--out", str(y), "--chroms", "chr1,chr2"]) == 0
    assert main(["merge-cdna", "--out", str(y)]) == 0       # default order: that of the DNA merge here
    c = ad.read_h5ad(y / "alleles_cdna.h5ad")
    d = ad.read_h5ad(y / "alleles_dna.h5ad")
    cols = ["chrom", "pos", "ref", "alt", "hap_of_alt", "ps"]
    assert list(d.var["chrom"].unique()) == ["chr1", "chr2"] and d.n_vars == 4
    pd.testing.assert_frame_equal(c.var[cols], d.var[cols])
    assert list(c.var_names) == list(d.var_names)


def _merge_outputs(out: Path) -> dict:
    names = ("alleles_cdna.h5ad", "cdna_votes.tsv.gz", "summary_cdna.json")
    return {n: hashlib.sha256((out / n).read_bytes()).hexdigest() for n in names if (out / n).exists()}


def test_merge_cdna_output_order(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path, monkeypatch):
    """Everything is read and checked before the outputs change; then vote table, h5ad, summary in that order."""
    import anndata
    assert main(cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path)) == 0
    assert main(["merge-cdna", "--out", str(tmp_path)]) == 0
    first = _merge_outputs(tmp_path)
    assert len(first) == 3
    # a merge that fails its checks (a vote table with other columns) leaves the earlier outputs untouched
    pv = tmp_path / "partials_cdna" / "chr2" / "votes.tsv"
    good = pv.read_text()
    pv.write_text(good.replace("bin_start", "bin", 1))
    with pytest.raises(SystemExit, match=r"partial chr2 \(votes.tsv\)"):
        main(["merge-cdna", "--out", str(tmp_path)])
    assert _merge_outputs(tmp_path) == first
    pv.write_text(good)
    # a merge that dies after its checks (here: writing the h5ad) leaves no h5ad and no summary
    def boom(self, *a, **k):
        raise RuntimeError("killed while writing the h5ad")
    monkeypatch.setattr(anndata.AnnData, "write_h5ad", boom)
    with pytest.raises(RuntimeError, match="killed"):
        main(["merge-cdna", "--out", str(tmp_path)])
    assert not (tmp_path / "alleles_cdna.h5ad").exists() and not (tmp_path / "summary_cdna.json").exists()
    assert (tmp_path / "cdna_votes.tsv.gz").exists()     # written first
    assert not list(tmp_path.glob(".tmp.*"))
    monkeypatch.undo()
    assert main(["merge-cdna", "--out", str(tmp_path)]) == 0
    assert _merge_outputs(tmp_path).keys() == first.keys()


def test_merge_cdna_unfinished_partial(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path, capsys):
    for ch in ("chr1", "chr2"):
        assert main(cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path, chrom=ch)) == 0
    (tmp_path / "partials_cdna" / "chrX").mkdir()        # a failed or still running job: no DONE
    with pytest.raises(SystemExit, match=r"without DONE.*chrX.*--chroms"):
        main(["merge-cdna", "--out", str(tmp_path)])
    assert not (tmp_path / "alleles_cdna.h5ad").exists()
    capsys.readouterr()
    assert main(["merge-cdna", "--out", str(tmp_path), "--chroms", "chr1,chr2"]) == 0   # named: chrX is ignored
    assert "2 chromosomes (chr1, chr2)" in capsys.readouterr().err


def test_chrom_order_key():
    from lasco.cdna import chrom_order_key
    from lasco.config import MAIN_CHROMS
    assert sorted(list(reversed(MAIN_CHROMS)) + ["chrUn_x", "chr1_alt"], key=chrom_order_key) == \
        MAIN_CHROMS + ["chr1_alt", "chrUn_x"]
    names = ["10", "MT", "GL000220.1", "2", "Y", "X", "1", "22", "KI270728.1"]
    assert sorted(names, key=chrom_order_key) == ["1", "2", "10", "22", "X", "Y", "MT", "GL000220.1", "KI270728.1"]


def test_merge_cdna_default_order_without_chr_prefix(genome, barcode_map, tmp_path, capsys):
    """Names without `chr`: the default merge order is natural (1, 2, 10), not text order (1, 10, 2)."""
    chroms = [("1", 100_000), ("10", 100_000), ("2", 100_000)]
    vcf = write_vcf(tmp_path / "snps.vcf", [(c, 1001, "A", "G", "PASS", ["0|1:1000"]) for c, _ in chroms],
                    contigs=chroms)
    bam = write_bam(tmp_path / "cdna.bam", [((f"r{c}", c, 900, "200M"), dict(cb=GEX_A, tags=[("UB", "AAAA")]))
                                            for c, _ in chroms], chroms=chroms)
    out = tmp_path / "out"
    for c, _ in chroms:
        assert main(cdna_args(genome, bam, vcf, barcode_map, out, chrom=c)) == 0
    capsys.readouterr()
    assert main(["merge-cdna", "--out", str(out)]) == 0
    assert "3 chromosomes (1, 2, 10)" in capsys.readouterr().err
    assert json.loads((out / "summary_cdna.json").read_text())["chroms"] == ["1", "2", "10"]


def test_alleles_cdna_rerun_removes_done_before_scan(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path, monkeypatch):
    import lasco.cdna as cdna
    assert main(cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path)) == 0
    done = tmp_path / "partials_cdna" / "chr2" / "DONE"
    assert done.exists()
    def killed(*a, **k):
        raise RuntimeError("killed during the BAM scan")
    monkeypatch.setattr(cdna, "scan_cdna", killed)
    with pytest.raises(RuntimeError, match="killed"):
        main(cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path))
    assert not done.exists()


def test_alleles_cdna_no_listed_cell(genome, cdna_vcf, barcode_map, tmp_path, capsys):
    """Passing reads with both tags but none of a listed cell: an error from MIN_TAGGED_READS_NO_CELL reads on (no
    DONE), a warning below (DONE written)."""
    from lasco.cdna import MIN_TAGGED_READS_NO_CELL
    assert MIN_TAGGED_READS_NO_CELL == 1000
    for n, fails in ((MIN_TAGGED_READS_NO_CELL - 1, False), (MIN_TAGGED_READS_NO_CELL, True)):
        specs = [((f"gx{i}", "chr2", 950, "150M"), dict(cb=GEX_X, tags=[("UB", f"U{i}")])) for i in range(n)]
        bam = write_bam(tmp_path / f"gx{n}.bam", specs)
        out = tmp_path / f"out{n}"
        done = out / "partials_cdna" / "chr2" / "DONE"
        capsys.readouterr()
        if fails:
            with pytest.raises(SystemExit, match=f"none of the {n} passing reads .* listed cell"):
                main(cdna_args(genome, bam, cdna_vcf, barcode_map, out))
            assert not done.exists()
            assert "n_unmapped_barcode" in capsys.readouterr().err      # the counters are logged
        else:
            assert main(cdna_args(genome, bam, cdna_vcf, barcode_map, out)) == 0
            assert done.exists()
            assert "WARNING: no read's CB matched a listed cell" in capsys.readouterr().err


def test_merge_cdna_refuses_mixed_inputs(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path):
    assert main(cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path, chrom="chr1")) == 0
    assert main(cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path, extra=("--binsize", "50000"))) == 0
    with pytest.raises(SystemExit, match="binsize"):
        main(["merge-cdna", "--out", str(tmp_path)])
    with pytest.raises(SystemExit, match="no finished partial"):
        main(["merge-cdna", "--out", str(tmp_path), "--chroms", "chr1,chr3"])


def test_collapse_and_unit_votes():
    """Unit rules on arrays: collapse per cell x UMI x SNP (ties dropped), one vote per cell x UMI x (ps, bin)."""
    from lasco.alleles import SnpSet
    from lasco.cdna import collapse_umis, unit_votes
    snps = SnpSet("chr2", np.array([10, 20, 150_000, 30], np.int64), ["A"] * 4, ["G"] * 4,
                  np.array([1, 2, 1, 0], np.int8), np.array([5, 5, 5, -1], np.int64), ["."] * 4)
    cell = np.array([0, 0, 0, 0, 0, 1, 1, 1])
    umi = np.array([7, 7, 7, 7, 7, 7, 8, 8])
    snp = np.array([0, 0, 1, 2, 3, 0, 0, 0])
    allele = np.array([1, 1, 1, 0, 1, 0, 1, 0])
    cu, uu, su, call = collapse_umis(cell, umi, snp, allele)
    # cell 0 umi 7: snp0 alt (2 obs), snp1 alt, snp2 ref, snp3 alt; cell 1 umi 7: snp0 ref; cell 1 umi 8: tie (dropped)
    assert list(zip(cu, uu, su, call)) == [(0, 7, 0, 1), (0, 7, 1, 1), (0, 7, 2, 0), (0, 7, 3, 1), (1, 7, 0, 0)]
    v = unit_votes(cu, uu, su, call, snps, 100_000)
    # cell 0 umi 7 in (ps 5, bin 0): snp0 alt on hapA -> A, snp1 alt on hapB -> B: a tie, no vote;
    # (ps 5, bin 1): snp2 ref with alt on hapA -> B; the unphased snp3 never votes; cell 1: snp0 ref -> B
    assert v.to_dict("list") == {"cell": [0, 1], "ps": [5, 5], "bin_start": [100_000, 0], "nA": [0, 0], "nB": [1, 1]}


def test_alleles_cdna_cram(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path, monkeypatch):
    """alleles-cdna on a CRAM of the cDNA BAM: needs --reference (or REF_PATH), then the same counts and votes."""
    import pysam
    monkeypatch.delenv("REF_PATH", raising=False); monkeypatch.delenv("REF_CACHE", raising=False)
    cram = tmp_path / "cdna.cram"
    pysam.samtools.view("-C", "-T", str(genome / "genome.fa"), "-o", str(cram), str(cdna_bam), catch_stdout=False)
    pysam.samtools.index(str(cram))
    assert main(cdna_args(genome, cdna_bam, cdna_vcf, barcode_map, tmp_path / "bam")) == 0
    with pytest.raises(SystemExit, match="is a CRAM"):
        main(cdna_args(genome, cram, cdna_vcf, barcode_map, tmp_path / "cram"))
    assert main(cdna_args(genome, cram, cdna_vcf, barcode_map, tmp_path / "cram",
                          extra=("--reference", str(genome / "genome.fa")))) == 0
    pa, pb = tmp_path / "bam" / "partials_cdna" / "chr2", tmp_path / "cram" / "partials_cdna" / "chr2"
    assert snp_counts(pa) == snp_counts(pb)
    pd.testing.assert_frame_equal(pd.read_csv(pa / "votes.tsv", sep="\t"), pd.read_csv(pb / "votes.tsv", sep="\t"))
    assert (json.loads((pa / "params.json").read_text())["counts"]
            == json.loads((pb / "params.json").read_text())["counts"])
