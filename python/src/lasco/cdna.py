"""cDNA allele layer: UMI-collapsed allele counts at the DNA's heterozygous SNPs from a cDNA (RNA) genome BAM of the
same nuclei (`lasco alleles-cdna`, one chromosome; `lasco merge-cdna`).

SPLONGGET libraries give long-read cDNA from the same nuclei as the DNA. Read at the DNA's phased heterozygous SNPs,
the cDNA haplotype fraction carries the allelic imbalance of copy-number events in expressed genes; the R function
`cdna_support()` uses it to test clone-level events of a tumour-mode result. This channel existed before the first
release (0.1.0) and was removed from it; it is restored here with the same counting rules.

Per chromosome (`scan_cdna`): records that are unmapped, secondary, supplementary, duplicate or QC-fail, or have MAPQ
below `min_mapq`, are skipped; a record needs the cell barcode tag (`cb_tag`, GEX space) and the UMI tag (`umi_tag`; no
default: pipelines differ, e.g. `UB` = corrected, `UR` = raw). With a barcode map (columns atac_barcode, rna_barcode)
the GEX barcode is translated to the ATAC barcode of the DNA cells (only a barcode the map does not list is looked up
as it is).
Alleles are observed as for the DNA (`alleles.AlleleAccumulator.observe`: spliced alignments are handled, a SNP inside
an intron (CIGAR N) is not covered by the read). Observations are UMI-collapsed (`collapse_umis`): per cell x UMI x SNP
the majority allele (ties dropped), so each molecule counts once per SNP in AD / DP.

Haplotype votes (`unit_votes`): one vote per cell x UMI x unit, unit = (phase set, `binsize` bin of the SNP
position): the majority of the UMI's collapsed calls at phased SNPs of that unit (ties are no vote). The vote table has
one row per cell x unit with the numbers of UMIs voting for haplotype A (`nA`, the first allele of the phased GT) and B.
"""
from __future__ import annotations

import json
import time
from array import array
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

SKIP_FLAGS = 0x4 | 0x100 | 0x200 | 0x400 | 0x800   # unmapped, secondary, QC-fail, duplicate, supplementary
VOTE_COLUMNS = ["cell", "chrom", "ps", "bin_start", "nA", "nB"]
PARTIAL_FILES = ["alleles.npz", "snps.tsv", "votes.tsv", "cells.txt", "params.json"]
# the inputs recorded per partial (DONE) that must agree across the merged partials
CDNA_INPUTS = ("cells", "bam", "snps", "phased", "vcf_sample", "barcode_map", "cb_tag", "umi_tag", "binsize",
               "min_mapq", "min_bq")
# alleles-cdna: a chromosome with at least this many passing reads carrying both tags (cell barcode and UMI), none of
# them of a listed cell, is an error (wrong barcode space or cell list); with fewer it is a warning
MIN_TAGGED_READS_NO_CELL = 1000


def _strip1(x: str) -> str:
    return x[:-2] if x.endswith("-1") else x


def read_rna2atac(barcode_map: str | None) -> dict:
    """GEX (rna_barcode) -> ATAC (atac_barcode) barcodes of a barcode map, a trailing '-1' removed on both sides."""
    if not barcode_map:
        return {}
    m = pd.read_csv(barcode_map, sep="\t", usecols=["atac_barcode", "rna_barcode"], dtype=str)
    return {_strip1(r): _strip1(a) for a, r in zip(m["atac_barcode"], m["rna_barcode"])}


def scan_cdna(bam_path: str, chrom: str, cells: list[str], acc, rna2atac: dict, umi_tag: str, cb_tag: str = "CB",
              min_mapq: int = 30, index_filename: str | None = None,
              reference: str | None = None) -> tuple[dict, dict]:
    """One pass over `chrom` of the cDNA BAM. Returns (observations, counters): observations are aligned arrays
    `cell` (index into `cells`), `umi` (UMI id, interned per chromosome), `snp` (index into the SNP set), `allele`
    (0 ref, 1 alt; other bases are not kept). Counters: n_reads (records fetched), n_skipped_flag, n_mapq_fail,
    n_no_cb, n_no_umi (no or empty UMI tag), n_unmapped_barcode (barcode not a listed cell after translation),
    n_mapped_direct / n_mapped_via_map (listed cells reached without / with the map), n_no_seq, n_no_cigar,
    n_reads_with_snp (reads of listed cells with at least one SNP observation). `reference`: the FASTA of a CRAM
    input."""
    from .bam import open_alignments, is_cram, cram_read_error
    cidx = {c: i for i, c in enumerate(cells)}
    umis = {}
    o_cell, o_umi, o_snp, o_al = array("i"), array("q"), array("i"), array("b")
    c = dict(n_reads=0, n_skipped_flag=0, n_mapq_fail=0, n_no_cb=0, n_no_umi=0, n_unmapped_barcode=0,
             n_mapped_direct=0, n_mapped_via_map=0, n_no_seq=0, n_no_cigar=0, n_reads_with_snp=0)
    try:
        with open_alignments(bam_path, index_filename=index_filename, reference=reference) as bf:
            if chrom not in bf.references:
                raise SystemExit(f"{chrom} is not a reference of the cDNA BAM {bam_path}")
            for r in bf.fetch(chrom):
                c["n_reads"] += 1
                if r.flag & SKIP_FLAGS:
                    c["n_skipped_flag"] += 1
                    continue
                if r.mapping_quality < min_mapq:
                    c["n_mapq_fail"] += 1
                    continue
                if not r.has_tag(cb_tag):
                    c["n_no_cb"] += 1
                    continue
                ub = r.get_tag(umi_tag) if r.has_tag(umi_tag) else None
                if not ub:
                    c["n_no_umi"] += 1
                    continue
                cb = str(r.get_tag(cb_tag))
                a = rna2atac.get(cb, rna2atac.get(_strip1(cb))) if rna2atac else None
                if a is not None:            # a GEX barcode of the map: only its ATAC partner can be the cell
                    ci = cidx.get(a)
                    if ci is not None:
                        c["n_mapped_via_map"] += 1
                else:                        # no map, or a barcode the map does not list: looked up as it is
                    ci = cidx.get(cb, cidx.get(_strip1(cb)))
                    if ci is not None:
                        c["n_mapped_direct"] += 1
                if ci is None:
                    c["n_unmapped_barcode"] += 1
                    continue
                if r.reference_end is None or r.cigartuples is None:
                    c["n_no_cigar"] += 1
                    continue
                if r.query_length == 0 or r.query_sequence is None:
                    c["n_no_seq"] += 1
                    continue
                obs = acc.observe(r, r.reference_start, r.reference_end)
                if not obs:
                    continue
                c["n_reads_with_snp"] += 1
                uh = umis.setdefault(str(ub), len(umis))
                for s, al in obs:
                    if al < 2:
                        o_cell.append(ci); o_umi.append(uh); o_snp.append(s); o_al.append(al)
    except OSError as e:   # a CRAM read with another reference stops on an MD5 mismatch
        if is_cram(bam_path):
            raise cram_read_error(bam_path, reference, e) from None
        raise
    obs = {"cell": np.frombuffer(o_cell, dtype=np.int32) if len(o_cell) else np.zeros(0, np.int32),
           "umi": np.frombuffer(o_umi, dtype=np.int64) if len(o_umi) else np.zeros(0, np.int64),
           "snp": np.frombuffer(o_snp, dtype=np.int32) if len(o_snp) else np.zeros(0, np.int32),
           "allele": np.frombuffer(o_al, dtype=np.int8) if len(o_al) else np.zeros(0, np.int8)}
    return obs, c


def collapse_umis(cell: np.ndarray, umi: np.ndarray, snp: np.ndarray, allele: np.ndarray):
    """UMI-collapse allele observations: the majority allele per (cell, umi, snp), ties dropped. Returns aligned arrays
    (cell_u, umi_u, snp_u, call) sorted by cell, umi, snp; call 0 ref, 1 alt."""
    if len(cell) == 0:
        z = np.zeros(0, np.int64)
        return z, z, z, z
    key = np.stack([np.asarray(cell, np.int64), np.asarray(umi, np.int64), np.asarray(snp, np.int64)], axis=1)
    o = np.lexsort((key[:, 2], key[:, 1], key[:, 0]))
    key, allele = key[o], np.asarray(allele)[o]
    chg = np.ones(len(key), dtype=bool); chg[1:] = np.any(key[1:] != key[:-1], axis=1)
    gid = np.cumsum(chg) - 1
    n_alt = np.bincount(gid, weights=(allele == 1)); n_ref = np.bincount(gid, weights=(allele == 0))
    first = np.flatnonzero(chg)
    cell_u, umi_u, snp_u = key[first, 0], key[first, 1], key[first, 2]
    call = np.where(n_alt > n_ref, 1, np.where(n_ref > n_alt, 0, -1))
    ok = call >= 0
    return cell_u[ok], umi_u[ok], snp_u[ok], call[ok].astype(np.int64)


def allele_matrices(cell_u, snp_u, call, n_cells: int, n_snps: int) -> dict:
    """AD (alt UMIs) and DP (ref + alt UMIs) as cells x SNPs CSR from the collapsed calls."""
    shape = (n_cells, n_snps)
    dp = sp.coo_matrix((np.ones(len(cell_u), dtype=np.int32), (cell_u, snp_u)), shape=shape).tocsr()
    ad = sp.coo_matrix((np.asarray(call, np.int32), (cell_u, snp_u)), shape=shape).tocsr()
    dp.sum_duplicates(); ad.sum_duplicates(); ad.eliminate_zeros()
    return {"AD": ad, "DP": dp}


def unit_votes(cell_u, umi_u, snp_u, call, snps, binsize: int) -> pd.DataFrame:
    """Haplotype votes, one per cell x UMI x unit (phase set, `binsize` bin of the SNP's 0-based position): the
    majority of the UMI's collapsed calls at the phased SNPs of the unit (ties: no vote). Returns a table cell (index),
    ps, bin_start, nA, nB (UMIs voting haplotype A / B), one row per cell x unit with at least one vote, sorted."""
    cols = ["cell", "ps", "bin_start", "nA", "nB"]
    snp_u = np.asarray(snp_u, np.int64)
    h = snps.hap_of_alt[snp_u] if len(snp_u) else np.zeros(0, np.int8)
    ps = snps.ps[snp_u] if len(snp_u) else np.zeros(0, np.int64)
    ok = (h > 0) & (ps >= 0)
    if not ok.any():
        return pd.DataFrame({k: np.zeros(0, np.int64) for k in cols})
    cell_u, umi_u, snp_u, call, h, ps = (np.asarray(x)[ok] for x in (cell_u, umi_u, snp_u, call, h, ps))
    b = snps.pos[snp_u] // int(binsize)
    vote_a = (call == 1) == (h == 1)
    key = np.stack([cell_u.astype(np.int64), umi_u.astype(np.int64), ps.astype(np.int64), b.astype(np.int64)], axis=1)
    o = np.lexsort((key[:, 3], key[:, 2], key[:, 1], key[:, 0]))
    key, vote_a = key[o], vote_a[o]
    chg = np.ones(len(key), dtype=bool); chg[1:] = np.any(key[1:] != key[:-1], axis=1)
    g = np.cumsum(chg) - 1
    na = np.bincount(g, weights=vote_a); nb = np.bincount(g, weights=~vote_a)
    first = np.flatnonzero(chg)
    hap = np.where(na > nb, 1, np.where(nb > na, 2, 0))
    u = pd.DataFrame({"cell": key[first, 0], "ps": key[first, 2], "bin": key[first, 3], "hap": hap})
    u = u[u.hap > 0]
    u["nA"] = (u.hap == 1).astype(np.int64); u["nB"] = (u.hap == 2).astype(np.int64)
    out = u.groupby(["cell", "ps", "bin"], sort=True)[["nA", "nB"]].sum().reset_index()
    out["bin_start"] = out["bin"].astype(np.int64) * int(binsize)
    return out[cols].reset_index(drop=True)


# ----------------------------------------------------------------------------------------------- merge
def _read_cells(pdir: Path) -> list[str]:
    with open(pdir / "cells.txt") as fh:
        return [line.rstrip("\n") for line in fh if line.strip()]


_NATURAL = {**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24, "M": 25, "MT": 25}


def chrom_order_key(name: str) -> tuple:
    """Sort key of the default chromosome order of `merge-cdna`: an optional `chr` prefix ignored, 1..22, X, Y, M / MT,
    then the other names alphabetically. For chr-prefixed names this is the order of MAIN_CHROMS (that of `run`)."""
    base = name[3:] if name.startswith("chr") else name
    rank = _NATURAL.get(base)
    return (0, rank, name) if rank is not None else (1, 0, name)


def merge_cdna(out, chroms: list[str] | None = None, log=None) -> dict:
    """Merge the finished cDNA partials (`<out>/partials_cdna/<chrom>/`, written by `alleles-cdna`) into
    `<out>/alleles_cdna.h5ad` (the layout of alleles_dna.h5ad: X = DP, layers AD, obs = cells, var = SNPs; uns params
    and format_version), `<out>/cdna_votes.tsv.gz` (columns VOTE_COLUMNS) and `<out>/summary_cdna.json`.

    `chroms` None: every partial under partials_cdna/, in the order of `chrom_order_key` (chr1-22, X, Y, M, then the
    others alphabetically); a partial directory without DONE (a failed or still running job) is then an error. Named
    `chroms` are merged in the order given (it must be that of the DNA layer); each needs a finished partial, other
    partials are ignored. Partials must share the cell list and the inputs recorded in their DONE (CDNA_INPUTS), and
    each vote table must have exactly the columns VOTE_COLUMNS.

    Everything is read and checked before any output changes; then the three outputs are removed and written again in
    the order vote table, h5ad, summary (each through a temporary file). So an `alleles_cdna.h5ad` always has the vote
    table of the same merge next to it, an interrupted merge leaves no h5ad (and no summary), and a merge that fails
    its checks leaves the outputs of an earlier merge as they were. The DNA outputs of `out` (summary.json, bins,
    alleles_dna.h5ad, fragments) are never touched."""
    import anndata as ad
    from .merge import _stack_layers, _snps, _uns_safe, _fmt
    from .writers import read_done, write_via_tmp, write_json, FORMAT_VERSION
    t0 = time.time()
    log = log or (lambda *a: None)
    out = Path(out); P = out / "partials_cdna"
    if not P.is_dir():
        raise SystemExit(f"merge-cdna: no {P} (run `lasco alleles-cdna --out {out}` per chromosome first)")
    if chroms is None:
        found = sorted((d.name for d in P.iterdir() if d.is_dir()), key=chrom_order_key)
        unfinished = [c for c in found if not (P / c / "DONE").exists()]
        if unfinished:
            raise SystemExit(f"merge-cdna: partials without DONE (a failed or still running alleles-cdna job) for "
                             f"{', '.join(unfinished)}; rerun alleles-cdna on them, or name the chromosomes to merge "
                             f"with --chroms (in the order of the DNA layer)")
        chroms = found
    missing = [c for c in chroms if not (P / c / "DONE").exists()]
    if missing:
        raise SystemExit(f"merge-cdna: no finished partial (partials_cdna/<chrom>/DONE) for {', '.join(missing)}")
    if not chroms:
        raise SystemExit(f"merge-cdna: no finished partials under {P}")
    dirs = [P / c for c in chroms]
    cells = _read_cells(dirs[0])
    metas = {d.name: read_done(d) for d in dirs}
    ref_name = ref = None
    for d in dirs:
        if _read_cells(d) != cells:
            raise SystemExit(f"merge-cdna: partials {dirs[0].name} and {d.name} have different cell lists; extract them "
                             f"with one --barcodes list")
        m = metas[d.name]
        inp = (((m or {}).get("layers") or {}).get("cdna") or {}).get("inputs")
        if inp is None:
            raise SystemExit(f"merge-cdna: partial {d.name} has no DONE metadata; re-extract it with alleles-cdna")
        if ref is None:
            ref_name, ref = d.name, inp
            continue
        diff = sorted(k for k in CDNA_INPUTS if ref.get(k) != inp.get(k))
        if diff:
            k = diff[0]
            raise SystemExit(f"merge-cdna: partials disagree on {k}: {_fmt(ref.get(k))} on {ref_name} but "
                             f"{_fmt(inp.get(k))} on {d.name}; re-extract them with the same inputs")
    per = [json.loads((d / "params.json").read_text()) for d in dirs]
    params = {k: v for k, v in per[0].items() if k not in ("chrom", "command", "counts", "seconds")}
    params["chroms"] = chroms
    params["seconds"] = round(float(sum(p.get("seconds", 0) for p in per)), 1)
    params["counts"] = {k: int(sum(p.get("counts", {}).get(k, 0) for p in per)) for k in per[0].get("counts", {})}
    params["format_version"] = FORMAT_VERSION
    al = _stack_layers(dirs, "alleles.npz")
    snps = _snps(dirs)
    a = ad.AnnData(X=al["DP"], obs=pd.DataFrame(index=cells), var=snps, layers={"AD": al["AD"]})
    a.uns["params"] = _uns_safe(params)
    a.uns["format_version"] = FORMAT_VERSION
    vt = []
    for d in dirs:
        try:
            v = pd.read_csv(d / "votes.tsv", sep="\t", dtype={"cell": str, "chrom": str})
        except pd.errors.EmptyDataError:
            v = pd.DataFrame()
        if list(v.columns) != VOTE_COLUMNS:
            got = ", ".join(map(str, v.columns)) or "none"
            raise SystemExit(f"merge-cdna: the vote table of partial {d.name} (votes.tsv) has the columns {got}, not "
                             f"{', '.join(VOTE_COLUMNS)}; re-extract it with alleles-cdna")
        vt.append(v)
    votes = pd.concat(vt, ignore_index=True)
    summary = {"format_version": FORMAT_VERSION, "chroms": chroms, "n_cells": len(cells), "binsize": params.get("binsize"),
               "alleles_cdna": {"n_snps": int(a.n_vars), "n_phased": int((snps["hap_of_alt"] > 0).sum()),
                                "total_dp": int(al["DP"].sum()), "total_ad": int(al["AD"].sum())},
               "votes": {"n_rows": int(len(votes)), "n_umi_votes": int(votes.nA.sum() + votes.nB.sum()),
                         "n_cells_with_votes": int(votes.cell.nunique())},
               "params": params}
    # all read and checked: now the outputs, an h5ad only ever next to the vote table of its own merge
    for f in ("summary_cdna.json", "alleles_cdna.h5ad", "cdna_votes.tsv.gz"):
        (out / f).unlink(missing_ok=True)
    write_via_tmp(out / "cdna_votes.tsv.gz",
                  lambda p: votes.to_csv(p, sep="\t", index=False, compression={"method": "gzip", "mtime": 0}))
    write_via_tmp(out / "alleles_cdna.h5ad", lambda p: a.write_h5ad(p, compression="gzip"))
    summary["merge_seconds"] = round(time.time() - t0, 1)
    write_via_tmp(out / "summary_cdna.json", lambda p: write_json(p, summary))
    log(f"merge-cdna: {len(chroms)} chromosomes ({', '.join(chroms)}), {a.n_vars} SNPs, DP "
        f"{summary['alleles_cdna']['total_dp']}, {summary['votes']['n_umi_votes']} UMI votes -> {out}")
    return summary
