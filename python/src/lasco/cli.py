"""lasco command line: run | extract | merge | select-hets | hybrid-phase | index-check | alleles-cdna | merge-cdna |
combine | combine-cdna.

`lasco run` extracts one sample (all chromosomes, then merge) into the directory the lasco R package reads; `extract` (one
chromosome) + `merge` do the same as separate steps, e.g. one cluster job per chromosome. `combine` joins the extraction
directories of several libraries of one sample into one (`combine-cdna`: their cDNA layers kept elsewhere)."""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

from . import __version__
from .config import (MAIN_CHROMS, load_yaml, sample_from_config, reference_paths, check_reference, read_chrom_sizes,
                     read_barcodes, translate_barcodes, unknown_reference_keys)
from .config import default_tag  # noqa: F401  (re-exported: imported from lasco.cli by callers and tests)

LAYER_CHOICES = ("depth", "alleles", "fragments")
DEFAULT_LAYERS = "depth,alleles,fragments"


def _layers(s: str) -> set[str]:
    """--layers value -> set of layer names (unknown names are an error). `qc` (a layer name of older versions) is
    accepted and ignored: the per-cell QC tables are always written with depth (qc.tsv) and alleles (alleles_qc.tsv)."""
    on = {x for x in s.split(",") if x}
    if "qc" in on:
        on.discard("qc")
        _log("note: --layers qc is not a layer of its own (ignored): the per-cell QC tables are written with depth "
             "(qc.tsv) and alleles (alleles_qc.tsv)")
    bad = sorted(on - set(LAYER_CHOICES))
    if bad:
        raise SystemExit(f"--layers: unknown layer(s) {', '.join(bad)}; choose from {','.join(LAYER_CHOICES)}")
    if not on:
        raise SystemExit(f"--layers: nothing to extract; choose from {','.join(LAYER_CHOICES)}")
    return on


def _layers_written(on: set[str]) -> list[str]:
    """Layer names recorded in params.json: `qc` is listed when QC tables are written (with depth or alleles)."""
    return sorted(on | ({"qc"} if on & {"depth", "alleles"} else set()))


def _log(*a):
    print(time.strftime("[%Y-%m-%d %H:%M:%S]"), *a, file=sys.stderr, flush=True)


def _region(s: str | None):
    """--region chrom:start-end (commas allowed in the numbers; the contig name may itself contain `:`) -> (chrom,
    (start, end)); a malformed region is a clean error."""
    if not s:
        return None
    chrom, _, rng = s.rpartition(":")
    parts = rng.replace(",", "").split("-")
    try:
        if not chrom or len(parts) != 2:
            raise ValueError
        a, b = int(parts[0]), int(parts[1])
    except ValueError:
        raise SystemExit(f"--region {s}: expected chrom:start-end (0-based half-open, e.g. "
                         f"chr1:1000000-2000000)") from None
    if a < 0 or a >= b:
        raise SystemExit(f"--region {s}: start ({a}) must be less than end ({b}) and not negative")
    return chrom, (a, b)


def _check_binsize(binsize: int) -> None:
    if binsize <= 0:
        raise SystemExit(f"--binsize must be a positive number of bp, not {binsize}")


# ----------------------------------------------------------------------------------------------- index-check
def _index_error(info: dict, bam: str) -> str | None:
    """The problem of a BAM index (bam.check_index() `info`): missing, or older than the BAM (stale; staleness is
    decided by modification times); None when it is fresh."""
    fix = (f"write a fresh one to a separate path with `lasco index-check --bam {bam} --reindex <path>` (then "
           f"pass it as --index to extract / run)")
    if not info["exists"]:
        return f"no index {info['bai']} (.bai or .csi; .crai for a CRAM) for {bam}; {fix}"
    if info.get("stale"):
        return (f"the index {info['bai']} is older than the BAM {bam} (stale: it can point to the wrong offsets and "
                f"silently drop records); {fix}")
    return None


def require_index(bam: str, index: str | None, allow_stale: bool = False) -> None:
    """extract / run: fail (SystemExit) when the BAM index is missing, or older than the BAM unless `allow_stale`
    (--allow-stale-index; then a warning), with the message of index-check."""
    from .bam import check_index
    info = check_index(bam, index)
    err = _index_error(info, bam)
    if err is None:
        return
    if info["exists"] and allow_stale:
        _log(f"warning: {err}; used anyway (--allow-stale-index)")
        return
    raise SystemExit(err + ("; or, when the index is known to match the BAM (e.g. files copied with new modification "
                            "times), pass --allow-stale-index" if info["exists"] else ""))


def cmd_index_check(a):
    """Exit 0 when the index is usable (fresh, or rebuilt with --reindex); 1 when it is missing or older than the BAM
    and was not rebuilt (an index older than its BAM can point to the wrong offsets and silently drop records)."""
    from .bam import check_index, build_index
    info = check_index(a.bam, a.index)
    _log(json.dumps(info))
    if a.reindex and (not info["exists"] or info.get("stale") or a.force):
        out = a.reindex
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        t0 = time.time()
        build_index(a.bam, out, threads=a.threads)
        _log(f"index written to {out} in {time.time() - t0:.0f} s")
        return 0
    err = _index_error(info, a.bam)
    if err:
        _log(f"ERROR: {err}")
        return 1
    if a.reindex:
        _log("index is fresh; nothing to do (use --force to rebuild)")
    return 0


# ----------------------------------------------------------------------------------------------- extract
def resolve_inputs(a):
    """Merge yaml sample config and command-line overrides into one dict."""
    cfg = load_yaml(a.config) if a.config else {}
    say = _log if not getattr(a, "config_checked", False) else (lambda *x: None)   # `run`: the parent says it once
    bad = unknown_reference_keys(cfg)
    if bad:
        say(f"WARNING: {a.config}: unknown key(s) {', '.join(bad)} under `reference:` (ignored)")
    ref = reference_paths(cfg)
    d = {"sample": a.sample, "bam": a.bam, "barcodes": a.barcodes, "snps": a.snps, "phased": a.phased,
         "peaks": a.peaks, "out": a.out, "chroms": None, "chroms_set": False,
         "barcode_map": getattr(a, "barcode_map", None),
         "vcf_sample": getattr(a, "vcf_sample", None)}
    if a.config and a.sample:
        sc = sample_from_config(cfg, a.sample, log=say, source=a.config)
        for k in ("bam", "barcodes", "snps", "peaks", "out", "barcode_map"):
            if d[k] is None:
                d[k] = getattr(sc, k)
        if not a.phased and sc.snps and d["snps"] == sc.snps:
            d["phased"] = sc.phased
        if d["vcf_sample"] is None and sc.snps and d["snps"] == sc.snps:
            d["vcf_sample"] = sc.vcf_sample
        d["chroms"] = sc.chroms; d["chroms_set"] = sc.chroms_set
    elif a.config and cfg.get("samples"):
        names = [str(x) for x in cfg["samples"]] if isinstance(cfg["samples"], dict) else []
        listed = ", ".join(names[:6]) + (", ..." if len(names) > 6 else "")
        if d["bam"] is None:
            raise SystemExit(f"--config {a.config} has samples ({listed}): choose one with --sample (or give --bam, "
                             f"--barcodes and --out)")
        say(f"note: --config {a.config} has samples ({listed}) but no --sample was given: only its `reference:` "
            f"block is used")
    if getattr(a, "no_snps", False):
        d["snps"] = None; d["phased"] = False; d["vcf_sample"] = None
    for k in ("fasta", "blacklist", "trf", "centromeres", "chrom_sizes"):
        v = getattr(a, k, None)
        if v:
            ref[k] = v
    gc_fasta = ref.get("fasta")   # before --no-gc clears it: a CRAM may still need it for decoding
    if getattr(a, "no_gc", False):
        ref["fasta"] = None
    if getattr(a, "no_trf", False):
        ref["trf"] = None
    if getattr(a, "no_masks", False):
        ref["blacklist"] = None; ref["trf"] = None; ref["centromeres"] = None
    for w in check_reference(ref, require_fasta=not getattr(a, "no_gc", False)):
        _log("warning:", w)
    if getattr(a, "no_gc", False):
        _log("warning: --no-gc: bins have no GC content; the lasco R caller cannot call this extraction")
    d["ref"] = ref
    if d["bam"] is None and a.config and a.sample:
        raise SystemExit(f"sample {a.sample} in {a.config} has no `bam` key and no --bam was given")
    if d["bam"] is None or d["out"] is None:
        raise SystemExit("need --bam and --out (or --config with --sample)")
    if d["barcodes"] is None:
        raise SystemExit("need --barcodes (whitelist) or a sample with `barcodes` in the yaml")
    for k in ("bam", "barcodes", "snps", "peaks", "barcode_map"):
        if d[k] and not Path(d[k]).exists():
            raise SystemExit(f"--{k.replace('_', '-')} not found: {d[k]}")
    d["reference"] = _cram_reference(d["bam"], getattr(a, "reference", None), gc_fasta)
    if d["peaks"] and not Path(d["peaks"]).is_file():
        raise SystemExit(f"--peaks must be a BED file, not a directory: {d['peaks']}")
    return d


def _cram_reference(bam: str, reference: str | None, gc_fasta: str | None) -> str | None:
    """The FASTA to decode `bam` with: --reference when given; for a CRAM without it, the GC FASTA (--fasta /
    reference.fasta, also under --no-gc); None for a BAM without --reference (a BAM never needs one, so the GC FASTA
    is then not looked at). Fails (SystemExit) when the chosen file does not exist, or when a CRAM has none and
    htslib has no REF_PATH / REF_CACHE."""
    from .bam import is_cram, check_cram_reference
    if reference:
        if not Path(reference).exists():
            raise SystemExit(f"--reference not found: {reference}")
    elif gc_fasta and is_cram(bam):
        if not Path(gc_fasta).exists():
            raise SystemExit(f"--fasta (or reference.fasta of the yaml) not found: {gc_fasta}; the CRAM {bam} needs "
                             f"it to decode its reads (or give --reference)")
        reference = gc_fasta
    check_cram_reference(bam, reference)
    return reference


def _bam_references(bam, index):
    from .bam import open_alignments
    with open_alignments(bam, index_filename=index) as bf:
        return dict(zip(bf.references, bf.lengths))


# chromosomes whose bins may lack GC content: a FASTA without them (or with another length, e.g. chrM as rCRS vs an
# older sequence) is a warning, not an error. The caller uses chrM only as a per-cell read count (frac_chrM).
NO_GC_OK = ("chrM",)


def check_chrom_reference(chroms: list[str], bam_refs: dict, bam: str, sizes: dict, sizes_path: str,
                          fasta: str | None = None) -> list[str]:
    """Fail (SystemExit, before the BAM pass) when a chromosome is not a reference of the BAM, is not in the FASTA
    (when one is given), or when its length in the chromosome sizes or the FASTA differs from the BAM header (another
    assembly or naming). A chromosome missing from the sizes takes the BAM length (not an error). All problems of
    `chroms` are reported in one message. For chrM (NO_GC_OK) a FASTA without it or with another length is a warning:
    its bins get no GC content. Returns those chromosomes (to extract without GC)."""
    from .names import contig_alias as _alias
    fa = None
    if fasta:
        import pysam
        with pysam.FastaFile(str(fasta)) as f:
            fa = dict(zip(f.references, f.lengths))

    def hint(c, names):
        return f" (the names differ by the `chr` prefix: {_alias(c)} there)" if _alias(c) in names else ""
    errs, no_gc = [], []
    for c in chroms:
        if c not in bam_refs:
            errs.append(f"{c} is not a reference of the BAM {bam}{hint(c, bam_refs)}")
            continue
        n = bam_refs[c]
        if c in sizes and sizes[c] != n:
            errs.append(f"{c} has {sizes[c]} bp in the chromosome sizes {sizes_path} but {n} bp in the BAM header {bam}")
        if fa is not None:
            e = (f"{c} is not in the FASTA {fasta}{hint(c, fa)}" if c not in fa else
                 f"{c} has {fa[c]} bp in the FASTA {fasta} but {n} bp in the BAM header {bam}" if fa[c] != n else None)
            if e and c in NO_GC_OK:
                no_gc.append(c)
                _log(f"warning: {e}: its bins get no GC content (the caller uses {c} only as a per-cell read count)")
            elif e:
                errs.append(e)
    if errs:
        raise SystemExit("reference mismatch: " + "; ".join(errs) + ". The BAM, the chromosome sizes (--chrom-sizes; "
                         "default the bundled hg38 sizes) and the FASTA must be of the same assembly and naming")
    return no_gc


def cmd_extract(a):
    from .bam import scan_chrom, flag_fragments, check_barcode_match, F_BLACKLIST, LOOP_COUNTERS
    from .bins import Tiling, annotate_tiling, read_bed_intervals, read_centromere, bed_mask_warning
    from .depth import depth_layers, fraglen_hist, DEPTH_LAYERS, HAP_LAYERS
    from .qc import chrom_qc
    from .writers import (save_csr_dict, write_bgzf_table, fragments_frame, write_json, write_done, read_done,
                          file_fingerprint, cells_digest, LAYER_FILES, DONE_FORMAT)
    from .alleles import check_vcf, load_snps, AlleleAccumulator, CONTIG_PS

    t0 = time.time()
    layers_on = _layers(a.layers)
    _check_binsize(a.binsize)
    reg = _region(a.region)
    if reg and a.chrom and a.chrom != reg[0]:
        raise SystemExit(f"--chrom {a.chrom} and --region {a.region} name different chromosomes; give one of them")
    d = resolve_inputs(a)
    chrom = reg[0] if reg else a.chrom
    if chrom is None:
        raise SystemExit("need --chrom or --region")
    if not getattr(a, "index_checked", False):   # `run` checks the index once, in the parent
        require_index(d["bam"], a.index, allow_stale=getattr(a, "allow_stale_index", False))
    cells, space = translate_barcodes(read_barcodes(d["barcodes"]), d["barcode_map"], log=_log)
    if space != "atac":
        _log(f"whitelist translated {space} via {d['barcode_map']}: {len(cells)} cells")
    sizes = read_chrom_sizes(d["ref"]["chrom_sizes"])
    # the SNPs give the allele layer and the haplotype votes (hap, nsnp, ps) of the fragments table: read with either
    use_snps = bool(d["snps"]) and bool(layers_on & {"alleles", "fragments"})
    bam_refs = _bam_references(d["bam"], a.index)
    no_gc = check_chrom_reference([chrom], bam_refs, d["bam"], sizes, d["ref"]["chrom_sizes"], d["ref"].get("fasta"))
    if chrom not in sizes:
        sizes[chrom] = bam_refs[chrom]
    length = sizes[chrom]
    vcf_sample = None
    if use_snps:   # before the BAM pass: an unusable VCF fails here, not after hours with an empty allele layer
        vcf_sample, warns = check_vcf(d["snps"], [chrom], sample=d["vcf_sample"], reference_names=list(bam_refs))
        for w in warns:
            _log("warning:", w)
    # a --region extraction has its own partial, which `merge` refuses: it never replaces the chromosome's partial
    pdir = Path(d["out"]) / "partials" / (f"region_{chrom}_{reg[1][0]}-{reg[1][1]}" if reg else chrom)
    pdir.mkdir(parents=True, exist_ok=True)
    # DONE of the earlier extraction (`run` removes DONE before its workers start and passes it on as `old_done`)
    old_meta = getattr(a, "old_done", None) or read_done(pdir)
    (pdir / "DONE").unlink(missing_ok=True)
    produce = layers_on & {"depth", "fragments"} | ({"alleles"} if use_snps and "alleles" in layers_on else set())
    for layer in sorted(layers_on - produce):   # requested but not produced (alleles without --snps): drop stale files
        for f in LAYER_FILES[layer]:
            (pdir / f).unlink(missing_ok=True)
    _log(f"lasco {__version__} extract {d['sample']} {chrom} ({length} bp) cells={len(cells)} layers={sorted(layers_on)}")

    # SNPs
    acc = None
    if use_snps:
        snps = load_snps(d["snps"], chrom, phased=d["phased"], region=reg[1] if reg else None, sample=vcf_sample)
        acc = AlleleAccumulator(snps, min_bq=a.min_bq, vote_ps=a.vote_ps)
        _log(f"SNPs on {chrom}: {len(snps)} ({int((snps.hap_of_alt > 0).sum())} phased) from {d['snps']}")
        if snps.n_phased_gt:
            _log(f"warning: {snps.n_phased_gt} SNPs on {chrom} have a phased genotype but --phased was not given: "
                 f"their phase is ignored (no haplotype votes)")
        if snps.n_contig_ps:
            _log(f"warning: {snps.n_contig_ps} phased SNPs on {chrom} have no PS: one phase set per contig is "
                 f"assumed (PS {CONTIG_PS}, VCF specification), i.e. the whole chromosome is taken as correctly "
                 f"phased. Population-only (statistical) phasing of one sample carries switch errors every few "
                 f"megabases, which attenuate the allele signal over large regions; read-based phase sets (PS from "
                 f"e.g. longphase or WhatsHap) are preferable where available")

    # BAM pass
    fr, ctr = scan_chrom(d["bam"], chrom, cells, min_mapq=a.min_mapq, index_filename=a.index,
                         region=reg[1] if reg else None, alleles=acc, reference=d["reference"])
    _log(f"scan: {int(ctr.per_cell[:, 0].sum())} records of listed cells, {len(fr)} passing fragments, "
         f"{int(ctr.per_cell[:, LOOP_COUNTERS.index('n_qcfail')].sum())} QC-fail (0x200) skipped, "
         f"'-' records {ctr.dash['n_records']} (pass {ctr.dash['n_pass']}), unlisted {ctr.unlisted['n_records']}, "
         f"{ctr.seconds:.0f} s")
    if ctr.n_no_cigar:
        _log(f"warning: {ctr.n_no_cigar} primary records have no CIGAR: skipped (not in the per-cell record counts)")
    if ctr.n_no_seq:
        _log(f"warning: {ctr.n_no_seq} passing records of listed cells have no SEQ: counted in depth and fragments, "
             f"no SNP observation")
    bc_warn = check_barcode_match(ctr, cells, chrom)
    if bc_warn:
        _log("WARNING:", bc_warn)

    # masks
    ref = d["ref"]
    blacklist = read_bed_intervals(ref.get("blacklist"), chrom)
    trf = read_bed_intervals(ref.get("trf"), chrom)
    cen = read_centromere(ref["centromeres"], chrom) if ref.get("centromeres") else None
    peaks = read_bed_intervals(d["peaks"], chrom)
    if not getattr(a, "masks_checked", False):   # `run` checks the mask files once, in the parent
        for what, path, iv in (("blacklist", ref.get("blacklist"), blacklist), ("trf", ref.get("trf"), trf),
                               ("peaks", d["peaks"], peaks)):
            w = bed_mask_warning(path, chrom, len(iv[0]), bam_refs, what)
            if w:
                _log("WARNING:", w)
    flag_fragments(fr, blacklist, trf, cen, peaks)
    clean = (fr.flags & F_BLACKLIST) == 0
    n_cells = len(cells)

    params = {"version": __version__, "sample": d["sample"], "bam": d["bam"], "barcodes": d["barcodes"],
              "barcode_space": space, "barcode_map": d["barcode_map"], "chrom": chrom,
              "region": a.region, "binsize": a.binsize, "assign": a.assign, "min_mapq": a.min_mapq, "min_bq": a.min_bq,
              "snps": d["snps"], "phased": d["phased"], "vote_ps": a.vote_ps, "peaks": d["peaks"],
              "layers": _layers_written(layers_on), "ref": ref, "reference": d["reference"],
              "command": " ".join(sys.argv)}

    tiling = Tiling.regular_grid(chrom, length, a.binsize)
    with open(pdir / "cells.txt", "w") as fh:
        fh.write("\n".join(cells) + "\n")

    if "depth" in layers_on:
        bins_df = annotate_tiling(tiling, ref, d["peaks"], gc=chrom not in no_gc)
        layers = depth_layers(fr, tiling, n_cells, assign=a.assign, use=clean, layers=DEPTH_LAYERS)
        obsm = {"fraglen_hist": fraglen_hist(fr, n_cells, use=clean), "mapq_hist": ctr.mapq_hist}
        _log(f"depth: {int(layers['counts'].sum())} counts in {len(tiling)} bins")
        save_csr_dict(pdir / "layers.npz", layers)
        np.savez_compressed(pdir / "obsm.npz", **obsm)
        bins_df.to_csv(pdir / "bins.tsv", sep="\t")
        qc = chrom_qc(fr, ctr, cells, hap_counts=False)
        qc.to_csv(pdir / "qc.tsv", sep="\t")

    hap_assign = a.assign if a.assign != "overlap" else "start"
    if "alleles" in layers_on and acc is not None:
        al = acc.matrices(n_cells)
        al.update(depth_layers(fr, tiling, n_cells, assign=hap_assign, use=clean, layers=HAP_LAYERS))
        save_csr_dict(pdir / "alleles.npz", al)
        sdf = acc.snps.frame(); sdf["n_other"] = acc.n_other; sdf["n_lowbq"] = acc.n_lowbq
        sdf.to_csv(pdir / "snps.tsv", sep="\t")
        aq = chrom_qc(fr, ctr, cells, hap_counts=True)[["n_hapA", "n_hapB", "n_hap_ambig", "n_snp_obs"]]
        aq.to_csv(pdir / "alleles_qc.tsv", sep="\t")
        _log(f"alleles: DP {int(al['DP'].sum())}, AD {int(al['AD'].sum())}, hap-assigned fragments "
             f"{int((fr.hap == 1).sum() + (fr.hap == 2).sum())}, ambiguous {int((fr.hap == 3).sum())}")

    if "fragments" in layers_on:
        write_bgzf_table(pdir / "fragments.tsv.gz", fragments_frame(fr, cells))

    params["seconds"] = round(time.time() - t0, 1)
    params["n_fragments"] = int(len(fr)); params["n_clean"] = int(clean.sum())
    params["dash"] = ctr.dash; params["unlisted"] = ctr.unlisted; params["n_no_cb"] = ctr.n_no_cb
    params["n_no_cigar"] = ctr.n_no_cigar; params["n_no_seq"] = ctr.n_no_seq
    write_json(pdir / "params.json", params)

    # DONE carries what the partial holds and the inputs of each layer; `merge` checks they agree across partials
    cdig = cells_digest(cells)
    common = {"cells": cdig, "bam": file_fingerprint(d["bam"]), "min_mapq": a.min_mapq}
    masks = {k: file_fingerprint(ref.get(k)) for k in ("blacklist", "trf", "centromeres")}
    masks["peaks"] = file_fingerprint(d["peaks"])
    # vote_ps sets each fragment's hap / ps: the fragments table and the alleles layer's hapA / hapB / hap_ambig
    snp_in = {"snps": file_fingerprint(d["snps"]) if acc is not None else None, "phased": bool(d["phased"]) and acc is not None,
              "vcf_sample": vcf_sample, "min_bq": a.min_bq if acc is not None else None,
              "vote_ps": a.vote_ps if acc is not None else None}
    inputs = {"depth": {**common, "binsize": a.binsize, "assign": a.assign, "fasta": file_fingerprint(ref.get("fasta")),
                        **masks},
              "alleles": {**common, "binsize": a.binsize, "assign": hap_assign, **snp_in},
              "fragments": {**common, **masks, **snp_in}}
    lmeta = {}
    for layer, files in LAYER_FILES.items():
        present = [f for f in files if (pdir / f).exists()]
        if layer in produce:
            lmeta[layer] = {"files": present, "inputs": inputs[layer]}
        elif present:   # not requested in this run: kept from an earlier run (inputs unknown if that run was older)
            lmeta[layer] = (old_meta["layers"][layer] if old_meta and layer in old_meta["layers"]
                            else {"files": present, "inputs": None})
    write_done(pdir, {"format": DONE_FORMAT, "version": __version__, "chrom": chrom, "region": a.region,
                      "length": int(length), "binsize": a.binsize, "cells": cdig, "n_cells": n_cells, "layers": lmeta})
    _log(f"done {chrom} in {params['seconds']} s -> {pdir}")
    return 0


# ----------------------------------------------------------------------------------------------- merge
def cmd_merge(a):
    from .merge import merge_sample, default_chroms
    chroms = a.chroms.split(",") if a.chroms else None
    out = a.out
    bam = None
    if a.config and a.sample:
        cfg = load_yaml(a.config); sc = sample_from_config(cfg, a.sample, log=_log, source=a.config)
        out = out or sc.out; bam = sc.bam
        if chroms is None and sc.chroms_set:
            chroms = list(sc.chroms)
    if out is None:
        raise SystemExit("merge: need --out (the sample output directory) or --config with --sample")
    if chroms is None:   # not given: the chromosomes `run` extracts (those of the BAM); one without a partial is missing
        chroms, how = default_chroms(out, bam=bam)
        P = Path(out) / "partials"
        other = sorted(p.name for p in P.iterdir() if p.name not in MAIN_CHROMS and not p.name.startswith("region_")
                       and (p / "DONE").exists()) if P.is_dir() else []
        if chroms:
            _log(f"merge: --chroms not given: {how}: {', '.join(chroms)}"
                 + (f"; partials of {', '.join(other)} are merged only when named in --chroms" if other else ""))
    s = merge_sample(out, chroms, tag=a.tag, allow_missing=a.allow_missing, log=_log)
    _log(json.dumps({k: v for k, v in s.items() if k != "params"}, default=str))
    return 0


# ----------------------------------------------------------------------------------------------- run
def _run_one(ns):
    """One chromosome of `run` (in a worker process); returns (chrom, exit code, message)."""
    try:
        return ns.chrom, cmd_extract(ns), ""
    except SystemExit as e:
        return ns.chrom, 1, str(e)
    except Exception as e:  # noqa: BLE001 - reported per chromosome, the run fails at the end
        return ns.chrom, 1, f"{type(e).__name__}: {e}"


def cmd_run(a):
    """extract on every chromosome (a process pool of --jobs workers), then merge: the portable alternative to one
    cluster job per chromosome."""
    import copy
    from concurrent.futures import ProcessPoolExecutor
    from .alleles import check_vcf
    from .bins import read_bed_intervals, bed_mask_warning
    layers_on = _layers(a.layers)
    _check_binsize(a.binsize)
    d = resolve_inputs(a)
    # the index once, here (the workers do not check it again)
    require_index(d["bam"], a.index, allow_stale=getattr(a, "allow_stale_index", False))
    present = _bam_references(d["bam"], a.index)
    if a.chroms or d["chroms_set"]:   # requested explicitly: every one must be a reference of the BAM, checked up front
        chroms = a.chroms.split(",") if a.chroms else list(d["chroms"])
        absent = [c for c in chroms if c not in present]
        if absent:
            raise SystemExit(f"run: {', '.join(absent)} not in the BAM header (requested with "
                             f"{'--chroms' if a.chroms else 'the yaml chroms'}); leave them out")
    else:
        chroms = [c for c in MAIN_CHROMS if c in present]
    if not chroms:
        raise SystemExit("run: no chromosomes (none of chr1-22, X, Y, M in the BAM header; give --chroms)")
    # once for all chromosomes, before any worker starts (extract checks its chromosome again)
    check_chrom_reference(chroms, present, d["bam"], read_chrom_sizes(d["ref"]["chrom_sizes"]), d["ref"]["chrom_sizes"],
                          d["ref"].get("fasta"))
    if d["snps"] and layers_on & {"alleles", "fragments"}:   # once, before any BAM pass (per-chromosome warnings
        check_vcf(d["snps"], [], sample=d["vcf_sample"], reference_names=list(present))   # come from extract)
    # mask files once (on the first chromosome): one that applies nothing because of its contig names is warned about
    for what, path in (("blacklist", d["ref"].get("blacklist")), ("trf", d["ref"].get("trf")), ("peaks", d["peaks"])):
        w = bed_mask_warning(path, chroms[0], len(read_bed_intervals(path, chroms[0])[0]) if path else 0, present, what)
        if w:
            _log("WARNING:", w)
    jobs = max(1, min(a.jobs, len(chroms)))
    _log(f"run: {len(chroms)} chromosomes, {jobs} parallel jobs -> {d['out']}")
    # DONE means "finished in this run": removed for every chromosome before any worker starts (a chromosome queued
    # but never started, e.g. after a worker was killed, must not keep the marker of an earlier run); its metadata is
    # passed to extract, which keeps the inputs of layers this run does not rewrite
    from .writers import read_done
    nss = []
    for c in chroms:
        ns = copy.copy(a); ns.chrom = c; ns.region = None; ns.out = d["out"]
        ns.index_checked = True; ns.masks_checked = True; ns.config_checked = True
        pdir = Path(d["out"]) / "partials" / c
        ns.old_done = read_done(pdir)
        (pdir / "DONE").unlink(missing_ok=True)
        nss.append(ns)
    fails = []
    if jobs == 1:
        res = [_run_one(ns) for ns in nss]
    else:
        from concurrent.futures.process import BrokenProcessPool
        try:
            with ProcessPoolExecutor(max_workers=jobs) as ex:
                res = list(ex.map(_run_one, nss))
        except BrokenProcessPool:   # a worker was killed (e.g. by the out-of-memory killer) or crashed
            P = Path(d["out"]) / "partials"
            undone = [c for c in chroms if not (P / c / "DONE").exists()]
            raise SystemExit(f"run: a worker process died (killed, e.g. by the out-of-memory killer, or crashed); "
                             f"chromosomes without a finished partial (no DONE): {', '.join(undone) or 'none'}. "
                             f"Finished partials are kept in {P}. Run again with a lower --jobs (now {jobs}; each "
                             f"worker needs memory for one chromosome), or extract the missing chromosomes with "
                             f"`lasco extract --chrom <chrom>` and then `lasco merge`") from None
    for c, code, msg in res:
        if code != 0:
            fails.append(c); _log(f"run: {c} failed {msg}")
    if fails:
        raise SystemExit(f"run: extraction failed on {', '.join(fails)}; partials in {d['out']}/partials")
    from .merge import merge_sample
    s = merge_sample(d["out"], chroms, tag=a.tag)   # tag None: from the bin size of the depth partials
    _log(json.dumps({k: v for k, v in s.items() if k != "params"}, default=str))
    return 0


# ----------------------------------------------------------------------------------------------- select-hets
def cmd_select_hets(a):
    from .hets import select_hets
    split = lambda s: [c for c in s.split(",") if c]
    select_hets(a.vcf, a.out, loci=a.loci, contigs=split(a.contigs) if a.contigs else None,
                no_loci_contigs=split(a.no_loci_contigs), min_gq=a.min_gq, min_dp=a.min_dp, dp_quantile=a.dp_quantile,
                stats=a.stats, log=_log, sample=a.sample)
    return 0


# ----------------------------------------------------------------------------------------------- hybrid-phase
def cmd_hybrid_phase(a):
    from .hybrid import hybrid_phase
    hybrid_phase(a.blocks, a.population, a.out, contigs=[c for c in a.contigs.split(",") if c] if a.contigs else None,
                 sample=a.sample, population_sample=a.population_sample, imputed_flag=a.imputed_flag or None,
                 min_votes=a.min_votes, fill_unphased=a.fill_unphased, block_tsv=a.block_tsv, chrom_tsv=a.chrom_tsv,
                 log=_log)
    return 0


# ----------------------------------------------------------------------------------------------- alleles-cdna
def cmd_alleles_cdna(a):
    """UMI-collapsed allele counts and per-UMI haplotype votes from the cDNA genome BAM (one chromosome), written to
    <out>/partials_cdna/<chrom>/ (then `merge-cdna`). See lasco.cdna."""
    import pandas as pd
    from .alleles import check_vcf, load_snps, AlleleAccumulator
    from .cdna import (scan_cdna, collapse_umis, allele_matrices, unit_votes, read_rna2atac, PARTIAL_FILES,
                       VOTE_COLUMNS, MIN_TAGGED_READS_NO_CELL)
    from .writers import save_csr_dict, write_json, write_done, file_fingerprint, cells_digest, DONE_FORMAT

    t0 = time.time()
    _check_binsize(a.binsize)
    if not a.umi_tag:
        raise SystemExit("--umi-tag must name the UMI tag of the cDNA BAM (e.g. UB for corrected, UR for raw UMIs)")
    for k in ("bam", "snps", "barcodes", "barcode_map", "reference"):
        v = getattr(a, k)
        if v and not Path(v).exists():
            raise SystemExit(f"--{k.replace('_', '-')} not found: {v}")
    from .bam import check_cram_reference
    check_cram_reference(a.bam, a.reference)
    require_index(a.bam, a.index, allow_stale=a.allow_stale_index)
    cells, space = translate_barcodes(read_barcodes(a.barcodes), a.barcode_map, log=_log)
    if space != "atac":
        _log(f"whitelist translated {space} via {a.barcode_map}: {len(cells)} cells")
    refs = _bam_references(a.bam, a.index)
    if a.chrom not in refs:
        raise SystemExit(f"{a.chrom} is not a reference of the cDNA BAM {a.bam}")
    vcf_sample, warns = check_vcf(a.snps, [a.chrom], sample=a.vcf_sample, reference_names=list(refs))
    for w in warns:
        _log("warning:", w)
    snps = load_snps(a.snps, a.chrom, phased=a.phased, sample=vcf_sample)
    n_ph = int((snps.hap_of_alt > 0).sum())
    _log(f"lasco {__version__} alleles-cdna {a.chrom}: {len(cells)} cells, {len(snps)} SNPs ({n_ph} phased) from "
         f"{a.snps}, UMI tag {a.umi_tag}, barcode tag {a.cb_tag}")
    if snps.n_phased_gt:
        _log(f"warning: {snps.n_phased_gt} SNPs on {a.chrom} have a phased genotype but --phased was not given: no "
             f"haplotype votes")
    acc = AlleleAccumulator(snps, min_bq=a.min_bq)
    rna2atac = read_rna2atac(a.barcode_map)
    # DONE goes before the BAM scan (as in extract): a rerun that dies on the way never leaves the earlier partial
    # marked finished
    pdir = Path(a.out) / "partials_cdna" / a.chrom
    pdir.mkdir(parents=True, exist_ok=True)
    (pdir / "DONE").unlink(missing_ok=True)
    obs, ctr = scan_cdna(a.bam, a.chrom, cells, acc, rna2atac, umi_tag=a.umi_tag, cb_tag=a.cb_tag,
                         min_mapq=a.min_mapq, index_filename=a.index, reference=a.reference)
    n_tagged = ctr["n_reads"] - ctr["n_skipped_flag"] - ctr["n_mapq_fail"] - ctr["n_no_cb"]
    if n_tagged > 0 and ctr["n_no_umi"] == n_tagged:
        _log(f"alleles-cdna {a.chrom}: counters {json.dumps(ctr)}")
        raise SystemExit(f"alleles-cdna {a.chrom}: none of the {n_tagged} passing reads with a {a.cb_tag} tag has a "
                         f"{a.umi_tag} tag: is it the UMI tag of this BAM (corrected UMIs are often UB, raw UR)?")
    if ctr["n_no_umi"]:
        _log(f"warning: {ctr['n_no_umi']} passing reads without a {a.umi_tag} tag (or an empty one) were skipped")
    mapped = ctr["n_mapped_direct"] + ctr["n_mapped_via_map"]
    n_both = n_tagged - ctr["n_no_umi"]   # passing reads with both tags
    if mapped == 0 and n_both > 0:
        hint = "" if a.barcode_map else \
            " (a cDNA BAM's barcodes are usually GEX barcodes: give the --barcode-map of the DNA cells)"
        if n_both >= MIN_TAGGED_READS_NO_CELL:
            _log(f"alleles-cdna {a.chrom}: counters {json.dumps(ctr)}")
            raise SystemExit(f"alleles-cdna {a.chrom}: none of the {n_both} passing reads with a {a.cb_tag} and a "
                             f"{a.umi_tag} tag has the barcode of a listed cell{hint}")
        _log(f"WARNING: no read's {a.cb_tag} matched a listed cell ({n_both} passing reads with both tags, fewer than "
             f"{MIN_TAGGED_READS_NO_CELL})" + hint)
    cu, uu, su, call = collapse_umis(obs["cell"], obs["umi"], obs["snp"], obs["allele"])
    del obs
    al = allele_matrices(cu, su, call, len(cells), len(snps))
    votes = unit_votes(cu, uu, su, call, snps, a.binsize)
    votes.insert(1, "chrom", a.chrom)
    votes["cell"] = np.asarray(cells, dtype=object)[votes["cell"].to_numpy()] if len(votes) else pd.Series(dtype=str)
    votes = votes[VOTE_COLUMNS]
    save_csr_dict(pdir / "alleles.npz", al)
    sdf = snps.frame(); sdf["n_other"] = acc.n_other; sdf["n_lowbq"] = acc.n_lowbq
    sdf.to_csv(pdir / "snps.tsv", sep="\t")
    votes.to_csv(pdir / "votes.tsv", sep="\t", index=False)
    with open(pdir / "cells.txt", "w") as fh:
        fh.write("\n".join(cells) + "\n")
    counts = dict(ctr, n_umi_snp_calls=int(len(cu)), n_umi_votes=int(votes.nA.sum() + votes.nB.sum()))
    params = {"version": __version__, "bam": a.bam, "reference": a.reference, "snps": a.snps, "phased": bool(a.phased), "vcf_sample": vcf_sample,
              "barcodes": a.barcodes, "barcode_space": space, "barcode_map": a.barcode_map, "chrom": a.chrom,
              "cb_tag": a.cb_tag, "umi_tag": a.umi_tag, "binsize": a.binsize, "min_mapq": a.min_mapq,
              "min_bq": a.min_bq, "counts": counts, "seconds": round(time.time() - t0, 1), "command": " ".join(sys.argv)}
    write_json(pdir / "params.json", params)
    cdig = cells_digest(cells)
    inputs = {"cells": cdig, "bam": file_fingerprint(a.bam), "snps": file_fingerprint(a.snps), "phased": bool(a.phased),
              "vcf_sample": vcf_sample, "barcode_map": file_fingerprint(a.barcode_map), "cb_tag": a.cb_tag,
              "umi_tag": a.umi_tag, "binsize": a.binsize, "min_mapq": a.min_mapq, "min_bq": a.min_bq}
    write_done(pdir, {"format": DONE_FORMAT, "version": __version__, "chrom": a.chrom, "cells": cdig,
                      "n_cells": len(cells), "layers": {"cdna": {"files": PARTIAL_FILES, "inputs": inputs}}})
    _log(f"alleles-cdna {a.chrom}: reads {ctr['n_reads']}, of listed cells {mapped} (via the map "
         f"{ctr['n_mapped_via_map']}), with a SNP {ctr['n_reads_with_snp']}, UMI x SNP calls {len(cu)}, UMI votes "
         f"{counts['n_umi_votes']}, {params['seconds']} s -> {pdir}")
    return 0


def cmd_merge_cdna(a):
    from .cdna import merge_cdna
    s = merge_cdna(a.out, a.chroms.split(",") if a.chroms else None, log=_log)
    _log(json.dumps({k: v for k, v in s.items() if k != "params"}, default=str))
    return 0


# ----------------------------------------------------------------------------------------------- combine
def _label_list(s: str | None) -> list[str] | None:
    return [x for x in s.split(",") if x] if s else None


def cmd_combine(a):
    from .combine import combine_extractions
    s = combine_extractions(a.out, a.inputs, labels=_label_list(a.labels), normal=_label_list(a.normal),
                            jobs=max(1, a.jobs), cdna=not a.no_cdna, log=_log)
    _log(json.dumps({k: v for k, v in s.items() if k not in ("params", "libraries")}, default=str))
    return 0


def cmd_combine_cdna(a):
    from .combine import combine_cdna
    s = combine_cdna(a.out, a.inputs, labels=_label_list(a.labels), log=_log)
    _log(json.dumps(s, default=str))
    return 0


# ----------------------------------------------------------------------------------------------- parser
def build_parser():
    p = argparse.ArgumentParser(prog="lasco", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("index-check", help="check the BAM index (and optionally rebuild it at a separate path, e.g. in the output "
                                           "directory); exits 1 when the index is missing or older than the BAM and was not rebuilt")
    s.add_argument("--bam", required=True, help="BAM or CRAM"); s.add_argument("--index", help="existing .bai / .csi "
                                                                                          "(.crai for a CRAM) to check")
    s.add_argument("--reindex", help="write a fresh .bai (.crai for a CRAM) to this path when missing/stale (use with "
                                     "--index in extract / run)")
    s.add_argument("--force", action="store_true"); s.add_argument("--threads", type=int, default=8)
    s.set_defaults(func=cmd_index_check)

    s = sub.add_parser("extract", help="one chromosome: depth, alleles, fragments, qc partials (then `merge`)")
    s.add_argument("--chrom"); s.add_argument("--region", help="chrom:start-end (0-based half-open; records by start); "
                                                              "written to partials/region_<chrom>_<start>-<end>, "
                                                              "which `merge` does not merge (testing / inspection)")
    add_extract_args(s)
    s.set_defaults(func=cmd_extract)

    s = sub.add_parser("run", help="extract every chromosome in parallel, then merge (one command per sample)")
    s.add_argument("--chroms", help="comma list (default: the yaml sample's chroms, else chr1-22, X, Y, M in the BAM)")
    s.add_argument("--jobs", type=int, default=4, help="chromosomes extracted in parallel (memory: ~2-9 GB each)")
    s.add_argument("--tag", help="bins_<tag>.h5ad (default: from --binsize, 100kb for 100000, 50kb, 1Mb, else <n>bp; "
                                 "the R caller finds the bins file of the directory: other bins_*.h5ad files there are "
                                 "removed)")
    add_extract_args(s)
    s.set_defaults(func=cmd_run, chrom=None, region=None)

    s = sub.add_parser("select-hets", help="heterozygous SNVs of a phased VCF for the allele layer (see lasco.hets)")
    s.add_argument("--vcf", required=True, help="phased VCF (bgzip + tabix), e.g. Clair3 + longphase")
    s.add_argument("--out", required=True, help="output .vcf.gz (a .tbi is written next to it)")
    s.add_argument("--loci", help="population sites VCF (bgzip + tabix; recommended, e.g. 1000 Genomes SNVs)")
    s.add_argument("--contigs", help="comma list (default chr1-22, chrX)")
    s.add_argument("--no-loci-contigs", default="chrX", help="contigs kept without the loci intersect ('' for none)")
    s.add_argument("--min-gq", type=int, default=10); s.add_argument("--min-dp", type=int, default=20)
    s.add_argument("--dp-quantile", type=float, default=0.99); s.add_argument("--stats", help="per-contig counts TSV")
    s.add_argument("--sample", help="sample column of --vcf to select from (required when the VCF has several samples)")
    s.set_defaults(func=cmd_select_hets)

    s = sub.add_parser("hybrid-phase", help="orient read-backed phase blocks with a population-phased VCF: one phase set "
                                            "per contig (normal-tissue mode; see lasco.hybrid)")
    s.add_argument("--blocks", required=True, help="read-backed phased VCF (GT | + PS), e.g. longphase or the select-hets "
                                                   "output")
    s.add_argument("--population", required=True, help="population-phased VCF / BCF of the same sample (e.g. "
                                                       "SHAPEIT4 run with read-backed phase sets, --use-PS, or "
                                                       "Beagle 5), or a pattern with {chrom} for one file per contig")
    s.add_argument("--out", required=True, help="output .vcf.gz (a .tbi is written next to it)")
    s.add_argument("--contigs", help="comma list of contigs to orient (default all; others are written unchanged)")
    s.add_argument("--sample", help="sample of --blocks (default: the only one)")
    s.add_argument("--population-sample", help="sample of --population (default: the --blocks sample, else the only one)")
    s.add_argument("--imputed-flag", default="IMP", help="INFO flag of imputed population markers, which never vote "
                                                         "('' for none)")
    s.add_argument("--min-votes", type=int, default=1, help="minimum voting sites to orient a block")
    s.add_argument("--fill-unphased", action="store_true", help="hets outside the blocks take the population phase")
    s.add_argument("--block-tsv", help="per-block report TSV"); s.add_argument("--chrom-tsv", help="per-contig report TSV")
    s.set_defaults(func=cmd_hybrid_phase)

    s = sub.add_parser("merge", help="merge chromosome partials into h5ad / tsv outputs")
    s.add_argument("--config"); s.add_argument("--sample"); s.add_argument("--out", help="sample output directory")
    s.add_argument("--chroms", help="comma list (default: the yaml sample's chroms, else, as `run`, the chromosomes of "
                                    "chr1-22, X, Y, M in the BAM header (the BAM recorded in the partials; when it "
                                    "cannot be read, those with a partial directory))")
    s.add_argument("--tag", help="bins_<tag>.h5ad (default: from the bin size of the partials, as in `run`)")
    s.add_argument("--allow-missing", action="store_true",
                   help="merge although some chromosomes to merge (--chroms, the yaml chroms, or the default set) "
                        "have no finished partial; they are listed as `missing` in summary.json (default: fail and "
                        "list them)")
    s.set_defaults(func=cmd_merge)

    s = sub.add_parser("alleles-cdna", help="cDNA allele layer, one chromosome: UMI-collapsed allele counts and per-UMI "
                                            "haplotype votes at the DNA's het SNPs from the cDNA genome BAM of the same "
                                            "nuclei (then `merge-cdna`; see lasco.cdna)")
    s.add_argument("--bam", required=True, help="cDNA genome BAM or CRAM (spliced alignments; cell barcode and UMI tags)")
    s.add_argument("--index", help=".bai / .csi (.crai for a CRAM) to use instead of the one next to the BAM")
    s.add_argument("--reference", help="reference FASTA the CRAM was written against (needed for a CRAM unless htslib "
                                       "finds it via REF_PATH / REF_CACHE; ignored for a BAM)")
    s.add_argument("--allow-stale-index", action="store_true", help="use an index older than the BAM with a warning")
    s.add_argument("--snps", required=True, help="the het SNP VCF of the DNA extraction (same selection, bgzip + tabix)")
    s.add_argument("--phased", action="store_true", help="read the phase (GT | and PS): needed for haplotype votes")
    s.add_argument("--vcf-sample", help="sample column of --snps (required when the VCF has several samples)")
    s.add_argument("--barcodes", required=True, help="the DNA cell list (ATAC barcodes, one per line; an RNA-space list "
                                                     "is translated with --barcode-map)")
    s.add_argument("--barcode-map", help="TSV with columns atac_barcode, rna_barcode: translates the cDNA reads' GEX "
                                         "barcodes to the ATAC barcodes of the DNA cells")
    s.add_argument("--out", required=True, help="output directory (partials_cdna/<chrom>/ is created; may be the DNA "
                                                "extraction directory, whose outputs are not touched)")
    s.add_argument("--chrom", required=True)
    s.add_argument("--umi-tag", required=True, help="UMI tag of the BAM; no default because pipelines differ (e.g. UB = "
                                                    "corrected, UR = raw UMIs)")
    s.add_argument("--cb-tag", default="CB", help="cell barcode tag (default CB)")
    s.add_argument("--binsize", type=int, default=100_000,
                   help="bin of the vote units: one vote per cell x UMI x (phase set, bin) (default 100000 = the unit of "
                        "the R function cdna_support())")
    s.add_argument("--min-mapq", type=int, default=30); s.add_argument("--min-bq", type=int, default=10)
    s.set_defaults(func=cmd_alleles_cdna)

    s = sub.add_parser("merge-cdna", help="merge the cDNA partials into alleles_cdna.h5ad, cdna_votes.tsv.gz and "
                                          "summary_cdna.json (the DNA outputs of the directory are not touched)")
    s.add_argument("--out", required=True, help="the --out directory of alleles-cdna")
    s.add_argument("--chroms", help="comma list, in the order of the DNA layer (the chromosomes and order of its "
                                    "alleles_dna.h5ad); each needs a finished partial, other partials are ignored "
                                    "(default: every partial under partials_cdna/ in the order chr1-22, X, Y, M, then "
                                    "the others alphabetically, a `chr` prefix optional; a partial without DONE is an "
                                    "error)")
    s.set_defaults(func=cmd_merge_cdna)

    s = sub.add_parser("combine", help="join the extraction directories of several libraries of one sample (same bins, "
                                       "options and phased VCF) into one, cell ids <barcode>-<label> (see lasco.combine)")
    s.add_argument("inputs", nargs="+", metavar="DIR", help="extraction directories (finished `run` / `merge`), one per "
                                                             "library")
    s.add_argument("--out", required=True, help="output directory (new, or without summary.json and partials/)")
    s.add_argument("--labels", help="comma list, one label per input in their order (letters, digits, _ or .; not 1 or NA); "
                                    "cell ids become <barcode>-<label> and cells_qc.tsv / cell_meta.tsv get a `library` "
                                    "column (default L1,L2,...)")
    s.add_argument("--normal", help="comma list of labels whose cells are copy-number normal (e.g. a matched normal "
                                    "library): `flat` TRUE in cell_meta.tsv (call_scn.R --cell-meta; tumour mode fits its "
                                    "input null on them)")
    s.add_argument("--jobs", type=int, default=4, help="chromosomes of the fragment tables merged in parallel (default 4; "
                                                       "the tables are streamed, little memory per job)")
    s.add_argument("--no-cdna", action="store_true", help="do not combine the cDNA layers of the inputs (by default "
                                                          "combined when every input holds one)")
    s.set_defaults(func=cmd_combine)

    s = sub.add_parser("combine-cdna", help="combine per-library cDNA layers (merge-cdna outputs) into a directory written "
                                            "by `combine`")
    s.add_argument("inputs", nargs="+", metavar="DIR", help="cDNA layer directories (the --out of merge-cdna), one per "
                                                             "library, in the order of the combined directory's libraries")
    s.add_argument("--out", required=True, help="the directory written by `lasco combine`")
    s.add_argument("--labels", help="comma list of the libraries' labels, in the order of the inputs (default: the labels "
                                    "of the combined directory, in its order)")
    s.set_defaults(func=cmd_combine_cdna)
    return p


def add_extract_args(s):
    """Options shared by `extract` (one chromosome) and `run` (all chromosomes)."""
    s.add_argument("--config", help="sample yaml (layout: inst/extdata/sample_template.yaml of the lasco R package)")
    s.add_argument("--sample", help="sample key of the yaml")
    s.add_argument("--bam", help="DNA BAM or CRAM (a CRAM needs its reference FASTA: --reference, else --fasta)")
    s.add_argument("--index", help=".bai / .csi (.crai for a CRAM) to use instead of the one next to the BAM")
    s.add_argument("--reference", help="reference FASTA the CRAM was written against (default: --fasta; ignored for a "
                                       "BAM)")
    s.add_argument("--allow-stale-index", action="store_true",
                   help="use an index older than the BAM (by modification time) with a warning instead of failing: for "
                        "an index known to match its BAM, e.g. files copied with new modification times")
    s.add_argument("--barcodes", help="cell whitelist (one barcode per line)")
    s.add_argument("--barcode-map", help="TSV with columns atac_barcode, rna_barcode: a whitelist in RNA-barcode space "
                                         "(e.g. 10x Multiome GEX barcodes) is translated to the ATAC barcodes of the "
                                         "BAM's CB tag")
    s.add_argument("--out", help="sample output directory (partials/<chrom>/ is created)")
    s.add_argument("--binsize", type=int, default=100_000)
    s.add_argument("--assign", default="start", choices=["start", "midpoint", "end5", "overlap"],
                   help="fragment position counted in a bin: start, midpoint, 5' end, or every bin it overlaps "
                        "(default start)")
    s.add_argument("--snps", help="VCF(.gz, indexed) of het SNPs"); s.add_argument("--phased", action="store_true")
    s.add_argument("--vcf-sample", help="sample column of --snps to use (required when the VCF has several samples; "
                                        "yaml: vcf_sample)")
    s.add_argument("--no-snps", action="store_true", help="ignore the yaml VCF")
    s.add_argument("--vote-ps", default="first", choices=["first", "majority"],
                   help="phase sets in a fragment's haplotype vote: first = majority over all its phased SNPs, filed "
                        "under the phase set of the first one (default); majority = only the SNPs of the phase set "
                        "holding most of its phased SNP observations vote (a tie between phase sets is ambiguous)")
    s.add_argument("--peaks", help="peak BED file for FRiP / peak_bp (optional)")
    s.add_argument("--min-mapq", type=int, default=30); s.add_argument("--min-bq", type=int, default=10)
    s.add_argument("--layers", default=DEFAULT_LAYERS,
                   help=f"comma list of {','.join(LAYER_CHOICES)} (default {DEFAULT_LAYERS}: what the R caller reads; "
                        f"the per-cell QC tables come with depth and alleles)")
    s.add_argument("--fasta", help="reference FASTA (hg38, chr names; required: GC per bin)")
    s.add_argument("--blacklist", help="blacklist BED (default: the bundled ENCODE hg38 blacklist v2)")
    s.add_argument("--trf", help="tandem-repeat BED (optional)")
    s.add_argument("--centromeres", help="centromere table (default: the bundled hg38 table)")
    s.add_argument("--chrom-sizes", help="chromosome sizes (default: the bundled hg38 sizes)")
    s.add_argument("--no-gc", action="store_true", help="no FASTA: no GC per bin (the output is not callable)")
    s.add_argument("--no-trf", action="store_true", help="no tandem-repeat mask")
    s.add_argument("--no-masks", action="store_true", help="no blacklist, TRF or centromere masks")


def main(argv=None):
    a = build_parser().parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    sys.exit(main())
