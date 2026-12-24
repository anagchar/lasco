"""One pass over a chromosome of a SPLONGGET DNA BAM: record filter, fragment arrays, per-cell record counters.

Filter (see vignette("lasco-inputs", package = "lasco")): primary, not duplicate, not QC-fail (0x200; counted in
`n_qcfail`), with a CIGAR (a primary record without one has no reference span: skipped before the per-record counters,
like an unmapped record, and counted in `n_no_cigar`, a key of params.json and summary.json), MAPQ >= min_mapq, CB in the whitelist (a CB that is not listed but whose form without a trailing "-1" is
listed counts for that cell); "-" (unassigned) is counted and dropped; secondaries are counted and skipped;
supplementaries are counted and skipped but the primary's SA tag sets `has_SA`. Blacklist / TRF / centromere / peak
membership is flagged after the loop (bins.py). A passing record without SEQ (`*`) is a fragment like any other (depth
layers, fragments table) but carries no SNP observation (hap 0, nsnp 0, ps -1); such fragments are counted in
`n_no_seq` (params.json, summary.json). Fragments
whose start is in the blacklist are not "clean" (cli.py: `clean = (flags & F_BLACKLIST) == 0`): they are left out of the
depth layers, the fragment-length histogram and the per-bin hapA / hapB / hap_ambig layers, and kept in the fragments
table with the flag bit set. The allele pass runs inside the loop, before the flags are set, so their SNP observations
are in the allele counts (AD / DP) and their `hap` / `nsnp` / `ps` are in the fragments table (and in the per-cell
n_hapA / n_hapB / n_snp_obs QC) like those of any other fragment; the R caller's `votes_clean` option drops them from
the molecule votes.
"""
from __future__ import annotations

import time
from array import array
from dataclasses import dataclass, field

import numpy as np
import pysam

from .names import parse_name


def is_cram(path) -> bool:
    """True when `path` is a CRAM file (by its magic bytes `CRAM`; by the .cram suffix when it cannot be read)."""
    try:
        with open(path, "rb") as fh:
            return fh.read(4) == b"CRAM"
    except OSError:
        return str(path).endswith(".cram")


def check_cram_reference(path, reference) -> None:
    """Fail (SystemExit) when `path` is a CRAM and no reference FASTA is given and htslib has no REF_PATH / REF_CACHE
    to find one: decoding the read sequences of a CRAM needs the FASTA it was compressed against."""
    import os
    if reference or not is_cram(path) or os.environ.get("REF_PATH") or os.environ.get("REF_CACHE"):
        return
    raise SystemExit(f"{path} is a CRAM: give the reference FASTA it was written against (--reference, or --fasta), "
                     f"or set REF_PATH / REF_CACHE for htslib")


def cram_read_error(path, reference, err: OSError) -> SystemExit:
    """The error to raise when reading the records of `path` fails with `err`. For a CRAM the usual cause is a
    reference other than the one it was written against: htslib then stops on an MD5 mismatch (printed above) and
    pysam reports only a `truncated file`."""
    return SystemExit(f"reading the CRAM {path} failed ({err}): is {reference or 'the reference found via REF_PATH'} "
                      f"the FASTA it was written against? (htslib reports an MD5 mismatch when it is not)")


def open_alignments(path, index_filename: str | None = None, reference: str | None = None,
                    check_sq: bool = True) -> pysam.AlignmentFile:
    """Open a BAM or CRAM for reading (format detected by htslib). `reference`: the FASTA a CRAM was written against
    (ignored for a BAM)."""
    kw = {"index_filename": index_filename, "check_sq": check_sq}
    if reference and is_cram(path):
        kw["reference_filename"] = str(reference)
    return pysam.AlignmentFile(str(path), "r", **kw)

# fragment flag bits
F_HAS_SA = 1
F_MAPQ60 = 2
F_PIECE_MULTI = 4
F_BLACKLIST = 8                  # start in the blacklist; "clean" = this bit unset (depth layers; R votes_clean)
F_TRF = 16
F_CENTROMERE = 32
F_PEAK = 64
FLAG_BITS = {"has_SA": F_HAS_SA, "mapq60": F_MAPQ60, "piece_multi": F_PIECE_MULTI, "blacklist": F_BLACKLIST,
             "trf": F_TRF, "centromere": F_CENTROMERE, "peak": F_PEAK}

MAPQ_BUCKETS = ["mapq0", "mapq1_29", "mapq30_59", "mapq60"]
MIN_UNLISTED_MISMATCH = 1000   # records of unlisted barcodes that, with none of listed cells, mean a whitelist mismatch
LOOP_COUNTERS = ["n_records", "n_secondary", "n_supplementary", "n_duplicate", "n_primary", "n_mapq_fail", "n_pass",
                 "n_qcfail"]   # n_qcfail: primary, non-duplicate records flagged QC-fail (0x200), skipped (not in n_primary)


def mapq_bucket(mq: int) -> int:
    return 0 if mq == 0 else (1 if mq < 30 else (2 if mq < 60 else 3))


@dataclass
class ChromFragments:
    """Fragments that passed the record filter on one chromosome (arrays aligned by index)."""

    chrom: str
    length: int
    cell: np.ndarray            # int32 index into the whitelist
    start: np.ndarray           # int64, 0-based
    end: np.ndarray             # int64, exclusive
    strand: np.ndarray          # int8: 0 forward, 1 reverse
    mapq: np.ndarray            # uint8
    flags: np.ndarray           # uint16 bitfield (FLAG_BITS)
    piece: np.ndarray           # int32 piece index within the raw read
    npieces: np.ndarray         # int32
    read_id: np.ndarray         # uint64 (first 64 bits of the raw-read uuid)
    hap: np.ndarray             # int8: 0 none, 1 hapA, 2 hapB, 3 ambiguous
    nsnp: np.ndarray            # int16 SNP observations on the read
    ps: np.ndarray              # int64 phase set (-1)

    def __len__(self):
        return len(self.start)


@dataclass
class LoopCounters:
    n_cells: int
    per_cell: np.ndarray                       # n_cells x len(LOOP_COUNTERS)
    mapq_hist: np.ndarray                      # n_cells x 4 (primary, non-dup records)
    dash: dict = field(default_factory=lambda: {k: 0 for k in LOOP_COUNTERS})
    unlisted: dict = field(default_factory=lambda: {k: 0 for k in LOOP_COUNTERS})
    n_no_cb: int = 0
    n_no_cigar: int = 0   # primary, non-dup, non-QC-fail records (CB set, any barcode) without CIGAR: skipped, uncounted
    n_no_seq: int = 0     # passing fragments of listed cells without SEQ: used, but no SNP observation
    seconds: float = 0.0
    unlisted_examples: list = field(default_factory=list)   # a few unlisted CB values (for the mismatch message)


def _count(d: dict, flag: int, mq: int, min_mapq: int):
    d["n_records"] += 1
    if flag & 0x100:
        d["n_secondary"] += 1
    elif flag & 0x800:
        d["n_supplementary"] += 1
    elif flag & 0x400:
        d["n_duplicate"] += 1
    elif flag & 0x200:
        d["n_qcfail"] += 1
    else:
        d["n_primary"] += 1
        if mq < min_mapq:
            d["n_mapq_fail"] += 1
        else:
            d["n_pass"] += 1


def scan_chrom(bam_path: str, chrom: str, cells: list[str], min_mapq: int = 30, index_filename: str | None = None,
               region: tuple[int, int] | None = None, alleles=None,
               cb_tag: str = "CB", reference: str | None = None) -> tuple[ChromFragments, LoopCounters]:
    """Scan one chromosome (or a region: records with start in [rstart, rend); the counters count those only) and
    return fragment arrays + counters.

    `alleles` is an AlleleAccumulator (alleles.py) or None; it is called for every passing fragment and returns
    (hap, nsnp, ps). `reference`: the FASTA of a CRAM input (open_alignments()).
    """
    t0 = time.time()
    n_cells = len(cells)
    cidx = {c: i for i, c in enumerate(cells)}
    cnt = np.zeros((n_cells, len(LOOP_COUNTERS)), dtype=np.int64)
    mqh = np.zeros((n_cells, 4), dtype=np.int64)
    ctr = LoopCounters(n_cells, cnt, mqh)
    I_REC, I_SEC, I_SUP, I_DUP, I_PRI, I_MQF, I_PASS, I_QCF = range(8)

    a_cell, a_start, a_end, a_strand = array("i"), array("q"), array("q"), array("b")
    a_mapq, a_flags, a_piece, a_np = array("B"), array("H"), array("i"), array("i")
    a_rid, a_hap, a_nsnp, a_ps = array("Q"), array("b"), array("h"), array("q")

    try:
        with open_alignments(bam_path, index_filename=index_filename, reference=reference) as bam:
            if chrom not in bam.references:
                raise SystemExit(f"{chrom} is not a reference of the BAM {bam_path}")
            length = bam.get_reference_length(chrom)
            rstart, rend = (region if region else (None, None))
            it = bam.fetch(chrom, rstart, rend) if region else bam.fetch(chrom)
            for r in it:
                flag = r.flag
                if flag & 0x4:   # unmapped (placed next to its mate): not a fragment
                    continue
                if region is not None and not (rstart <= r.reference_start < rend):
                    continue
                try:
                    cb = r.get_tag(cb_tag)
                except KeyError:
                    ctr.n_no_cb += 1
                    continue
                if not (flag & 0xF00) and r.reference_end is None:   # primary without CIGAR: no reference span
                    ctr.n_no_cigar += 1
                    continue
                mq = r.mapping_quality
                if cb == "-":
                    _count(ctr.dash, flag, mq, min_mapq)
                    continue
                ci = cidx.get(cb)
                if ci is None and cb.endswith("-1"):
                    ci = cidx.get(cb[:-2])
                if ci is None:
                    _count(ctr.unlisted, flag, mq, min_mapq)
                    if len(ctr.unlisted_examples) < 3 and cb not in ctr.unlisted_examples:
                        ctr.unlisted_examples.append(cb)
                    continue
                row = cnt[ci]
                row[I_REC] += 1
                if flag & 0x100:
                    row[I_SEC] += 1
                    continue
                if flag & 0x800:
                    row[I_SUP] += 1
                    continue
                if flag & 0x400:
                    row[I_DUP] += 1
                    continue
                if flag & 0x200:
                    row[I_QCF] += 1
                    continue
                row[I_PRI] += 1
                mqh[ci, mapq_bucket(mq)] += 1
                if mq < min_mapq:
                    row[I_MQF] += 1
                    continue
                start = r.reference_start
                end = r.reference_end
                row[I_PASS] += 1
                _, rid, piece, npieces, _sign = parse_name(r.query_name)
                fl = 0
                if r.has_tag("SA"):
                    fl |= F_HAS_SA
                if mq >= 60:
                    fl |= F_MAPQ60
                if npieces > 1:
                    fl |= F_PIECE_MULTI
                if r.query_length == 0:   # SEQ `*`: depth and fragment only, no bases to observe SNPs in
                    ctr.n_no_seq += 1
                    hap, nsnp, ps = 0, 0, -1
                elif alleles is not None:
                    hap, nsnp, ps = alleles.process(r, ci, start, end)
                else:
                    hap, nsnp, ps = 0, 0, -1
                a_cell.append(ci); a_start.append(start); a_end.append(end); a_strand.append(1 if flag & 0x10 else 0)
                a_mapq.append(mq if mq < 256 else 255); a_flags.append(fl); a_piece.append(piece); a_np.append(npieces)
                a_rid.append(rid); a_hap.append(hap); a_nsnp.append(nsnp); a_ps.append(ps)
    except OSError as e:   # a CRAM read with another reference stops on an MD5 mismatch
        if is_cram(bam_path):
            raise cram_read_error(bam_path, reference, e) from None
        raise

    ctr.seconds = time.time() - t0
    fr = ChromFragments(
        chrom=chrom, length=length,
        cell=np.frombuffer(a_cell, dtype=np.int32).copy() if len(a_cell) else np.zeros(0, np.int32),
        start=np.frombuffer(a_start, dtype=np.int64).copy() if len(a_start) else np.zeros(0, np.int64),
        end=np.frombuffer(a_end, dtype=np.int64).copy() if len(a_end) else np.zeros(0, np.int64),
        strand=np.frombuffer(a_strand, dtype=np.int8).copy() if len(a_strand) else np.zeros(0, np.int8),
        mapq=np.frombuffer(a_mapq, dtype=np.uint8).copy() if len(a_mapq) else np.zeros(0, np.uint8),
        flags=np.frombuffer(a_flags, dtype=np.uint16).copy() if len(a_flags) else np.zeros(0, np.uint16),
        piece=np.frombuffer(a_piece, dtype=np.int32).copy() if len(a_piece) else np.zeros(0, np.int32),
        npieces=np.frombuffer(a_np, dtype=np.int32).copy() if len(a_np) else np.zeros(0, np.int32),
        read_id=np.frombuffer(a_rid, dtype=np.uint64).copy() if len(a_rid) else np.zeros(0, np.uint64),
        hap=np.frombuffer(a_hap, dtype=np.int8).copy() if len(a_hap) else np.zeros(0, np.int8),
        nsnp=np.frombuffer(a_nsnp, dtype=np.int16).copy() if len(a_nsnp) else np.zeros(0, np.int16),
        ps=np.frombuffer(a_ps, dtype=np.int64).copy() if len(a_ps) else np.zeros(0, np.int64),
    )
    return fr, ctr


def check_barcode_match(ctr: LoopCounters, cells: list[str], chrom: str) -> str | None:
    """Whitelist / BAM barcode mismatch on one chromosome. Raises SystemExit when no record is in a listed cell while
    at least MIN_UNLISTED_MISMATCH records are in unlisted barcodes (the output would be all zeros); returns a warning
    when no record is in a listed cell but fewer unlisted ones exist; else None."""
    n_listed = int(ctr.per_cell[:, 0].sum()) if len(ctr.per_cell) else 0
    n_unl = int(ctr.unlisted["n_records"])
    if n_listed > 0 or n_unl == 0:
        return None
    msg = (f"{chrom}: no record is in a whitelisted cell but {n_unl} are in unlisted barcodes (e.g. "
           f"{', '.join(ctr.unlisted_examples)}; whitelist e.g. {', '.join(cells[:2])}): the whitelist does not match "
           f"the BAM's CB tag (another sample, or a whitelist in RNA-barcode space: use --barcode-map)")
    if n_unl >= MIN_UNLISTED_MISMATCH:
        raise SystemExit(msg)
    return msg


def flag_fragments(fr: ChromFragments, blacklist, trf, centromere, peaks) -> None:
    """Set BLACKLIST (start in blacklist), TRF (start in TRF), CENTROMERE (overlap) and PEAK (overlap) flag bits."""
    from .bins import in_intervals
    if len(fr) == 0:
        return
    fl = fr.flags.astype(np.uint16)
    bs, be = blacklist
    fl |= (in_intervals(fr.start, bs, be) * F_BLACKLIST).astype(np.uint16)
    ts, te = trf
    fl |= (in_intervals(fr.start, ts, te) * F_TRF).astype(np.uint16)
    if centromere is not None:
        cs, ce = centromere
        fl |= (((fr.start < ce) & (fr.end > cs)) * F_CENTROMERE).astype(np.uint16)
    ps, pe = peaks
    if len(ps):
        lo = np.searchsorted(pe, fr.start, side="right")
        hi = np.searchsorted(ps, fr.end, side="left")
        fl |= ((hi > lo) * F_PEAK).astype(np.uint16)
    fr.flags = fl


def index_candidates(bam_path: str) -> list[str]:
    """Index files htslib looks for next to a BAM, in its order (.csi before .bai; tests/test_round4.py checks it with
    pysam): <bam>.csi, <base>.csi, <bam>.bai, <base>.bai (base: the BAM path without .bam). For a CRAM: <cram>.crai,
    <base>.crai (base: the path without .cram)."""
    if is_cram(bam_path):
        base = bam_path[:-5] if bam_path.endswith(".cram") else None
        return [p for p in (bam_path + ".crai", base + ".crai" if base else None) if p]
    base = bam_path[:-4] if bam_path.endswith(".bam") else None
    return [p for ext in (".csi", ".bai") for p in (bam_path + ext, base + ext if base else None) if p]


def check_index(bam_path: str, index_filename: str | None = None) -> dict:
    """Report index presence and staleness (index older than the BAM, by modification time). The index is
    `index_filename` when given, else the first of index_candidates() that exists (.bai or .csi; .crai for a CRAM);
    key `bai` holds its path (<bam>.bai, or <cram>.crai, when there is none)."""
    import os
    found = [p for p in index_candidates(bam_path) if os.path.exists(p)]
    bai = index_filename or (found[0] if found else bam_path + (".crai" if is_cram(bam_path) else ".bai"))
    info = {"bam": bam_path, "bai": bai, "exists": os.path.exists(bai)}
    if info["exists"]:
        info["stale"] = os.path.getmtime(bai) < os.path.getmtime(bam_path)
        info["bai_mtime"] = os.path.getmtime(bai)
    info["bam_mtime"] = os.path.getmtime(bam_path)
    return info


def build_index(bam_path: str, out_bai: str, threads: int = 8) -> str:
    """Build an index with samtools index -o (htslib >= 1.16) into out_bai (a separate path, never next to the input
    BAM): a .bai for a BAM, a .crai for a CRAM."""
    pysam.samtools.index("-@", str(threads), "-o", out_bai, bam_path)
    return out_bai
