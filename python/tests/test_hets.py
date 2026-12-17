"""select-hets (hets.py) with its default DP upper bound: the other select-hets tests pass --dp-quantile 1."""
from __future__ import annotations

import numpy as np
import pysam

from lasco.cli import main
from lasco.hets import select_hets

HDR = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n##contig=<ID=chr2,length=1000000>\n"
       '##FILTER=<ID=LowQual,Description="x">\n'
       '##FORMAT=<ID=GT,Number=1,Type=String,Description="x">\n'
       '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="x">\n'
       '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="x">\n'
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")


def _vcf(tmp_path, rows):
    p = tmp_path / "calls.vcf"
    p.write_text(HDR + "".join(f"{c}\t{pos}\t.\t{ref}\t{alt}\t50\t{flt}\t.\tGT:GQ:DP\t{gt}:{gq}:{dp}\n"
                               for c, pos, ref, alt, flt, gt, gq, dp in rows))
    pysam.tabix_compress(str(p), str(p) + ".gz", force=True)
    pysam.tabix_index(str(p) + ".gz", preset="vcf", force=True)
    return str(p) + ".gz"


def test_select_hets_drops_sites_above_the_dp_quantile_of_the_candidates(tmp_path):
    """60 candidate hets at DP 30-89 on two contigs plus a collapsed repeat at DP 900; the default bound (q0.99 of the
    candidates' DP) drops the repeat only, and with it the sites above the bound. Non-candidates (not PASS, hom, low GQ,
    low DP, indel) are not counted and do not move the bound."""
    good = [("chr1" if i < 40 else "chr2", 1000 + 1000 * i, "A", "G", "PASS", "0|1", 30, 30 + i) for i in range(60)]
    repeat = [("chr1", 900_001, "C", "T", "PASS", "1|0", 30, 900)]
    other = [("chr1", 950_001, "A", "G", "LowQual", "0|1", 30, 40), ("chr1", 960_001, "A", "G", "PASS", "1|1", 30, 40),
             ("chr2", 970_001, "A", "G", "PASS", "0|1", 5, 40), ("chr2", 980_001, "A", "G", "PASS", "0|1", 30, 10),
             ("chr2", 990_001, "AT", "A", "PASS", "0|1", 30, 40)]
    v = _vcf(tmp_path, sorted(good + repeat + other, key=lambda r: (r[0], r[1])))
    dps = np.array([r[7] for r in good + repeat])
    dp_max = int(np.quantile(dps, 0.99))
    assert 89 <= dp_max < 900
    out, st = tmp_path / "het.vcf.gz", tmp_path / "stats.tsv"
    res = select_hets(v, str(out), contigs=["chr1", "chr2"], stats=str(st), log=lambda *a: None)
    assert res["dp_max"] == dp_max
    assert res["candidate"] == 61 and res["dp_above_q"] == 1 and res["selected"] == 60 and res["selected_phased"] == 60
    sel = [(r.chrom, r.pos) for r in pysam.VariantFile(str(out))]
    assert ("chr1", 900_001) not in sel and len(sel) == 60
    assert sel == [(r[0], r[1]) for r in sorted(good, key=lambda r: (r[0], r[1]))]
    # the bound is recorded in the output header and the stats file
    hdr = str(pysam.VariantFile(str(out)).header)
    assert f"DP in [20,{dp_max}] (q0.99 of candidates)" in hdr
    rows = [ln.split("\t") for ln in st.read_text().splitlines() if not ln.startswith("#")]
    assert rows[0] == ["contig", "candidate", "dp_above_q", "not_in_loci", "pos_in_loci_allele_mismatch", "selected",
                       "selected_phased"]
    assert rows[1][:3] == ["chr1", "41", "1"] and rows[2][:3] == ["chr2", "20", "0"] and rows[3][:6] == ["total", "61", "1",
                                                                                                         "0", "0", "60"]
    assert f"# dp_max={dp_max} min_gq=10 min_dp=20 n_candidates_pass1=61" in st.read_text()
    # a lower quantile drops more; the command line passes it through
    out2 = tmp_path / "het50.vcf.gz"
    assert main(["select-hets", "--vcf", v, "--out", str(out2), "--contigs", "chr1,chr2", "--dp-quantile", "0.5"]) == 0
    n2 = sum(1 for _ in pysam.VariantFile(str(out2)))
    assert n2 == int((dps <= int(np.quantile(dps, 0.5))).sum())
    assert 25 <= n2 < 60
