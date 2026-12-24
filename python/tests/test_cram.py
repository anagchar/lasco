"""CRAM input: the synthetic BAMs converted to CRAM give the same extraction as the BAMs; the reference FASTA is
looked for only when the input is a CRAM, and a wrong one is a clear error."""
from __future__ import annotations

import json
import random

import anndata as ad
import pandas as pd
import pysam
import pytest

from conftest import CHROMS, rewrite_bam, sample_args
from lasco.cli import main

CHROMS4 = ("chr1", "chr2", "chrM", "chrX")


def to_cram(bam, fasta, dst):
    """`bam` re-encoded as CRAM against `fasta`, with a .crai next to it."""
    pysam.samtools.view("-C", "-T", str(fasta), "-o", str(dst), str(bam), catch_stdout=False)
    pysam.samtools.index(str(dst))
    return dst


@pytest.fixture(scope="module")
def cram(genome, bam, tmp_path_factory):
    return to_cram(bam, genome / "genome.fa", tmp_path_factory.mktemp("cram") / "synthetic.cram")


@pytest.fixture(autouse=True)
def no_ref_path(monkeypatch):
    """htslib must never look a reference up on its own (REF_PATH / REF_CACHE, or the network) in these tests."""
    monkeypatch.delenv("REF_PATH", raising=False)
    monkeypatch.delenv("REF_CACHE", raising=False)


def plain_args(genome, bam, out, *extra):
    return ["--bam", str(bam), "--barcodes", str(genome / "whitelist.tsv"), "--out", str(out),
            "--chrom-sizes", str(genome / "chrom.sizes"), "--no-masks", *extra]


def same_h5ad(pa, pb):
    a, b = ad.read_h5ad(pa), ad.read_h5ad(pb)
    assert list(a.obs_names) == list(b.obs_names) and list(a.var_names) == list(b.var_names)
    assert (a.X != b.X).nnz == 0 and set(a.layers) == set(b.layers)
    for k in a.layers:
        assert (a.layers[k] != b.layers[k]).nnz == 0, k


def test_cram_detection_and_index(bam, cram, tmp_path):
    from lasco.bam import is_cram, index_candidates, check_index
    assert is_cram(str(cram)) and not is_cram(str(bam))
    assert index_candidates(str(cram)) == [str(cram) + ".crai", str(cram)[:-5] + ".crai"]
    info = check_index(str(cram))
    assert info["exists"] and not info["stale"] and info["bai"].endswith(".crai")
    out = tmp_path / "idx" / "synthetic.cram.crai"
    assert main(["index-check", "--bam", str(cram), "--reindex", str(out), "--force", "--threads", "1"]) == 0
    with pysam.AlignmentFile(str(cram), "r", index_filename=str(out)) as f:
        assert len(list(f.fetch("chr2"))) == 5


def test_cram_extraction_matches_bam(genome, cram, vcf, extracted, tmp_path):
    """extract + merge on the CRAM (reference from --fasta) writes the same layers as on the BAM (`extracted`)."""
    common = sample_args(genome, cram, vcf, tmp_path)
    for c in CHROMS4:
        assert main(["extract", "--chrom", c] + common) == 0
    assert main(["merge", "--out", str(tmp_path), "--chroms", ",".join(CHROMS4)]) == 0
    for f in ("bins_100kb.h5ad", "alleles_dna.h5ad"):
        same_h5ad(extracted / f, tmp_path / f)
    pd.testing.assert_frame_equal(pd.read_csv(extracted / "fragments.tsv.gz", sep="\t"),
                                  pd.read_csv(tmp_path / "fragments.tsv.gz", sep="\t"))
    p = json.loads((tmp_path / "partials" / "chr1" / "params.json").read_text())
    assert p["reference"] == str(genome / "genome.fa")


def test_cram_run_with_reference_and_no_gc(genome, cram, vcf, extracted, tmp_path):
    """`run` on the CRAM with --no-gc: the reference comes from --reference; the allele layer is unchanged."""
    args = ["run", *plain_args(genome, cram, tmp_path, "--reference", str(genome / "genome.fa"), "--no-gc",
                               "--snps", str(vcf), "--phased", "--chroms", ",".join(CHROMS4), "--jobs", "2")]
    assert main(args) == 0
    a, b = ad.read_h5ad(extracted / "alleles_dna.h5ad"), ad.read_h5ad(tmp_path / "alleles_dna.h5ad")
    assert (a.X != b.X).nnz == 0 and (a.layers["AD"] != b.layers["AD"]).nnz == 0


def test_cram_without_reference_fails_early(genome, cram, tmp_path):
    with pytest.raises(SystemExit, match="is a CRAM"):
        main(["extract", "--chrom", "chr1", *plain_args(genome, cram, tmp_path, "--no-gc")])
    assert not (tmp_path / "partials").exists()


def test_cram_missing_reference_files(genome, cram, tmp_path):
    """A missing --reference, or a missing --fasta used as the CRAM's reference, is named as such."""
    with pytest.raises(SystemExit, match="--reference not found"):
        main(["extract", "--chrom", "chr1",
              *plain_args(genome, cram, tmp_path, "--reference", str(tmp_path / "nope.fa"), "--no-gc")])
    with pytest.raises(SystemExit, match=r"--fasta \(or reference.fasta of the yaml\) not found.*CRAM"):
        main(["extract", "--chrom", "chr1",
              *plain_args(genome, cram, tmp_path, "--fasta", str(tmp_path / "nope.fa"), "--no-gc")])


def test_bam_no_gc_ignores_missing_fasta(genome, bam, tmp_path):
    """A BAM never needs a reference: with --no-gc, a FASTA that does not exist is not looked at (and is not
    recorded as the reference)."""
    assert main(["extract", "--chrom", "chr2",
                 *plain_args(genome, bam, tmp_path, "--fasta", str(tmp_path / "moved.fa"), "--no-gc")]) == 0
    assert json.loads((tmp_path / "partials" / "chr2" / "params.json").read_text())["reference"] is None


def test_cram_wrong_reference_is_a_clear_error(genome, cram, tmp_path):
    """A FASTA with the same contigs and lengths but other bases: htslib stops on the MD5 mismatch, and the error
    names the reference instead of pysam's `truncated file`."""
    rng = random.Random(99)
    wrong = tmp_path / "wrong.fa"
    with open(wrong, "w") as fh:
        for c, n in CHROMS:
            fh.write(f">{c}\n" + "".join(rng.choice("ACGT") for _ in range(n)) + "\n")
    pysam.faidx(str(wrong))
    with pytest.raises(SystemExit, match="MD5 mismatch") as e:
        main(["extract", "--chrom", "chr1", *plain_args(genome, cram, tmp_path, "--reference", str(wrong), "--no-gc")])
    assert str(wrong) in str(e.value)


def test_cram_without_base_qualities_matches_bam(genome, bam, vcf, tmp_path):
    """Records without base qualities (QUAL `*`, as in a lossy CRAM) give the same allele layer from a CRAM as from a
    BAM: no base-quality filter applies to them in either."""
    def noqual(r):
        r.query_qualities = None
        return r
    nq_bam = rewrite_bam(bam, tmp_path / "noqual.bam", noqual)
    nq_cram = to_cram(nq_bam, genome / "genome.fa", tmp_path / "noqual.cram")
    for name, f in (("bam", nq_bam), ("cram", nq_cram)):
        out = tmp_path / name
        assert main(["extract", "--chrom", "chr1", *plain_args(genome, f, out, "--reference", str(genome / "genome.fa"),
                                                               "--no-gc", "--snps", str(vcf), "--phased")]) == 0
        assert main(["merge", "--out", str(out), "--chroms", "chr1"]) == 0
    same_h5ad(tmp_path / "bam" / "alleles_dna.h5ad", tmp_path / "cram" / "alleles_dna.h5ad")
    s = pd.read_csv(tmp_path / "cram" / "partials" / "chr1" / "snps.tsv", sep="\t")
    assert (s["n_lowbq"] == 0).all()
