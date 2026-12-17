# LASCO

**L**ong-read **A**llele-specific **S**ingle-cell **CO**py number.

Single-cell copy-number calling for **SPLONGGET**: single-cell long-read DNA sequencing in which every read carries a
10x Multiome cell barcode and is sequenced on Oxford Nanopore. LASCO combines read depth with read-phased alleles
(each molecule covering a phased heterozygous SNP votes for a haplotype), per cell and region:

- **normal tissue**: rare, cell-private gains, losses and copy-neutral LOH, with thresholds calibrated on null cells
  (1 false call per 1,000 null cell-regions), per cell and in cell pools;
- **tumours**: clone discovery, allele-specific clone copy-number profiles, likelihood assignment of every cell,
  per-cell inherited / confirmed calls, and input for MEDICC2 trees.

The repository holds two packages, both named `lasco`, that are used together:

| package | language | does |
|---|---|---|
| `lasco` (Python, `python/`) | Python (pysam) | BAM -> extraction directory: per-cell 100 kb bin counts, a fragment table with haplotypes, cell QC |
| `lasco` (R, root) | R | extraction directory -> calls, clones, tables |

## Install

Container (Docker / Apptainer / Singularity; R, Python, both packages and htslib):

```bash
apptainer pull docker://ghcr.io/ljwharbers/lasco:0.2.0
apptainer exec lasco_0.2.0.sif lasco --help
```

Releases up to 0.1.1 were made under the previous package name (e.g. `ghcr.io/ljwharbers/scphasedcn:0.1.1`; see
NEWS). This README and the documentation site describe the development
version on `main`, which may have options that are newer than the latest release (here 0.2.0); the
[NEWS](https://github.com/ljwharbers/lasco/blob/main/NEWS.md) file lists what changed since each release.

Conda (from a checkout):

```bash
git clone https://github.com/ljwharbers/lasco && cd lasco
conda env create -f environment.yml && conda activate lasco      # or micromamba
pip install ./python && R CMD INSTALL .
install -m 0755 inst/scripts/call_scn.R inst/scripts/plot_cells.R "$CONDA_PREFIX/bin/"   # call_scn.R, plot_cells.R on the PATH
bash tools/smoke_test.sh                                            # end-to-end check (tiny BAM, simulated data)
```

The `install` line copies the two command-line scripts into the environment; repeat it after every new
`R CMD INSTALL .` (the copy does not update itself). The container has them on the PATH already.

To reproduce results exactly, use the container of the release: per-cell calls are identical across
installations, but the chromatin-kNN pooled calls depend slightly on the BLAS and `irlba` versions.

From source into existing installations: `pip install ./python` (Python >= 3.10) and, in R (>= 4.2),
`install.packages("pak"); pak::pak("ljwharbers/lasco")` (Bioconductor dependencies: rhdf5, Rsamtools). A `tabix` on
the PATH speeds up reading the fragment table. There the scripts are not on the PATH: their path is
`system.file("scripts", "call_scn.R", package = "lasco")` (and `"plot_cells.R"`); run them with `Rscript <path>`.

## Quick start

```bash
# 1. phased heterozygous SNPs (Clair3 + longphase on the pooled BAM; see vignette("lasco-inputs"))
lasco select-hets --vcf sample.longphase.vcf.gz --loci 1kGP_autosomes.sites.vcf.gz --out het_phased.vcf.gz
#    normal tissue: one phase set per chromosome with the lowest switch error rate you can get; the vignette's
#    recommended route (WhatsHap, SHAPEIT4 with the read phase sets, WhatsHap) gives het_chromscale.vcf.gz.
#    Alternatively orient the blocks against a population phase of the sample (one file per chromosome):
lasco hybrid-phase --blocks het_phased.vcf.gz --population 'shapeit4_{chrom}.phased.vcf.gz' --out het_hybrid.vcf.gz
#    No route is correct along a whole chromosome (see the vignette for the measured switch error rates).

# 2. extraction (all chromosomes in parallel, then merge; tumour mode: --snps het_phased.vcf.gz)
lasco run --bam sample.bam --barcodes barcodes.tsv.gz --fasta GRCh38.fa \
    --snps het_chromscale.vcf.gz --phased --out results/sample/extract --jobs 8

#    a sample of several libraries: extract each, then join them (cells <barcode>-<label>; cell_meta.tsv with the
#    normal library's cells flat, for --cell-meta)
#    lasco combine extract/rep1 extract/rep2 extract/normal --labels R1,R2,N --normal N --out extract/joint
```

3a. calling on the command line (then the track plots of every cell):

```bash
call_scn.R --dir results/sample/extract --out results/sample/caller --sex female --mode normal --null-cells select
plot_cells.R --run results/sample/caller
```

3b. or in R:

```r
library(lasco)
res = call_scn("results/sample/extract", mode = "normal", sex = "female", null_cells = "select")
write_lasco(res, "results/sample/caller")
# track plots: cell_features() + cell_tracks() + plot_cells_pdf(), see vignette("lasco")
```

Both write the same run (read back with `read_lasco()`), so you can switch between them at any step; the section
"Two routes: command line or R" of `vignette("lasco")` lists every step with its command and its R function.

Documentation: https://ljwharbers.github.io/lasco/, or in R `vignette("lasco")` (overview and a run on simulated data), `vignette("lasco-inputs")` (input
requirements, phasing recipe, extraction, cell metadata), `vignette("lasco-outputs")` (result tables).

Scope: GRCh38 / hg38 with `chr` names; Linux and macOS.

## Citation

Please cite the SPLONGGET paper (reference to be added on publication) and the package: `citation("lasco")`.

## Contributing

Development setup, tests, continuous integration and the release checklist: `CONTRIBUTING.md`.

## License

MIT (`LICENSE.md`). The bundled ENCODE blacklist (Amemiya et al. 2019) and centromere coordinates (Battenberg) are
credited in `python/src/lasco/resources/README.md`.
