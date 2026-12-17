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

This README and the documentation site describe the development version on `main`, which may have options newer than
the latest release (here 0.2.0; see [NEWS](https://github.com/ljwharbers/lasco/blob/main/NEWS.md)).

Conda (from a checkout):

```bash
git clone https://github.com/ljwharbers/lasco && cd lasco
conda env create -f environment.yml && conda activate lasco      # or micromamba
pip install ./python && R CMD INSTALL .
install -m 0755 inst/scripts/call_scn.R inst/scripts/plot_cells.R "$CONDA_PREFIX/bin/"   # call_scn.R, plot_cells.R on the PATH
bash tools/smoke_test.sh                                            # end-to-end check (tiny BAM, simulated data)
```

The `install` line copies the two scripts and does not update itself: repeat it after every new `R CMD INSTALL .`.

Into an existing Python (>= 3.10) and R (>= 4.2): `pip install ./python` and
`install.packages("pak"); pak::pak("ljwharbers/lasco")` (Bioconductor dependencies: rhdf5, Rsamtools; a `tabix` on
the PATH speeds up reading the fragment table). How the scripts are then reached:
[Getting started](https://ljwharbers.github.io/lasco/articles/lasco.html#two-routes-command-line-or-r).

## Quick start

```bash
# 1. phase the heterozygous SNPs of the sample on the pooled BAM (recipe: Preparing inputs), then select them
lasco select-hets --vcf sample.phased.vcf.gz --loci 1kGP_autosomes.sites.vcf.gz --out het.vcf.gz
# 2. extract: every chromosome in parallel, then merge
lasco run --bam sample.bam --barcodes barcodes.tsv.gz --fasta GRCh38.fa \
    --snps het.vcf.gz --phased --out results/sample/extract --jobs 8
# 3. call (tumour: --mode tumour, without --null-cells), then the track plots of every cell
call_scn.R --dir results/sample/extract --out results/sample/caller --sex female --mode normal --null-cells select
plot_cells.R --run results/sample/caller
```

- Step 1 needs Clair3 and longphase (tumour), plus WhatsHap and SHAPEIT4 with a reference panel (normal tissue:
  one phase set per chromosome, with the lowest switch error rate you can get). They are not in the container or
  `environment.yml`; the commands are in
  [Preparing inputs](https://ljwharbers.github.io/lasco/articles/lasco-inputs.html).
- `--null-cells select` lets the caller select the copy-number neutral cells that set the thresholds.
- Results are in the `--out` directory (`events.tsv`, `calls.tsv`, ...; see
  [Output files and columns](https://ljwharbers.github.io/lasco/articles/lasco-outputs.html)), the plots in its
  `cell_plots/`.

Step 3 in R writes the same run (read back with `read_lasco()`), so you can switch between the two at step 3 or later:

```r
library(lasco)
res = call_scn("results/sample/extract", mode = "normal", sex = "female", null_cells = "select")
write_lasco(res, "results/sample/caller")
```

More:

- `lasco combine`: [several libraries of one sample](https://ljwharbers.github.io/lasco/articles/lasco-inputs.html#several-libraries-of-one-sample)
- `lasco hybrid-phase`: [orienting longphase blocks](https://ljwharbers.github.io/lasco/articles/lasco-phasing.html#orienting-longphase-blocks-with-hybrid-phase)

## Documentation

At https://ljwharbers.github.io/lasco/ (in R: `vignette("lasco")`, `vignette("lasco-inputs")`, ...):
[Getting started](https://ljwharbers.github.io/lasco/articles/lasco.html),
[Preparing inputs](https://ljwharbers.github.io/lasco/articles/lasco-inputs.html),
[Output files and columns](https://ljwharbers.github.io/lasco/articles/lasco-outputs.html); background:
[Phasing: routes, measurements and limits](https://ljwharbers.github.io/lasco/articles/lasco-phasing.html),
[Calling details](https://ljwharbers.github.io/lasco/articles/lasco-calling-details.html). Every extractor option:
[python/README.md](https://github.com/ljwharbers/lasco/blob/main/python/README.md).

Scope: GRCh38 / hg38 with `chr` names; Linux and macOS.

Releases up to 0.1.1 were made under the previous package name (e.g. `ghcr.io/ljwharbers/scphasedcn:0.1.1`). Per-cell calls are
identical across installations, but the chromatin-kNN pooled calls depend slightly on the BLAS and `irlba` versions:
to reproduce results exactly, use the container of the release.

## Citation

Please cite the SPLONGGET paper (reference to be added on publication) and the package: `citation("lasco")`.

## Contributing

Development setup, tests, continuous integration and the release checklist:
[CONTRIBUTING.md](https://github.com/ljwharbers/lasco/blob/main/CONTRIBUTING.md).

## License

MIT ([LICENSE.md](https://github.com/ljwharbers/lasco/blob/main/LICENSE.md)). The bundled ENCODE blacklist (Amemiya et
al. 2019) and centromere coordinates (Battenberg) are credited in
[python/src/lasco/resources/README.md](https://github.com/ljwharbers/lasco/blob/main/python/src/lasco/resources/README.md).
