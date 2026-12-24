# lasco: the Python extractor of LASCO

Extraction layer of the [LASCO](https://github.com/ljwharbers/lasco) (Long-read Allele-specific Single-cell Copy number) caller (the R package `lasco`). One pass
per chromosome over a SPLONGGET DNA BAM (10x Multiome barcodes in the `CB` tag, Oxford Nanopore reads) writes the
directory the `lasco` R package reads:

- `bins_<tag>.h5ad` (`bins_100kb.h5ad` at the default 100 kb bins; the name follows `--binsize`): fragment counts
  per cell x bin, with GC, blacklist / tandem-repeat fractions and centromere flags per bin;
- `fragments.tsv.gz` + `.tbi`: one row per fragment (`chrom, start, end, cell, strand, mapq, flags, len, piece,
  npieces, hap, nsnp, ps, read_id`), with its haplotype (from phased heterozygous SNPs) and phase set;
- `cells_qc.tsv`: per-cell QC; `alleles_dna.h5ad`: allele counts per cell x SNP; `summary.json` (written last: a
  directory without it holds an unfinished merge; its `format_version`, also in the `uns` of the h5ad files, is the
  version of this layout, which the R package checks before it reads the directory).

What the R caller reads: of the bins file, `X` (clean fragment counts, cells x bins), `obs` (per-cell QC) and `var`
(per-bin annotation); the fragment table (the haplotype-assigned fragments: the molecule votes of the allele
channel); and `cells_qc.tsv`. The rest is for other uses: the bins file's `layers` (`frag_long`, `frag_short`, `span`, `hapA`,
`hapB`, `hap_ambig`) and `obsm` (fragment-length and MAPQ histograms per cell), `alleles_dna.h5ad` (per-SNP allele
counts, e.g. for SNP-level analyses), `summary.json` (counts and parameters of the run) and `partials/` (the
per-chromosome inputs of `merge`).

Coordinates: bins (`var` `start` / `end` of the bins file) and fragments (`start` / `end` of the fragment table, also
`--region`) are 0-based, half-open, as in BED. SNP positions (`pos` in a partial's `snps.tsv` and in the `var` of
`alleles_dna.h5ad`, and in the SNP names `chrom:posREF>ALT` there) are 1-based, as in the VCF.

Fragment table: `hap` is the fragment's haplotype (0 none, 1 haplotype A, 2 haplotype B, 3 ambiguous) and `ps` its
phase set (-1 none). `--vote-ps first` (default): the majority over all phased SNPs the fragment covers, filed under
the phase set of the first one. Phase sets are not oriented relative to each other, so a fragment across a
phase-block junction mixes unrelated haplotype labels; `--vote-ps majority` lets only the SNPs of the phase set holding
most of the fragment's phased SNP observations vote and files the fragment under that phase set (a tie between phase
sets: ambiguous, hap 3). `flags` is a bit field: 1 supplementary alignment (SA tag), 2 MAPQ 60, 4 piece of a
multi-piece read, 8 start in the blacklist, 16 start in a tandem repeat, 32 overlaps the centromere, 64 overlaps a
peak. Fragments with bit 8 are left out of the depth layers (the others are the "clean" fragments, `n_clean`), but
their SNP observations stay in the allele counts and their `hap` / `ps` in the fragment table; the R caller's
`votes_clean` parameter drops them from the molecule votes.

## Install and run

```bash
pip install ./python            # Python >= 3.10; or the LASCO container / conda environment
lasco run --bam sample.bam --barcodes barcodes.tsv.gz --fasta GRCh38.fa \
    --snps het_phased.vcf.gz --phased --out results/sample/extract --jobs 8
```

The input requirements, the phasing recipe and which phased VCF to use for which mode of the caller are in
[Preparing inputs](https://ljwharbers.github.io/lasco/articles/lasco-inputs.html); the measured phasing routes and
their limits in [Phasing](https://ljwharbers.github.io/lasco/articles/lasco-phasing.html).

Commands:

- `lasco run`: extracts every chromosome in parallel, then merges;
- `lasco extract --chrom <c>` and `lasco merge`: the same steps, for one cluster job per chromosome;
- `lasco select-hets`: selects the heterozygous SNVs of a phased VCF (Clair3 + longphase) for `--snps`;
- `lasco hybrid-phase`: orients read-backed phase blocks with a population-phased VCF of the same sample and writes
  one phase set per chromosome;
- `lasco combine` (and `lasco combine-cdna`): joins the extraction directories (and cDNA layers) of several libraries
  of one sample into one;
- `lasco alleles-cdna` (one chromosome) and `lasco merge-cdna` (optional): the cDNA allele layer of the same nuclei,
  from a SPLONGGET cDNA BAM (genome-aligned, deduplicated, cell barcode in `CB`, UMI in a tag); it restores a channel
  of the pre-release extractor that was removed before 0.1.0, is read only by the R function `cdna_support()` (tumour
  mode) and never changes the DNA outputs of the directory;
- `lasco index-check`: checks the BAM index (exit status 1 when it is missing or older than the BAM) and can write a
  fresh one to a separate path (`--reindex`, then `--index` in `extract` / `run`).

## Options by command

`lasco --version` prints the version; `lasco <command> --help` gives the same list. A dash means no default.

`extract` (one chromosome) and `run` (every chromosome, then `merge`) share these options:

| option | default | meaning |
|---|---|---|
| `--config`, `--sample` | - | sample yaml and its sample key (layout: `inst/extdata/sample_template.yaml` of the R package); options given on the command line win |
| `--bam` | - | DNA BAM or CRAM (coordinate sorted, indexed, cell barcode in `CB`) |
| `--index` | next to the BAM | `.bai` / `.csi` (`.crai` for a CRAM) to use instead (e.g. one written by `index-check --reindex`) |
| `--reference` | `--fasta` | FASTA a CRAM was written against (needed to decode it, also with `--no-gc`; unless htslib finds it via `REF_PATH` / `REF_CACHE`); ignored for a BAM |
| `--allow-stale-index` | off | use an index that is older than the BAM (by modification time) with a warning instead of stopping: for an index known to match its BAM, e.g. files copied with new modification times |
| `--barcodes` | - | cell whitelist, one barcode per line (or the first column of a tab-separated table) |
| `--barcode-map` | - | TSV `atac_barcode`, `rna_barcode`: translate a whitelist in RNA-barcode space |
| `--out` | - | sample output directory (`partials/<chrom>/` is created in it) |
| `--binsize` | 100000 | bin size (bp) |
| `--assign` | `start` | fragment position counted in a bin: `start`, `midpoint`, `end5` (5' end) or `overlap` (every bin it overlaps) |
| `--snps` | - | bgzipped, indexed VCF of heterozygous SNPs (allele layer) |
| `--phased` | off | use the phase of `--snps` (phased GT and `PS`; haplotype votes) |
| `--vcf-sample` | the only sample | sample column of `--snps` (required when it has several) |
| `--no-snps` | off | no allele layer: ignore `--snps` and the yaml VCF |
| `--vote-ps` | `first` | phase sets in a fragment's haplotype vote: `first` or `majority` (see above) |
| `--peaks` | - | peak BED (FRiP per cell, `peak_bp` per bin; QC only) |
| `--min-mapq` | 30 | records with a lower MAPQ are skipped |
| `--min-bq` | 10 | SNP bases with a lower base quality are not observed |
| `--layers` | `depth,alleles,fragments` | layers to write |
| `--fasta` | - | reference FASTA; required (GC per bin) unless `--no-gc` |
| `--blacklist` | bundled ENCODE hg38 v2 | blacklist BED (mask BED files may be tab- or space-separated and use `chr1`- or `1`-style contig names) |
| `--trf` | - | tandem-repeat BED; without it `frac_trf` is 0 and the caller's tandem-repeat bin filter removes nothing |
| `--centromeres` | bundled hg38 table | centromere table |
| `--chrom-sizes` | bundled hg38 sizes | chromosome sizes |
| `--no-gc` | off | no FASTA, no GC per bin (the R caller cannot call this output) |
| `--no-trf` | off | no tandem-repeat mask |
| `--no-masks` | off | no blacklist, tandem-repeat or centromere masks |

Notes:

- Before the BAM pass, `extract` and `run` stop on a missing or older BAM index (`.bai` or `.csi`; `.crai` for a
  CRAM) and check that the contig names of `--snps` match the BAM (`chr2`, not `2`).
- `--snps`: phased genotypes without a `PS` field (e.g. population phasing) form one phase set per contig, with a
  warning: population-only phasing has switch errors every few megabases, so read-based phase sets are preferable.
  The yaml key of `--vcf-sample` is `vcf_sample`.
- `--layers`: the per-cell QC tables are written with `depth` and `alleles`; the old name `qc` is accepted and
  ignored. `--layers alleles,fragments` recomputes the allele layer alone, e.g. with a new VCF. With `--snps`, the
  fragment table gets its haplotype votes also when the `alleles` layer is not written.
- `--vote-ps` is recorded in `params.json` and in `DONE` with the inputs of the alleles and fragments layers.
- `--peaks` takes a file, not a directory.
- Cell barcodes: a trailing `-1` is optional on both sides (whitelist and BAM `CB`). A chromosome where no record is
  in a whitelisted cell while many are in other barcodes stops the extraction (wrong whitelist).
- One bins file per extraction directory: the R caller reads `bins_100kb.h5ad` when present, else the single
  `bins_<tag>.h5ad`, so `merge` removes any other `bins_*.h5ad` there (e.g. of an earlier run at another bin size)
  when it writes its own.

`extract` only:

| option | default | meaning |
|---|---|---|
| `--chrom` | - | the chromosome to extract (or `--region`) |
| `--region` | - | `chrom:start-end` (0-based half-open, records by start), written to `partials/region_<chrom>_<start>-<end>`, which `merge` does not merge (testing / inspection) |

`run` only:

| option | default | meaning |
|---|---|---|
| `--chroms` | the yaml sample's `chroms`, else chr1-22, X, Y, M in the BAM | comma list of chromosomes (chrM gives the per-cell `frac_chrM`, which the caller's cell QC uses: at most 20 %) |
| `--jobs` | 4 | chromosomes extracted in parallel (memory: a few GB each) |
| `--tag` | from `--binsize` (`100kb`, `50kb`, `1Mb`, else `<n>bp`) | name of `bins_<tag>.h5ad` |

`merge`:

| option | default | meaning |
|---|---|---|
| `--config`, `--sample` | - | sample yaml and key (output directory, BAM and `chroms` from it) |
| `--out` | - | sample output directory |
| `--chroms` | the yaml sample's `chroms`, else as `run` | comma list of chromosomes to merge |
| `--tag` | from the partials' bin size | name of `bins_<tag>.h5ad` |
| `--allow-missing` | off | merge although some chromosomes have no finished partial (listed as `missing` in `summary.json`) |

A merge writes the outputs of the layers its partials have and removes those of an earlier merge whose layer is gone
(e.g. `alleles_dna.h5ad` after a re-extraction with `--no-snps`).

Without `--chroms`, `merge` merges the main chromosomes (chr1-22, X, Y, M) in the header of the BAM recorded in the
partials (when that BAM cannot be read, the main chromosomes with a partial directory, finished or not). A finished
partial has its `partials/<chrom>/DONE`. `merge` fails when a chromosome to merge has no finished partial (an extract
job that died or never ran), naming it, and when the partials were extracted from different inputs (cells, bin size,
BAM, SNP file, `--vote-ps`, masks: recorded in each partial's `DONE`). A partial directory without `DONE` is always
reported.

`select-hets`:

| option | default | meaning |
|---|---|---|
| `--vcf` | required | phased VCF (bgzip + tabix), e.g. Clair3 + longphase |
| `--out` | required | output `.vcf.gz` (a `.tbi` is written next to it) |
| `--loci` | - | population sites VCF (bgzip + tabix; recommended, e.g. 1000 Genomes SNVs) |
| `--sample` | the only sample | sample column of `--vcf` (required when it has several) |
| `--contigs` | chr1-22, chrX | comma list of contigs |
| `--no-loci-contigs` | `chrX` | contigs kept without the `--loci` intersect (`''` for none) |
| `--min-gq` | 10 | minimum genotype quality |
| `--min-dp` | 20 | minimum depth |
| `--dp-quantile` | 0.99 | maximum depth as a quantile of the candidates' depth (collapsed repeats) |
| `--stats` | - | per-contig counts TSV |


The contig names of the `--loci` file may differ by the `chr` prefix. Selecting no site is an error, selecting no
autosomal site a loud warning.

`hybrid-phase`:

| option | default | meaning |
|---|---|---|
| `--blocks` | required | read-backed phased VCF (phased GT + PS), e.g. longphase or the `select-hets` output |
| `--population` | required | population-phased VCF of the same sample, or a pattern with `{chrom}` |
| `--out` | required | output `.vcf.gz` (a `.tbi` is written next to it) |
| `--contigs` | all | comma list of contigs to orient (the others are written unchanged) |
| `--sample` | the only one | sample of `--blocks` |
| `--population-sample` | the `--blocks` sample, else the only one | sample of `--population` |
| `--imputed-flag` | `IMP` | INFO flag of imputed population markers, which never vote (`''` for none) |
| `--min-votes` | 1 | minimum voting sites to orient a block |
| `--fill-unphased` | off | hets outside the blocks take the population phase |
| `--block-tsv`, `--chrom-tsv` | - | per-block and per-contig report TSVs |


The vote rule is in [Phasing](https://ljwharbers.github.io/lasco/articles/lasco-phasing.html#orienting-longphase-blocks-with-hybrid-phase).

- `--population`: contig names may differ by the `chr` prefix; plain, gzip, bgzip or BCF, with or without an index.
  A SHAPEIT4 output is read as it is.
- A site votes only when it is a heterozygous biallelic SNV with the same REF / ALT in both files. Blocks with a tie
  or fewer than `--min-votes` votes keep their own PS.
- INFO `PHASE_SRC` / `POP_VOTE` record the source and the vote of each site. The TSV reports give per block and per
  chromosome the votes, blocks oriented / flipped, the switch-disagreement rate and the minority fraction; `merged_ps`
  of the per-chromosome report is the phase-set label (a position) given to the oriented blocks, not a count.

`alleles-cdna` (one chromosome) and `merge-cdna`:

| option | default | meaning |
|---|---|---|
| `--bam` | - | cDNA BAM or CRAM (coordinate sorted, indexed; `CB` and a UMI tag) |
| `--index`, `--allow-stale-index` | | as `extract` |
| `--reference` | - | FASTA a CRAM was written against (required for a CRAM unless `REF_PATH` / `REF_CACHE` is set) |
| `--snps`, `--phased`, `--vcf-sample` | - | as `extract`; use the VCF of the DNA extraction |
| `--barcodes`, `--barcode-map` | - | cell whitelist; GEX -> ATAC barcode map (see above) |
| `--umi-tag` | required | UMI tag (`UB`, `UR`, ...) |
| `--cb-tag` | `CB` | cell barcode tag |
| `--chrom` | - | the chromosome |
| `--binsize` | 100000 | bin of the vote unit (phase set x bin) |
| `--min-mapq`, `--min-bq` | 30, 10 | as `extract` |
| `--out` | - | output directory (`partials_cdna/<chrom>/`; `merge-cdna --out` the same directory, `--chroms` a comma list in the order of the DNA layer, default every partial, all finished) |


- The layer must match the DNA layer
  ([Preparing inputs](https://ljwharbers.github.io/lasco/articles/lasco-inputs.html#cdna-alleles-optional-tumour-mode)):
  otherwise its SNP table differs from that of `alleles_dna.h5ad` and `cdna_support()` refuses it. A chromosome
  without SNPs in the VCF adds nothing to the table; chrM holds a large share of a cDNA library's reads.
- Records kept: primary, not duplicate, not QC-fail, MAPQ >= `--min-mapq`; bases at >= `--min-bq`. SNPs inside an
  intron gap (CIGAR `N`) of a spliced read are not observed.
- A chromosome on which no passing read with a cell barcode carries the UMI tag stops with an error naming it. One
  on which at least 1,000 passing reads carry both tags but none has the barcode of a listed cell stops with an error
  (no `DONE`; usually a cell list or barcode map of another space or library); with fewer such reads it is a warning.
- Cell barcodes: the cDNA `CB` is in RNA-barcode space. With `--barcode-map` a read's barcode is translated to its
  ATAC partner when the map lists it, and is looked up as is otherwise; the whitelist may be in either space.
- UMI collapse: per cell x UMI x SNP the majority allele (ties dropped) gives one count to `alleles_cdna.h5ad`
  (the layout of `alleles_dna.h5ad`: `X` = depth, `layers/AD` = alt count, the same `var`).
- Votes: per cell x UMI x unit one haplotype vote (the majority over the UMI's phased SNP calls in the unit, ties
  dropped), unit = phase set and `--binsize` bin of the SNP: `cdna_votes.tsv.gz` (`cell`, `chrom`, `ps`,
  `bin_start`, `nA`, `nB`). The pre-release extractor filed one whole-UMI vote under the phase set of the UMI's first
  SNP and dropped the UMI when that SNP was unphased; the current rule then votes with the UMI's later phased SNPs of
  the unit. Otherwise the two rules agree on UMIs within one unit.
- `partials_cdna/<chrom>/` is marked finished by its `DONE` (removed when a rerun starts, written last).
  `merge-cdna` writes `alleles_cdna.h5ad`, `cdna_votes.tsv.gz` and `summary_cdna.json` and refuses partials of
  different cells or inputs. Without `--chroms` it merges every partial in the order chr1-22, X, Y, M, then the
  others alphabetically (a `chr` prefix optional), and a partial without `DONE` is an error. It reads and checks
  every partial before it changes an output, then writes the vote table, the h5ad and the summary in that order: an
  `alleles_cdna.h5ad` always has the vote table of its own merge next to it, and an interrupted merge leaves no h5ad.

`combine` and `combine-cdna`:

| option | default | meaning |
|---|---|---|
| `DIR ...` | required | `combine`: extraction directories, one per library (two or more); `combine-cdna`: cDNA layer directories (the `--out` of `merge-cdna`), one per library of the combined directory, in its order |
| `--out` | required | `combine`: output directory (new, or without `summary.json` and `partials/`); `combine-cdna`: the directory written by `combine` |
| `--labels` | `L1,L2,...` (`combine-cdna`: those of the combined directory) | comma list, one label per input: cell ids `<barcode>-<label>` |
| `--normal` | - | `combine`: comma list of labels whose cells are `flat` (copy-number normal) in `cell_meta.tsv` |
| `--jobs` | 4 | `combine`: chromosomes of the fragment tables merged in parallel |
| `--no-cdna` | off | `combine`: do not combine the inputs' cDNA layers |


- Inputs: finished extraction directories (with `summary.json`), one per library, extracted with the same options,
  reference files and phased VCF. Refused: different bins, bins file names, layers, `--assign` / `--min-mapq` /
  `--min-bq` / `--phased` / `--vote-ps`, or SNP tables (records, phases, phase sets), an input that is itself
  combined, an `--out` that holds an extraction, or cDNA layers that do not fit (SNP table or cells not those of the
  DNA; different `--binsize` / `--min-mapq` / `--min-bq` / `--phased`).
- The outputs are written to the staging directory `.tmp.combine` inside `--out` and moved into place at the end
  (`summary.json` last), so a refused or failed combine leaves `--out` as it was; a killed one can leave the staging
  directory, which the next combine into `--out` removes. Outputs of an earlier unfinished combine there are
  replaced or removed.
- The bins, `alleles_dna.h5ad` and the per-cell QC are stacked (the bins are those of the inputs, not summed; the
  per-SNP counters `n_other` and `n_lowbq` are summed); the fragment tables are merged by start per chromosome,
  streamed; `cells_qc.tsv` gets a `library` column. `peak_bp` is written as 0 when the inputs' `--peaks` differ.
- cDNA layers are combined when every input holds one. `combine-cdna` assigns the layers to the libraries by their
  order, which it can check only through the cells: a warning when two libraries have the same barcodes.
- `summary.json` lists the inputs, their labels, cell counts and own summaries.

`index-check`:

| option | default | meaning |
|---|---|---|
| `--bam` | required | the BAM or CRAM |
| `--index` | next to the BAM | existing `.bai` / `.csi` (`.crai` for a CRAM) to check |
| `--reindex` | - | write a fresh `.bai` (`.crai` for a CRAM) to this path when the index is missing or stale |
| `--force` | off | with `--reindex`: rebuild even when the index is fresh |
| `--threads` | 8 | threads of the index build |

Genome: GRCh38 / hg38 with `chr` names (bundled chromosome sizes, ENCODE blacklist v2 and centromeres; see
`src/lasco/resources/README.md`). Before the BAM pass, each chromosome must be a reference of the BAM and, when a
FASTA is given, of the FASTA, with the same length in the chromosome sizes, the BAM header and the FASTA; otherwise the
extraction stops and names the file that disagrees (for another assembly give its `--chrom-sizes`). Exception: a
FASTA without chrM, or with another chrM length, is a warning, and chrM's bins have no GC content (the caller uses
chrM only as a per-cell read count).
