# lasco (development version)

* **Track plots: depth on the copy-number scale by default (new arguments `style`, `bin` and `cn_max` of
  `plot_cell_tracks()`; new `clone_tracks()`, `plot_clone_tracks()` and `plot_clones_pdf()`).** This changes the
  default figure of `plot_cell_tracks()`, `plot_cells_pdf()` and `plot_cells.R`. The new figure (`style = "cn"`) has
  three panels: the depth of each window converted to copies (`base * 2^(log2 / c)`, with the baseline of the fitted
  segment under the window and the clone's depth contrast) with light lines at every whole copy number and the fitted
  copy number as a thin dark line, labelled with its nA:nB state off the baseline; the B-allele fraction with the
  expected major and minor fractions; and a strip of the copies of the minor allele in the heatmap's colours (black
  LOH, grey one copy, green two or more). One window size per figure instead of 1 Mb and 5 Mb points on top of each
  other: by default 1 Mb for a cell with at least 100,000 fragments, 5 Mb from 20,000, else 10 Mb, among the window
  sizes the tracks have (`bin` sets one; the BAF never goes below the `agg` windows). Points are coloured by the call's total copy number relative to the
  chromosome's baseline with the colours of `plot_cn_heatmap()` (a mid grey at the baseline), lighter where the call
  is not confirmed in the cell. The copy-number axis ends at the highest total copy number called in the run (at least
  4, at most 8), so a sample that reaches 4 copies does not get an axis to 8; points above it sit on its top edge.
  The panels have no legend; `plot_cells_pdf()` puts one under each page. `style = "classic"` draws the figure of
  0.2.2 exactly, also from tracks saved by earlier versions, which plot in the new style too (each clone's contrast
  recovered from the expected log2 of its segments).
  `cell_tracks()` has a new argument `bins` (default none, so its tables have the rows of 0.2.2: depth at 1 Mb and
  `agg`, BAF at `agg`): further window sizes of the depth, and of the BAF above `agg`; `bins = c(1e6, 5e6, 1e7)`
  adds the 10 Mb windows that the figure draws for shallow cells. `baf` has a new column `size`, `fit` new columns
  `contrast` and `baseline` (the clone's depth contrast and ploidy baseline); new attributes `agg`, `bins` and
  `cn_max`. The rows and columns it returned before are unchanged. `plot_cells.R` asks for 1, 5 and 10 Mb. `clone_tracks()` draws the same figure for each clone
  pseudobulk of a tumour-mode run from the result alone (its clone profiles and segments; BAF points with at least 50
  molecule votes, the expected major fraction of each segment as a single line). `plot_cells.R` has new options
  `--style cn|classic` and `--bin auto|<bp>`, and in tumour mode also writes `clone_profiles.pdf`, the tracks of every
  clone (`--clone-profiles off` leaves it out).

* **Copy-number heatmap: optional white space between rows and a full minor-allele strip under a line (new
  arguments `row_gap` and `strip_line` of `plot_cn_heatmap()`).** Nothing changes by default (`row_gap = 0`,
  `strip_line = NA`). `row_gap` separates the rows by white space, as a fraction of the row height; the rows stay
  centred on the same y positions, so a tree put beside the heatmap still lines up, and the minor-allele panel
  (`loh = "panel"`) and the annotation bars shrink with them. With a colour for `strip_line` and the strip
  (`loh = "strip"`), a thin line of that colour separates each row's total copy number from its strip, and the strip
  becomes a band across all diploid chromosomes of every row, whether a segment covers them or not (at cell level only
  the calls have segments): neutral grey where the minor allele has one copy or there is no segment, with the total
  above it. On haploid chromosomes (new element `haploid` of `cn_heatmap_data()`: those on which all segments have
  ploidy 1) and under segments with ploidy 1 there is no band and no line, and the total fills the row. For the
  spaced look pass `row_gap = 0.15, strip_line = "white"`.

# lasco 0.2.2

* **Copy-number heatmap of a tumour-mode run (new `cn_heatmap_data()` and `plot_cn_heatmap()`).** One row per clone
  or per cell on a concatenated genome axis. The fill is the total copy number relative to the chromosome's baseline
  (2 copies, 1 on haploid chromosomes): grey at the baseline, blue below, a red ramp above with one step per copy up to
  `max_cn` (default 8). Loss of heterozygosity shows in a second layer, the copies of the minor allele (black for none,
  green for two or more), chosen with `loh`: a strip in the lower part of each row (`"strip"`), a second heatmap with
  the same rows (`"panel"`), or none (`"none"`); `"auto"` draws the strip up to 60 rows and the panel above. At cell
  level the rows are the reportable per-cell calls with the state of their clone segment, grouped by clone (then
  unassigned and doublet-like cells) and ordered within a clone by Ward.D2 clustering of their distinct call profiles; inherited calls are drawn
  lighter (`inherited`). A plain table of segments works too, with its row order taken from the factor levels of
  `row`, so that a tree can be put to its left with patchwork. `plot_cells.R` writes `cn_heatmap_clones.pdf` and
  `cn_heatmap_cells.pdf` for a tumour-mode run (new option `--heatmap`, default `auto`; `off` leaves them out). Nothing
  else changes.

* **Tumour mode: clone states up to 8 copies (new option `max_cn`, default 8).** The clone state grids stopped at 5
  copies in total at baseline 2 (the diploid grid's 4:1 / 4:0) and at max(5, 2 B + 1) copies at other baselines, so a
  high-level amplification of a near-diploid clone (e.g. an 8q amplicon at about 7 copies, log2 1.7 at a major
  fraction of 0.85) was fitted as 4:0 and drawn below its depth. The tumour caller and the clone split pass now use
  `cn_grid(max_cn)` at baseline 2 and grids up to max(`max_cn`, 2 B + 1) copies at other baselines; `max_cn: 5` in the
  `tumour:` section of the config (or `clone_defaults()`) gives the grids of 0.2.1. The exported `fit_clone_states()`
  and `segment_clone()` keep `cn_grid()` as their default grid. `cn_grid(max_cn)` with `max_cn` above 5 appends the
  states of 5 to `max_cn` copies that the diploid grid lacks (5:0, 3:2 and every nA >= nB from 6 copies except the
  near-balanced imbalanced ones, |f - 0.5| < 0.1; label amp; prior weight 0.02 for 5:0 and 3:2, 0.015 at 6 copies,
  halved per further copy) to the diploid grid, whose ten states and priors are unchanged; `cn_grid()` (`max_cn = 5`)
  is the grid of earlier versions. The clone parameters (contrast, attenuation, overdispersion) and the baseline scan
  are still fitted on the grids of 0.2.1 (the ten diploid states at baseline 2, the baseline grids up to max(5, 2 B +
  1) copies with their prior at other baselines), so the fitted baselines and parameters do not change; only the state
  emissions use the larger grid (fitted on the 8-copy grid directly, the contrast of some clones of a real tumour
  dropped to the floor of its range with inflated states, 6:2 for 3:1; with 5:0 and 3:2 in the parameter fit its clone
  discovery changed). What does change: states, segments and the per-cell inherited and confirmed calls where a clone
  has 5 or more copies (5:0 and 3:2 are new as well; and the MEDICC2 input, whose default `cap` is already 8); and,
  through the Viterbi switch weights (normalised over 24 states at baseline 2 instead of 10) and the clone memberships
  of the EM rounds, which follow the states, segment breakpoints and clone memberships can move elsewhere too (by a
  few hundred cells per clone in a test tumour). The parameter fit holds while few of a clone's windows are in states
  outside the ten diploid ones (15 of 160 in a simulation); a clone with much of its genome in such states can be
  fitted on a compressed scale, as in 0.2.1. The state emissions and the segmentation take about twice as long at
  baseline 2. Normal mode is unchanged.

# lasco 0.2.1

* Documentation: `vignette("lasco-outputs")` explains the output columns that were only listed or not named: a
  per-cell table for `cells.tsv`, the pool-row columns (`n`, `s_comb`, `s_loo`, `s_comb_llr`) and `fold` / `f_state`
  of the calls, the feature and score columns of `features.tsv.gz` / `scores.tsv.gz`, `hstratum`, the depth null
  columns of `null_fit.tsv`, `clone_profiles.tsv.gz`, an `assignments.tsv` table, every column of
  `cdna_support.tsv`, and `summary.tsv`. `events.tsv` merges nested, not overlapping, regions (the text said
  overlapping). `?write_lasco` names every row kind of `null_fit.tsv`. No change to the results.
* `parse_region()` reads each coordinate as a whole non-negative number: plain digits, digits with thousands commas
  or scientific notation (`chr20:28e6-` is 28,000,000, `chr1:0-1.22e+08` ends at 122,000,000). Before, it dropped
  every character but the digits, so these read as 286 and 12208, and `chr1:5Mb-` as 5, without a word. A string that
  is not `chrom`, `chrom:start-end` or `chrom:start-` (an empty chromosome or start, a negative, fractional or
  unreadable coordinate, an `NA` or empty string, a start not below the end) now stops with an error naming it. The
  result of every string that was read correctly is unchanged. `call_scn()` (events given as region strings) and
  `call_scn.R` (`--events` or the sample yaml's `events`) check the event strings before the feature step, so a
  malformed one stops at once instead of after the depth is read.
* `plot_cells.R` on a run made on a features .rds (`call_scn.R --features`) reads that file again (the `features:`
  line of the run's `NOTES.md`; the log names the file) instead of recomputing the feature step with the hg38 arms,
  when the file is unchanged since the run: `call_scn()` now records its size and modification time in a
  `features_file:` run note, and the `features:` path as an absolute path. A file that changed, is gone or is not
  usable, a run without the `features_file:` line (every run written before this change), and `--dir`, `--sex` or
  `--centromeres` give the recompute as before. `cell_features()` records its centromere table in the features
  (element `centromeres`: the absolute path, or `"table"`; absent for the hg38 default) and `call_scn()` writes its
  `centromeres:` note from it, for precomputed features too. A recompute for a run on features that record no table
  uses hg38 and says so. Calls are unchanged.
* Documentation: the name is spelled out as LASCO, **L**ong-read **A**llele-specific **S**ingle-cell **CO**py
  number, in the README, the package help page, `DESCRIPTION`, the getting-started vignette and the extractor README.
* `plot_cells.R --centromeres <tsv>`: the centromere table of the recomputed feature step. Without it the script
  recomputed the features with the hg38 arms whatever table the run used. `call_scn()` now records a
  `centromeres: <path>` run note (the absolute path; `centromeres: table` for a table given in R) when its feature
  step is given a table, and `plot_cells.R` uses that line by default, as it does for `dir:` and `sex:`; a recorded
  path that is gone, or a table given in R, stops with a request for `--centromeres`. Runs without the line (the hg38
  default, and runs written before this change) use hg38 as before. Calls are unchanged.
* `caller_params(file)` and `call_scn.R --caller-config` stop when the given caller config does not exist; before,
  a mistyped path ran with the package defaults without a word. `file = NULL` still means the package's `caller.yaml`;
  anything else must be one existing file, so `file = ""` now stops too (it used to return `caller_defaults()`,
  without the `normal:` / `tumour:` blocks of `caller.yaml`).
* `arm_regions()` writes the coordinates of its `region` strings without scientific notation (`chr1:0-122000000`, not
  `chr1:0-1.22e+08`), so they parse back with the region parser.
* `plot_cells.R`: a `--tracks` or `--features` file that is not an `.rds` (or a `--features` object that is not an
  `scn_features`) stops with the reason and the usage line instead of a raw R error.
* `call_scn.R` no longer prints a stray `[1] ".../bins_100kb.h5ad"` line at the start of a run.
* **Several libraries of one sample: `lasco combine`** (new extractor command; the caller is unchanged). A sample
  sequenced as several libraries (replicates, or a tumour and its matched normal called together in tumour mode) is
  extracted one library at a time; `lasco combine <dir> <dir> ... --labels R1,R2,N --out <dir>` joins the extraction
  directories into one that `call_scn()` reads like any other. Cells are renamed `<barcode>-<label>` (default labels
  `L1`, `L2`, ...; `1` is refused because the caller drops a trailing `-1`, and `NA`); the bins, `alleles_dna.h5ad` and the
  per-cell QC are stacked and the fragment tables merged by position (streamed, `--jobs` chromosomes in parallel);
  `cells_qc.tsv` gets a `library` column; `cell_meta.tsv` holds `cell`, `library` and, with `--normal <label>`, a
  `flat` column for `--cell-meta` (tumour mode fits its input null on those cells). Inputs that differ in their bins,
  the options that change counts or votes, their layers or their SNP tables are refused, and so are cDNA layers that
  do not fit the DNA; different VCFs are not reconciled. The outputs are staged inside `--out` and moved into place
  at the end, so a refused or failed combine leaves `--out` as it was. The cDNA layers are combined too when every input holds one; `lasco
  combine-cdna` combines layers kept in other directories. The extraction format version is unchanged.
* **Documentation: command line or R.** `vignette("lasco")` has a section "Two routes: command line or R" with every
  step and its command and R function: the whole workflow runs on the command line (`lasco`, then `call_scn.R` and
  `plot_cells.R`), or the extraction on the command line and the rest in R, and a run written by either route reads
  back with `read_lasco()` (`plot_cells.R` works on a run written from R). The README's quick start shows both, and
  its conda install puts `call_scn.R` and `plot_cells.R` on the PATH (`install -m 0755 inst/scripts/call_scn.R
  inst/scripts/plot_cells.R "$CONDA_PREFIX/bin/"`, after every `R CMD INSTALL .`), as the container does.
* **Documentation: phasing.** The phasing section of `vignette("lasco-inputs")` now states what matters for a
  chromosome-scale phase, its switch error rate, with the routes measured on the COLO829BL cell line against a phased
  assembly: WhatsHap, SHAPEIT4 with the read phase sets and WhatsHap again 0.121 %; an earlier longphase + SHAPEIT4
  phasing compared as it was (how its blocks were joined is not recorded) 0.130 %; longphase blocks oriented with `hybrid-phase` against the
  SHAPEIT4 output of the first route 0.241 %, against Beagle 5 (the route documented so far) 0.399 %. In normal mode on the same cells the 0.121 % input recovered 205 of 210 one-homolog cell
  regions and the 0.399 % input 28; in tumour mode, with the `phase_span` cap, the two inputs assigned similar numbers of tumour cells (4,647 and 4,580
  of 5,004). For normal-mode work the
  documentation now recommends the WhatsHap / SHAPEIT4 / WhatsHap sequence, documents `hybrid-phase` against its
  SHAPEIT4 output as the way to keep longphase blocks, and keeps the Beagle route as the simplest. Every route that joins the blocks
  has a block-wise Hamming distance above 40 %: "chromosome-scale" names the regime (one phase set per chromosome), not accuracy along
  the chromosome, and the documentation no longer implies otherwise.
* Documentation of inputs a first-time user could not find: the reference panel, genetic maps and a recipe for the
  `select-hets --loci` file; the contig names of the PLINK maps (`1`) against the VCF (`chr1`); chrX in male samples
  (a VCF without chrX records leaves chrX depth-only); that `run` counts chrM, which activates the caller's
  `frac_chrM` cell filter; that the tandem-repeat bin filter is inactive without `--trf`; the whitelist format; and a
  recipe for the 10x Multiome GEX / ATAC barcode map.
* **Normal mode: pooled loss and CN-LOH on chromosome-scale phase sets.** A pooled score summed the members' depth term
  and their oriented allele term. Switch errors of a chromosome-scale phase flatten the oriented haplotype fraction,
  so the loss and CN-LOH rows (tested at f = 0.98) were penalised hardest on a region where one homolog is lost:
  pooled losses and CN-LOH of 50 Mb came out as "gain", and about half of those of 20 Mb. The allele term of the pooled loss and
  CN-LOH rows (at f = 0.98) is now the sum of the members' windowed, orientation-free LLR (`wal_f980`, the column the
  per-cell scores already use; where it is NA, as on chrX, a member keeps its oriented term), for the test pools, their
  leave-one-out scores and the null pools that set the pooled thresholds alike (`pool_window_rows()`); the gain rows
  keep the oriented term. It applies when the per-cell scores use the windowed term (`win_score` not "none") and the
  phasing orientation is chromosome-scale. A run note says when the rule applies.
  * Pooled gain calls can change too: the region scales and pooled thresholds are fitted on the null pools' best
    state, which can now be a windowed loss or CN-LOH row.
  * The windowed term leaves out subwindows with a shared allelic bias over all cells, so a pooled LOH that more than
    about 20-33 % of the cells carry on one population haplotype has no allele evidence on those subwindows (see the
    outputs vignette).
  * **Not changed:** per-cell scores, thresholds, calls, events, `p` and `q`; tumour mode; block-phased runs (no
    windowed term), whose pooled calls stay as they were.
  * **How it was judged.** Planted pooled events in COLO829BL (20-cell pools, chromosome-scale phase with switch
    errors at the measured positions), on runs kept apart from those used to settle the rule: of the planted pooled
    losses and CN-LOH detected in any state, 20 / 20, 17 / 18 and 16 / 16 now carry a loss or CN-LOH call at 10, 20
    and 50 Mb (before 13 / 15, 7 / 13 and 0 / 16), and any-state detection did not fall at any size; planted 2:1
    gains were detected exactly as before. A further condition (call a pooled row only if its raw LLR beats neutral)
    was tested and not adopted: it removed most pooled 2:1 gains of 50 Mb and more, whose gain rows keep the oriented
    term.
  * The outputs vignette now says what `pooled_calls.tsv` is: at the default threshold up to about 1 pool row in
    1,000 is called under the null, so a sample with about two million pool rows has about two thousand pooled calls
    without any shared event. Pooled rows carry no `p` or `q`.
* **Documentation: shorter and reorganised.** The README, the vignettes and the extractor README were shortened, with
  one home per topic. Two new vignettes hold the measurements and the method detail: `vignette("lasco-phasing")`
  (phasing routes, measured switch error rates, limits) and `vignette("lasco-calling-details")` (the rules and nulls
  of the caller).
* **`read_lasco()` restores the data.tables it reads.** `readRDS()` leaves data.tables without their internal
  self-reference, so the tables of a read result were not `identical()` to the written ones and a `:=` on one inside
  a function added the column to a copy only. `read_lasco()` now restores the self-reference of every data.table in
  the result, nested ones and those kept as attributes included; the files `write_lasco()` writes are unchanged.

# lasco 0.2.0

* **Renamed to LASCO.** The package, formerly scphasedcn, is now `lasco` (R and Python); "LASCO" is its display
  name. This is a hard rename: the old names have no aliases or deprecated wrappers, so scripts need these changes:
  * R package: `library(scphasedcn)` -> `library(lasco)`, `scphasedcn::` -> `lasco::`.
  * R functions: `new_scphasedcn()`, `read_scphasedcn()`, `write_scphasedcn()` -> `new_lasco()`, `read_lasco()`,
    `write_lasco()`; `scphasedcn_summary()` -> `lasco_summary()`. The result's S3 class is `"lasco"`.
  * Extractor: the commands `scphasedcn` / `scphasedcn-extract` -> `lasco` / `lasco-extract`; the Python import
    `scphasedcn` -> `lasco` (e.g. `python -m lasco.cli`).
  * Environment variables: `SCPHASEDCN_SAMPLE_CONFIG` / `SCPHASEDCN_REVISION` -> `LASCO_SAMPLE_CONFIG` /
    `LASCO_REVISION` (development: `LASCO_TEST_CLI`, `LASCO_BIN`, `LASCO_EXTRACT_DIR`).
  * Vignettes: `vignette("lasco")`, `vignette("lasco-inputs")`, `vignette("lasco-outputs")`.
  * Repository and documentation site: https://github.com/ljwharbers/lasco and https://ljwharbers.github.io/lasco/.
  * Conda and container: the conda packages are `lasco` and `r-lasco` and the image is `ghcr.io/ljwharbers/lasco`
    from the next release on; 0.1.x stays installable as `scphasedcn` / `r-scphasedcn`. The conda environment of
    `environment.yml` is named `lasco`.
  * Data: a `result.rds` written by scphasedcn (class `"scphasedcn"`, or `"scncall"` from the builds before 0.1.0)
    reads with `read_lasco()` and is relabelled as a `lasco` object; extraction directories written by scphasedcn
    are read unchanged.
  * The VCF header line that `lasco hybrid-phase` writes is now `##lasco_hybrid_phase=` (was
    `##scphasedcn_hybrid_phase=`); nothing in the package reads it.

* **cDNA allelic support of tumour-mode clone events (opt-in).** New `cdna_support()` and `call_scn.R --cdna`
  (writes `cdna_support.tsv`; without the flag nothing changes) test each allelic clone event (at least 10 Mb) in the
  cDNA alleles of the same nuclei: the carriers' cDNA haplotype fraction on units oriented by their DNA, minus the
  comparison cells' (cells of clones balanced over the event), against fixed-size tiles (5 / 10 / 20 / 50 Mb) of genome
  where the tested cells (carriers and comparison) are allele-balanced, leave-one-chromosome-out, with outcomes
  supported / not supported / no power (the expected shift is the carriers' cross-fitted DNA fraction) and the
  realised false-support rate per tile class. A rewrite of the result into the same directory removes
  `cdna_support.tsv`. The extractor commands `lasco alleles-cdna` and `merge-cdna` restore the cDNA allele layer
  (`alleles_cdna.h5ad`, `cdna_votes.tsv.gz`: one vote per cell x UMI x unit) that was removed before 0.1.0;
  `--umi-tag` is required. DNA outputs are unchanged.

* **Normal mode: depth-based LOH labels and a window gain rule are the new defaults.** Upgrading changes the per-cell
  labels, gains and events; scores, thresholds, null cells and pooled calls are unchanged, and so is tumour mode.
  * **LOH labels** (`caller_normal()` `loh_label = "z"`, `loh_label_q = 0.80`). Loss (1:0) and CN-LOH (2:0) share their
    allelic rows and the normal state set has no allele-specific gain, so complete LOH with raised depth was labelled
    CN-LOH. Each called per-cell loss / CN-LOH row is now relabelled by its depth z against the depth null: gain
    (`config` `3:0`) above the larger of the gain midpoint and the null quantile, loss below the mirrored bound, else
    CN-LOH. No call is added or removed. Rows nested in a larger called LOH row of the cell take its label, unless an
    arm or 50 Mb row's own loss or gain label is decisive (z beyond the 0.99 null quantile).
  * **Window gain rule** (`gain_rule = "auto"`: on chromosome-scale phasing; `win_f_gain`, `gain_window_q`,
    `gain_window_min`, `gain_window_min2`). A per-cell gain row scored the bounded depth LLR plus the oriented allele
    term, which phase switches pull to balance over a large region and which allelic overdispersion of small
    chromosomes inflates. A chromosome, arm, 50 Mb or 20 Mb row is now a reportable gain when its depth z exceeds the
    larger of the gain midpoint and the 0.99 null quantile and its windowed, orientation-free allele LLR at the gain
    fractions 2/3, 3/4, 0.8 exceeds 15; a whole-chromosome gain called by the combined score needs the same depth
    bound and a windowed LLR above 3 (5 is the stricter setting). Arm and sub-arm gains are reportable per cell for the
    first time; score-called gains that the rule does not confirm are no longer reportable (`resolved` =
    `no window gain`). A chromosome gain with one passing arm whose other arm shows no gain is reported at arm level.
    On block phasing, or with features computed by an earlier version, the score rule applies and a run note says so.
  * **How it was judged.** On a COLO829BL (lymphoblastoid) sample with hybrid phasing, against 293 events of an
    independent caller that are supported by raw depth and a phase-switch-tolerant allelic test: 160 are matched (same
    state, at least half of the event covered; 135 before; gains 24 of 61, before 2), and of the reportable autosomal
    cell events 43 of 321 have no raw support (76 of 345 before). On a normal thyroid sample (4,105 cells) the
    reportable cell events fall from 131 to 40 (gains per null cell 0.0158 -> 0.0033) at unchanged loss / CN-LOH
    rates and null false-call rates. Samples without the windowed term keep their gains and change only in labels.
    The thresholds of both rules were chosen on this one sample and this one windowed control, so these numbers are
    in-sample; they have not been confirmed on a second data set.
  * **Limits.** The depth bound uses the per-cell depth noise, so gains in noisy or heavily rearranged cells are
    missed (about half of the supported gains of the benchmark); a 2:1 gain of a small chromosome with few votes can
    miss both tiers; nothing below 20 Mb is reported per cell.
  * New columns: calls `config`, `label_z_dn`, `label_z_up`, and with the window rule `wg`, `wg_f`, `gate_z`,
    `gate_thr`; events `config`; features `wag_f667`, `wag_f750`, `wag_f800`; `false_calls.tsv` `n_window_gain`,
    `n_window_gain2`, `window_gain_per_1000`. The result records the resolved rule (`null_fit$resolved_gain_rule`, a
    comment in `params.yaml`). `event_fdr()` gives window gains a model p-value (second-tier gains keep the p-value of
    their score). `call_policy()` gains a trailing `gain_rule` argument. With the allelic mask the gain window columns
    keep the window overdispersion of the unmasked fit; `update_allelic_features()` keeps the gain columns the
    features already have.
  * To restore the results of the previous version exactly: `win_f_gain: []` and, in the `normal:` block,
    `loh_label: "score"` and `gain_rule: "score"` (in R: `params$win_f_gain = numeric()`,
    `caller_args = list(loh_label = "score", gain_rule = "score")`).

* **Normal mode: opt-in one-copy model of male chrX / chrY** (`caller_defaults()` `haploid_model`, default `FALSE`).
  Loss of Y and male X gains / losses were not callable per cell: chrY bins were never used, the state shifts
  assumed two copies, and under the Student-t null the depth LLR of a complete loss of a one-copy region falls back to
  about 0. With `haploid_model = TRUE` (males; ignored for females, and in tumour mode with a warning):
  * the usable chrY bins are scored: `cell_features()` normalises them after the other bins against the same
    pseudobulk reference with each cell's size factor of the other bins, so the autosomal and chrX features do not
    change. Regions and features get a column `ploidy` (1 on chrX / chrY). chrY gets chromosome and tile regions only
    (the bundled centromere table has no chrY row);
  * the rows with `ploidy` 1 are scored with one-copy shifts (`haploid_shifts`: a complete loss and a 1 -> 2 gain,
    `caller_states(ploidy = 1)`) and a one-sided depth term (`ll_depth_shift(one_sided = TRUE)`), on the autosomal
    null scale (`haploid_scale`, `haploid_z_scale()`), with per-cell thresholds of their own (`haploid_thr`,
    `haploid_thresholds()`: the autosomal null rows scored depth-only as one-copy rows; `thresholds.tsv` columns
    `sexgrp`, `null_source`);
  * they are depth-only: the LOH labels, nested label inheritance and the window gain rule do not relabel or drop
    them (`config` NA), and `event_fdr()` does not test them (`p`, `q` NA). Since `q` is computed over all tested rows,
    the `q` of the autosomal rows differs from a run without the model; every other autosomal result is identical;
  * pools are unchanged: chrY is not pooled, chrX pools keep the two-copy scores.
  On a male simulation with private loss of Y and chrX gains, every singlet carrier is called (6 and 12) and no
  non-carrier gets a chrX / chrY call; the one-copy null false-call rate stays below 2 per 1,000 per class. With the
  default `haploid_model = FALSE` the results do not change. `simulate_scn()` gives males one chrY copy and females
  none (genomes without chrY, as all earlier fixtures, are unchanged).

* **Tumour mode on hybrid-phased input: phase sets of chromosome-scale phasing are capped at 100 kb by default**
  (new caller parameter `phase_span`, `--phase-span` of `call_scn.R`). This changes tumour-mode results on hybrid
  (chromosome-scale) phasing. A hybrid phase (read-backed blocks joined into one phase set per chromosome by a
  population phase) carries the switch errors of the population phase; oriented as one block per chromosome they pull
  clonal allele fractions towards 0.5, and clone discovery collapses. With the default `phase_span = "auto"`,
  `call_scn()` in tumour mode cuts the phase sets of every chromosome whose own phasing regime is chromosome-scale
  (`phasing_by_chrom()`) into 100 kb chunks before the allele features are oriented, re-detects the regime (a hybrid
  phase then counts as block phasing and is oriented per clone) and uses the capped phase sets in every later step.
  On two samples with a hybrid phase, clone discovery failed without the cap and matched the read-backed block
  phasing with it.
  * Block-phased input is unchanged: its chromosomes are not capped, and a run on it is identical to a run without the
    cap. Chromosomes still in blocks within a hybrid phase (e.g. chrX) keep their phase sets.
  * A number caps every chromosome at that span (bp); `"off"` (also `NULL` or `Inf`; `--phase-span off`) restores the
    previous behaviour on hybrid input. Normal mode ignores the parameter.
  * The run notes give the span, the capped chromosomes and the regime before and after the cap; the result records
    the cap in `feature_info$phase_span` and `params.yaml` the value asked for.
  * New exported `cap_phase_span()` (the phase-set cap of a votes table, optionally on some chromosomes only).
    `cell_tracks()` gains a trailing `phase_span` argument; by default it orients the BAF with the cap the run applied.

* **Tumour mode fits the clone baseline (ploidy) by default** (`clone_defaults()` `ploidy = "fit"`). Up to now the
  median depth of every clone was taken to be 2 copies, so a near-triploid or whole-genome-doubled clone got
  states on a compressed scale: 2:2 as 1:1, 2:0 as 1:0, 3:0 as 2:0, and depth-neutral 2:1 often as 1:1.
  `fit_clone_states(baseline = "fit")` now fits per clone the copy number of its median depth (the baseline:
  1.5 to 5) from depth and alleles together, so states are absolute copy numbers.
  * The fit compares baselines on one likelihood scale. Above a baseline of 2 the state grid drops the near-balanced
    states such as 4:3, which would only absorb orientation bias.
  * A clone whose allele attenuation is at the grid floor carries no allelic information on the scale. It takes 2 or
    the sample baseline (the cell-weighted median of the informative clones).
  * Half the best baseline is preferred within `ploidy_tol`, because a whole-genome doubling of the same profile
    fits equally well.
  * Labels stay relative to the diploid normal: 2:1 is a gain at any baseline, 1:1 neutral.
  * `clones` gains `baseline` and `ploidy` (the mean autosomal copy number), and the run notes list the baselines.
  * A clone fitted at baseline 2 has exactly the states of 0.1.x. `ploidy = 2` restores the old behaviour for every
    clone; a number fixes the baseline.
  * On COLO829 (bulk ploidy 3.1) the clones fit baseline 3 (one small clone 2.75 in a joint tumour + normal run).
    A near-diploid tumour stayed at 2 at three seeds, with results identical to those without the fit.

* **Normal mode: windowed, orientation-free allele term** (`window_allelic_features()`, `caller_defaults()` `win_*`).
  With chromosome-scale (hybrid) phasing the per-cell allele term summed oriented votes over the whole region, so an
  LOH carried by one cell only was cancelled at population-phase switches: a cell with several whole-chromosome
  losses and CN-LOH could go uncalled and even become a null cell. `cell_features()` now also sums, per cell and
  region, the mirrored beta-binomial LLR of near-complete LOH (f = 0.98) over 1 Mb windows x phase sets, with the
  phase trusted only inside a window. These are the new feature columns `wal_f980` and `n_win`. Windows with a shared
  allelic bias over all cells are left out, and only autosomes are scored.
  * `caller_normal()` scores the per-cell loss / CN-LOH rows with the better of the oriented and the windowed LLR
    where the windowed LLR is above `win_min` (15) (`win_score = "max"`, under the same cross-validated thresholds).
    Gains and pooled scores are unchanged.
  * `select_null_cells()` never takes a cell whose windowed LLR on a chromosome or arm row exceeds the `exp(-t)` bound
    at the selection quantile (about 9.2; `null_win_guard`).
  * **How the windowed calls are controlled.** The guard bound is below `win_min`. The windowed term therefore never
    raises a chromosome or arm row of a selected null cell, and the null false-call rates per 1,000 are those of the
    oriented scores: they cannot show false calls of the windowed term. Those calls are controlled by `win_min` and the
    model bound `P(W > 15) <= 3e-7` per row. The selection-free null check (`call_scn(null_check = TRUE)`) counts them.
  * On a normal thyroid sample (4,105 cells), 2 of 4.0 million cell-region rows have W > 15 (two 5-10 Mb tiles, none
    on a chromosome or arm; 5 and 10 Mb tiles are not called per cell). The cell calls number 132 rows, as without the
    term, and the null rates and the null check stay where they were (1.62 / 1.78 per 1,000, chromosome / arm rows).
  * On a COLO829BL (lymphoblastoid) sample with hybrid phasing, a cell with monosomies 1/3/9/12/21 and CN-LOH 8/18
    now gets exactly those calls. Of 484 LOH calls, 429 (89 %) lie on ASCAT.sc-HP LOH segments.
    * The null false-call rates stay at about 1 per 1,000.
    * The selection-free null check rises from 2.16 to 2.77 (chromosome rows) and from 2.88 to 3.30 (arm rows). This
      comes from window-supported LOH rows of cells selected on the other half of the autosomes (85 of 112 on
      ASCAT.sc-HP LOH segments). Exceedances without window support do not rise (230 -> 221).
    * The guard takes 111 cells out of the null set, which also makes the depth null tighter: +39 depth-only rows,
      mostly male chrX (69 -> 105 chrX rows).
  * Under block-only phasing the term is not computed (noted), and features computed before this version run as
    before.
  * New simulator event type `"nucleus:<i>"`, which puts several events in one nucleus.
* Tumour mode, `gain_support` (`segment_clone()`, `clone_defaults()`): an imbalanced gain state needs depth
  support against the region's offset in the other clones. A run without it becomes CN-LOH when its allelic excess
  supports that, otherwise it keeps its state with `label` `imbalance` and a new `depth_ok` column FALSE. MEDICC2
  input treats such runs as 1:1. It addresses clones that mix LOH and heterozygous cells being fitted with false
  gain states (issue #4).
* **Tumour-mode defaults changed to coarse, reproducible clones.** `disc_allele = "fraction"`, `test_allele = "centred"`,
  `drift_test = "modes_event"`, `same_post = "group"` and `gain_support = 0.3` are now the defaults of
  `clone_defaults()` and `caller.yaml`. On the lab's tumour benchmarks this gives fewer clones and doublet clones and
  much better seed agreement. Allele-only subclones smaller than the cell-level haplotype drift are merged.
  Set the five options back to `"z"`, `"z"`, `"none"`, `"clone"` and 0 for the behaviour of 0.1.1. Normal mode is
  unchanged.
* New single-cell track plots. `cell_tracks()` builds, for each cell, the depth log2 ratio (1 Mb and aggregated
  windows, on the scale of the clone segments) and the phased B-allele fraction (phase blocks oriented leave-one-out
  by the cell's clone pseudobulk in tumour mode), together with the fitted segments: the clone's segments, inherited
  or confirmed in the cell, or the cell's own events in normal mode. `plot_cell_tracks()` plots one cell and
  `plot_cells_pdf()` writes many cells to a multi-page PDF. ggplot2 and patchwork are suggested packages, and ggrastr
  is used when installed.
* `inst/scripts/plot_cells.R`: command-line front end that plots every cell of a caller run, one PDF per clone (or per
  stratum in normal mode). It recomputes the feature step when no features .rds is given.

* Tumour mode with a fitted baseline, details and known limits:
  * Per-cell confirmation scores every null row relative to the neutral state of its own cell's clone (its baseline
    and its depth contrast `c`), so a diploid reference cell is not scored as a one-copy gain of a near-triploid
    clone. A piece without a state of a clone is taken at that clone's baseline.
  * Without a reference pool, the neutral of a haploid row (male chrX / chrY) is one copy. A haploid gain could not
    be confirmed by depth before. This changes calls on those rows in tumour runs without a reference pool, also at
    the diploid baseline.
  * Baseline candidates are narrowed only after a fit in which at least one clone carried allelic information.
  * `ploidy` is "fit" or a number in [1, 8], also from a config file.
  * A clone whose depth contrast `c` is at the lower bound of its grid (0.6) has a poorly determined scale and can
    be off by one copy; the run notes name such clones. Baselines 0.25 apart are near-ties when `c` is free.
  * Labels stay relative to the diploid normal, so per-cell call counts rise for clones with a baseline above 2. On
    a whole-genome-doubled tumour the false confirmations on control pieces stayed below 1 per 1,000 on average,
    with one small clone at 3 per 1,000.
  * With an odd baseline, a region without allele votes (a female chrX is excluded from the allele channel by
    default) can only take a balanced state, one copy off the baseline.
  * In simulations at four seeds the fit put a clone at a quarter-step baseline next to the true one (2.25 for 2,
    2.75 for 3) in 3 of 12 tumour runs; in one of them a 2:1 chromosome of a diploid clone came out as 3:1.
    `ploidy = 2` avoids this for tumours known to be near-diploid.
* Tumour mode memory and run time: the per-cell confirmation and the reference cleaning build their vote tables per
  clone, the matched null is scored one hypothesis at a time, and the baseline fit's segment refinement no longer
  recomputes the allele terms per depth contrast. Results are unchanged. On a whole-genome-doubled tumour of about
  10,000 cells the fitted baseline needs less memory than the same run needed before the baseline fit (34 GiB
  against 42 GiB).
* Tumour mode without flagged null cells no longer fits its input depth t null and allelic rho on all cells. It fits
  them on the cells without a call on the null rows (new `tumour_null_fit()`) when that selection is stable, and
  falls back to all cells otherwise. The run warns, the run notes record which null was used, and the warning also
  says when the selection keeps more than two thirds of the cells: a stable selection does not show that the cells
  are copy-number neutral. Results change for such runs; runs with flagged null cells give the same calls.
  * `call_scn(mode = "tumour", null_cells = "select")` selects the cells for the input null instead of being
    ignored, and no longer warns that "the features carry their own null fit" when it has just fitted that null.
  * Without an input rho, `caller_tumour()` and the MEDICC2 helpers use `tumour_null_fit()` with the caller's
    parameters and without multiplets, instead of a rho on all null rows of the flagged cells.
* Calls require a positive score, `score > max(thr, 0)`, in every comparison of a score with its null threshold:
  per-cell calls, pooled calls, tumour confirmation, null-cell selection, the null check, `event_fdr()` and the
  reference-pool cleaning. Results change only where a null threshold is negative (vote-rich classes, the opt-in
  `confirm_sided = "one"`). The thresholds tables still report the null quantile itself.
* Pooled thresholds are computed for fold 0 only: `thresholds.tsv` no longer has pooled fold 1-4 rows, and the
  pooled step is several times faster. Calls are unchanged.
* Normal mode, opt-in attenuation-aware state set for chromosome-scale phase sets: `states_normal` is `"normal"`
  (default, unchanged), `"normal_att"` (loss and CN-LOH also scored over `f_att_normal`, default 0.70-0.98;
  `1 - eps` is always included) or `"auto"` (`normal_att` when the phasing regime is chromosome). Calls carry
  `f_state`, the best-fitting fraction of the called state. With the windowed allele term only the rows at `1 - eps`
  take the windowed LLR. It trades recall of attenuated losses and CN-LOH against more false loss / CN-LOH labels
  and some gain recall; in the author's benchmarks no attenuated grid kept false arm losses within the target, so it
  is not the default.
* `model` depth normalisation, opt-in `gc_method = "ratio"`: the per-cell GC trend from summed counts over GC
  quantile groups instead of a lowess of per-bin log ratios, which adds a depth-dependent GC bias at low depth. It is
  applied when features are built, so existing feature files must be recomputed. The default `"lowess"` is unchanged.
* Normal mode fixes:
  * A named event in a depth stratum without a depth-null fit of its `sd_class` takes that `sd_class`'s fit over
    strata; before, it got no depth null and was never called. Events of different sizes in one stratum each use
    their own `sd_class` fit.
  * `select_null_cells()`: a class x stratum whose cells were all dropped is thresholded at class level, and a cell
    with a row that cannot be thresholded is not selected; before, such cells could re-enter the null set. It returns
    an empty set instead of an error when every candidate is guarded or called.
  * A cross-validation fold whose threshold is NA (empty training set) uses the fold-0 threshold.
  * `caller_normal()`: cells without a cell type in `cell_meta` keep the features' cell type.
  * `make_pools()` and `chrom_rank()` order names in C order, so a seed gives the same pools under any collation,
    also for non-ASCII names.
  * `caller_normal()`, `select_null_cells()`, `pooled_thresholds()` and `null_selection_check()` complete a partial
    `params` list with `caller_defaults()`.
  * `win_allelic` values other than TRUE / FALSE / "auto" stop with an error; `pool_scale()` default `tail_k` is 30,
    as `caller_defaults()`; `subset_scn()` keeps the requested order for integer selectors and stops on duplicate or
    unknown cells; `make_cell_meta()` warns when `qc_args` are not applied.
  * Missing categorical values in h5ad `obs` / `var` tables are read as `NA` in place, no longer shifting later
    values.
* Tumour mode fixes:
  * Each EM round removes only its own doublet clones (ids were kept across the renumbering of the split pass), so
    `clones` has unique ids and every doublet flag is in `null_fit$clones$doublet_log`. Doublet clones flagged in the
    global round no longer appear as `clones` rows.
  * `caller_tumour()` accepts every multiplet form of `multiplet_table()` and stops clearly when `allelic_exclude`
    leaves no allele votes.
  * `segment_clone(gain_support)`: a gain is above the clone's integer baseline and a run is never replaced by its
    own state. `split_disagree()` tests clones on the state grid of their baseline.
  * Documented that the confirmation null refits rho only, never the depth t.
* MEDICC2 export:
  * No segment spans a dropped range (`medicc2_pieces(max_gap = 0)` by default; `medicc2_table()` never merges
    across gaps).
  * Per-cell states keep the chaining flip in the leave-one-out orientation: cells of the reference clone were
    scored on the wrong haplotype on flipped pieces.
  * `imbalance` segments enter at the least-imbalanced state of the clone's integer baseline; `medicc2_table()`
    warns when it clips at `cap`; `cell_piece_states(baseline = )` scores cells of clones with a baseline other than
    2; numeric clone ids are handled.
* Functions that seed the random-number generator restore the caller's random state (normal mode, tumour mode and
  the simulator's genome). Results of `call_scn()` are unchanged; a script that draws random numbers after calling
  one of these functions directly sees another stream.
* The caller finds the extractor's bins file under its bin-size name (`bins_<tag>.h5ad`) through the new
  `bins_file()`; `bins_100kb.h5ad` is still preferred when present. Bin sizes other than 100 kb are readable but
  not validated.
* Single-cell track plots: the depth baseline follows the features' depth reference and the clone's ploidy
  baseline, normal-mode events on haploid chromosomes get haploid states, a clone's reportable segments that the
  cell does not confirm are drawn as inherited, and every state label has a colour.
* Follow-up fixes:
  * `clean_reference()`: when no clone has allele votes on its event or control regions, the whole candidate pool is
    kept (threshold `Inf`) instead of an error.
  * `caller_tumour()` `checkpoint`: a resumed run continues with the candidate baselines (and run notes) of the run
    that wrote the checkpoint, so it gives the same results.
  * `simulate_scn()`: a `genome` expression that draws random numbers no longer moves the caller's random stream.
  * `assign_cells()`: a piece without a state of a clone on a haploid chromosome is scored as the neutral 1:0 (it was
    taken at the clone's baseline, i.e. at the cell's median depth).
  * Tumour mode takes the depth as relative to the reference pool whenever there is one; with a `min_ref` below 10
    the assignment and the per-cell scores ignored a pool of fewer than 10 cells that the clone profiles used.
  * `cell_tracks()`: in tumour mode the depth baseline follows the caller's (B copies without a reference pool,
    whatever the features' depth method).
  * `cell_tracks()`: a segment is drawn as confirmed only when its call is reportable, so the confirmed segments are
    the cell's events.
  * `plot_cells_pdf()` falls back to `pdf()` when `cairo_pdf()` opens no device (macOS without XQuartz), and restores
    the device that was current; `raster = TRUE` draws unrasterised points, with a message, where ggrastr cannot
    rasterise.
* Input checks and clearer errors (results on valid input are unchanged):
  * `call_scn()` and `cell_features()` complete a partial `params` list with the defaults (it stopped in
    `depth_stratum()`). The numeric caller parameters are checked for type and range at every entry point, with a
    message that names the parameter and what it means (e.g. `null_q` is the quantile 0.999, not the budget 0.001).
  * Normal mode stops early with the cause when no cell is a null cell (e.g. the `flat` column of `cell_meta` matches
    no cell of the data) and points to `null_cells = "select"`; it used to stop with a message about allele votes.
    The run notes count the `flat` cells that are cells of the data. A run note (and, with very few rows, a warning)
    names per-cell thresholds taken from fewer null rows than the budget quantile needs.
  * A given `embedding` loses the trailing `-1` of its row names like every other barcode input, and a data.frame
    needs cell row names. An embedding without matching cells skips the kNN pools with a warning instead of stopping
    in `knn_pools()`; too few null cells for random null pools skip those pooled calls with a warning instead of
    stopping in `pooled_thresholds()`; kNN pools that cannot be thresholded are noted.
  * `consolidate_calls()` nests calls without coordinates by name: in a `caller_normal(regions = NULL)` run a 1p and
    a 1q call of one cell are two events, and tiles no longer nest under an arm. Runs through `call_scn()` always had
    coordinates and are unchanged.
  * `caller_normal()` reads factor columns of the features as character. `call_scn()` shows each distinct warning
    once per run (the allelic-mask pass and the null selection check repeated those of the main run).
  * `scn_embedding()` sets its default high-pass window from base pairs (2.1 Mb: still 21 bins at 100 kb, 43 at
    50 kb), and `cell_features()` stops with a clear message on bins wider than 1 Mb.
  * Tumour mode: a sample too small or too shallow for any clone to keep `min_size` confident members for the next
    round, or for any cell to reach `trunk_post`, stops with an error that names the cause and the options to change
    instead of an internal error (`object 'nA' not found`). New run notes name clones whose allelic overdispersion
    `rho` is at the top of its grid and, with `ploidy = "fit"`, clones whose baseline is the lowest or highest
    candidate. `assign_cells()` checks that `par` covers every clone, `discover_within()` accepts a cell without a
    fragment count, and `simulate_scn()` works on a one-bin genome.
* Files and command line:
  * `write_lasco()`, `write_bins_h5ad()` and `write_alleles_h5ad()` write to a temporary location and replace
    the previous output only when everything is written; a failure part-way left a mixed result directory with the
    previous result gone. The tumour-mode checkpoint is written the same way. `write_fragments()` stops on a path
    that does not end in `.gz` (it deleted the table it had just written).
  * The readers check the `format_version` that the extractor now writes to `summary.json`: a directory written by a
    newer extractor stops with a message, one without the stamp (every earlier extraction) is read as before, and a
    directory with `partials/` but no `summary.json` warns about an unfinished merge. `write_sim_dataset()` writes a
    stamped `summary.json`.
  * The tabix path of `read_votes()` finds the fragment columns by the names of the table's header line instead of
    fixed positions. A missing fragment table gives a clear error. `read_bins_h5ad()` reads files with a dense `X`.
  * `cli_args()` gains `strict = FALSE`. With `strict = TRUE` a missing or non-numeric value, a repeated flag and an
    unknown flag are errors, and `--key=value` is accepted. `call_scn.R` and `plot_cells.R` parse strictly (a flag
    without its value used to become `TRUE`: `--seed` alone ran with seed 1) and accept `--version`.
  * `call_scn.R`: a sample `type` other than normal / tumour / tumor stops with a message (it silently ran normal
    mode). The command line is recorded in `NOTES.md`, and `session_info.txt` (R and package versions) is written
    (`write_lasco(session_info = TRUE)`).
* Simulator:
  * `simulate_scn()`: `seed` now controls the simulated data when the genome is the default or an inline
    `sim_genome()`; before, every seed gave the same data. Seed 1 with the default genome gives the same data as
    before. With a genome table built beforehand (`g = sim_genome(); simulate_scn(genome = g)`) or a user's own bins
    table, the simulated data differ from earlier versions at every seed, because the random stream now starts
    after the genome's draws.
  * Het SNPs are at unique positions; a draw on an occupied position moves to the next free one.
  * `write_bins_h5ad()` / `write_alleles_h5ad()`: missing values in character columns are written as anndata
    categoricals and read back as `NA`, instead of as the string `"NA"`.
* Tests: the main normal-mode and tumour-mode simulations are also checked at three further seeds. Before the seed
  fix every simulated fixture was drawn from one random stream, whatever seed it named.
* Tests: the recall checks of the normal-mode simulation count singlet carriers (in a multiplet barcode one of two or
  three nuclei carries the event) and read the chr2 CN-LOH at the event's own resolution; with these they also hold,
  and are checked, at the further seeds. Shared simulated inputs are built once per test process and only when used.
* Extractor (Python):
  * `extract` / `run` check each chromosome against the BAM header, the FASTA and the chromosome sizes before the
    BAM pass. A mismatch (another assembly or naming) stops with a message naming the file, instead of binning on
    the wrong lengths or writing bins without GC.
  * QC-fail reads (flag 0x200) are skipped and counted in a new `n_qcfail` column. Primary records without CIGAR
    are skipped (they crashed the chromosome) and counted in `n_no_cigar`; they are not in the per-cell record
    counts. Records without SEQ count in depth and fragments but carry no SNP observation (counted in `n_no_seq`).
  * FRiP (`frip`) counts peak fragments among the clean (non-blacklisted) fragments, matching its denominator;
    values drop slightly where blacklisted fragments overlap peaks.
  * Biallelic SNVs require REF and ALT in A/C/G/T everywhere (`extract`, `select-hets`, `hybrid-phase`). A SNP
    inside a reference skip of a read is no longer counted as an `other` allele.
  * The bins file is named after the bin size by default (`bins_100kb.h5ad` for 100 kb as before); `--tag` still
    overrides.
  * `merge` without `--chroms` merges the chromosomes `run` extracts (the main chromosomes of the BAM header) and
    fails, naming them, when some have no finished partial (a job that died); `--allow-missing` merges without
    them and lists them in `summary.json`. Without an output directory it gives a usage error.
  * `merge` removes any other `bins_*.h5ad` of the output directory, so a re-run at another bin size leaves one
    bins file.
  * `index-check` exits with status 1 on a stale or missing index.
  * `run` reports a worker killed for memory with the unfinished chromosomes and a hint to lower `--jobs`, and
    removes the finished-markers of the chromosomes it extracts before starting, so only chromosomes finished in
    that run count as finished.
  * `select-hets --loci` matches loci contigs that differ by the `chr` prefix. `select-hets` fails when no site
    is selected (it wrote an empty VCF) and warns when none is on an autosome.
  * A FASTA without chrM, or with another chrM length, is a warning: chrM's bins have no GC content.
  * The bins file tag of a depth layer written by an older version follows that layer's own bin size.
  * The per-bin layers are built sparse, with identical output and far less memory at small bin sizes.
  * `summary.json` and the h5ad outputs carry a `format_version`. The merged `params` describe the sample: the
    per-chromosome `chrom`, `region` and `command` are dropped, and counts and run time are summed over the
    chromosomes.
  * `extract` and `run` check the BAM index before they read the BAM and stop on a missing index or one older than
    the BAM, as `index-check` does; `--allow-stale-index` accepts an older index with a warning (e.g. files copied
    with new modification times). `.csi` indexes are recognised.
  * With `--snps`, the fragment table gets its haplotype votes also when the alleles layer is not requested
    (`--layers depth,fragments` wrote a table without votes).
  * Mask BED files may be space-separated and use either contig naming (`chr1` / `1`, `chrM` / `MT`); they applied
    nothing, silently. A mask file that applies nothing because of its contig names is warned about.
  * `merge` removes top-level outputs of a layer that its partials no longer have.
  * `select-hets --sample` selects one sample of a multi-sample VCF and is required for one (the first sample was
    used silently). `select-hets` and `hybrid-phase` write the VCF and its index through temporary files.
  * Clear messages instead of tracebacks for a bad `--binsize` or `--region`, problems in the sample yaml (with
    warnings for unknown keys), unindexed `select-hets` inputs and a malformed centromere table.
  * Since 0.1.1: `--vote-ps` (one vote per phase set), input metadata in each partial with checks at `merge`,
    `--allow-missing`, an interruption-safe `merge`, and a report of barcode-map matches.
* Packaging and documentation:
  * The container image installs `plot_cells.R` on the PATH, the image pushed for a release is the one that passed
    the smoke test, and each build records the resolved conda, pip and R package versions
    (`lasco-image-lock.txt`, attached to the GitHub release). The smoke test runs the extractor on a small BAM,
    phased VCF and reference that it writes itself (`tools/smoke_test.sh --extract-only` for that part alone).
  * `environment.yml` requires R >= 4.2, as DESCRIPTION does; `tools/check_env.sh` keeps it in step with the R and
    Python dependencies. Continuous integration lints the extractor with ruff and runs a weekly wide matrix (macOS,
    R oldrel, Python 3.10 to 3.13).
  * The phasing recipe's clean BAM also drops QC-fail reads (`samtools view -F 0xf04`), as the extractor does.
    `sample_template.yaml` lists every key the extractor and the caller read. The extractor README has a table of
    all options per command, the coordinate conventions of the outputs and which outputs the R caller reads. The
    reference index of the documentation site is grouped by task. New `CONTRIBUTING.md` with the release checklist.
* Development versions are marked as such (R 0.1.1.9000, Python 0.1.2.dev0), and the extractor records its version
  in its output. Python packaging uses an SPDX license expression and needs setuptools >= 77.

# scphasedcn version 0.1.1

* Extractor (Python): the `read_id` of a read whose name does not follow the SPLONGGET convention
  (`<CB>_#<uuid>_<sign><piece>of<npieces>`) is now a stable 64-bit blake2b digest of the name. It was Python's `hash()`,
  which is salted per process, so for BAMs from other pipelines the `read_id` column of `fragments.tsv.gz` changed
  from run to run. Reads named in the SPLONGGET convention are unaffected, and so are depth, alleles and the caller.
* No changes to the R package.

# scphasedcn version 0.1.0

First public release of scphasedcn.

* `call_scn()`: copy-number calls per cell and region from an extraction directory (`scphasedcn run`), combining read depth
  and read-phased alleles.
  * Normal-tissue mode (`caller_normal()`): null cells selected from the data, Student-t / beta-binomial nulls,
    fold-cross-validated thresholds at 1 false call per 1,000 null cell-regions, per-cell and pooled calls, events.
  * Tumour mode (`caller_tumour()`): clone discovery, allele-specific clone copy-number states, likelihood
    assignment of every cell, per-cell inherited and confirmed calls, MEDICC2 input (`medicc2_pieces()`,
    `medicc2_table()`).
* `write_scphasedcn()` / `read_scphasedcn()`: flat result tables, the parameters used (`params.yaml`) and run notes.
* Command line: `system.file("scripts", "call_scn.R", package = "scphasedcn")`, on `--dir` + `--out`, or on a sample
  yaml (`inst/extdata/sample_template.yaml`) with `--config` + `--sample`.
* `make_cell_meta()`: the cell metadata table (cell types, known copy-number-flat cells, groups) from the extractor's
  `cells_qc.tsv` and your own labels.
* The hg38 centromere table ships with the package (`hg38_centromeres()`); the chrX centromere is masked like the
  autosomal ones.
* `simulate_scn()` / `write_sim_dataset()`: simulated SPLONGGET-like data in the extractor's layout.
* Vignettes: getting started, inputs (phasing recipe, extraction, cell metadata), outputs.
