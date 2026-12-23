# Review guide for lasco

Guidance for automated (Claude) and human PR reviews. `CONTRIBUTING.md` has the house rules
and the CI layout this guide builds on. The automated reviewer only sees the diff and cannot
run R or Python, so it must never claim that tests, `R CMD check`, pytest or the smoke test
pass or fail.

## Tests and checks

- CI (`.github/workflows/check.yaml`, summed up by `ci-ok`): `consistency`
  (`tools/check_versions.sh`, the two copies of the centromere table, `tools/check_env.sh`),
  `lint` (ruff), and, when their inputs change, `python` (pytest, with a coverage floor),
  `integration` (the R readers on real extractor output, and `tools/smoke_test.sh`),
  `r-cmd-check`, `r-tests` (planned and checked by `plan-tests` and `r-tests-sum`) and
  `pkgdown-check`. A job skipped by the paths filter counts as
  passed: check that a change is covered by a job that actually runs (for example, a change
  to the extractor's output that no R test reads).
- On pull requests `r-cmd-check` runs without tests, and `r-tests` runs only the R test files
  that `tools/select_tests.R` selects from the coverage map `tests/test-map.tsv` (the test
  files that execute each changed function). So a new or changed R function must be
  exercised by a test file, and a new test belongs in the topical file of the code it tests.
  Flag a PR that adds a function no test calls, or that moves tests between files or splits
  an `R/` file without rebuilding the map (`Rscript tools/build_test_map.R`).
- `container.yaml` builds the image and runs `tools/smoke_test.sh` in it when `containers/`,
  `environment.yml`, `DESCRIPTION`, `python/pyproject.toml`, `inst/scripts/` or the smoke
  test change.
- The tests of the command-line scripts (`inst/scripts/call_scn.R`, `plot_cells.R`) run only
  on the installed package: under `R CMD check`, in `r-tests`, or with `LASCO_TEST_CLI=true`;
  a new script test needs the same `skip_if_not()` guard.
- Every fix comes with a test that fails before it. Flag new behaviour without a test, and
  tests that only assert "no error" where a call, a state, a clone or a written value could be
  checked. Tests use small simulated inputs (`R/simulate.R`, `tests/testthat/helper-*.R`,
  `python/tests/conftest.py`) and stay fast.
- Simulated data does not replace a real sample. When a PR changes calls, thresholds, the
  null fit, clone discovery or the extractor's counting, ask in the summary for a run on a
  real sample, compared with the previous version.

## Silent wrong answers (the failure mode to look for)

A wrong copy-number call looks as plausible as a right one. Look for:

- **Changed results without saying so.** Results stay bit-identical unless the PR says
  otherwise: a change that alters a call, threshold, clone or written value on input that
  worked before needs a `NEWS.md` entry, and new behaviour that is a choice comes behind a
  parameter whose default keeps the old behaviour. Watch for changed defaults, reordered
  random number use (seeds, `set.seed()`, sampling order) and changed tie-breaking or sort
  order.
- **Defaults in two places.** A new caller parameter goes into `caller_defaults()`
  (`R/caller_core.R`) and `inst/config/caller.yaml` (a test checks that they mirror each
  other); tumour-mode options go into `clone_defaults()` (`R/clones_tumour.R`). Flag a
  parameter read from `params` or `opts` that is in neither, and a hard-coded constant that
  duplicates one.
- **Extractor and reader drift.** The Python extractor writes the extraction directory and
  the R package reads it (`R/io.R`, `read_votes()` in `R/features.R`). A changed column, file,
  layer or `FORMAT_VERSION` (`python/src/lasco/writers.py`) must change both sides, and
  `tools/check_extraction_io.R` with them. The centromere table exists twice
  (`inst/extdata/` and `python/src/lasco/resources/`) and must stay identical.
- **Coordinates and units.** 0- vs 1-based and half-open vs closed intervals between BAM,
  VCF, BED, tabix queries and the bin tables; bin size and fragment-count units; chromosome
  naming (`chr1` vs `1`) and chrX/chrY/chrM handling for male and female samples.
- **Allele orientation.** Phase sets, haplotype labels and the orientation of blocks: a
  change that flips or merges haplotypes across phase-set boundaries changes allelic calls
  without an error.
- **Zero-row, `NA` and single-element cases.** A cell or region without SNPs or votes, a
  chromosome without data, one cell, one clone, an all-`NA` column. With data.table, also
  check `by` on an empty table, joins that drop or duplicate rows (missing `nomatch`,
  non-unique keys), modification by reference of a table the caller still uses, and
  `ifelse()` or recycling into a zero-row table.
- **Multiple testing and thresholds.** Event FDR (`R/event_fdr.R`) and quantile thresholds:
  check which cells or regions enter the null and that the comparison (`<` vs `<=`) matches
  the documentation.

## Public API

- Exported functions keep their names and arguments: downstream scripts call them directly,
  including helpers that look unused in this repository. A new argument goes at the end, with
  a default that keeps the old behaviour. Flag a renamed, removed or reordered argument and a
  removed export.
- The command-line scripts keep their `--key value` flags and the sample yaml keys; the
  extractor keeps its subcommands and options (`lasco run`, `combine`, ...).

## Conventions

- R: assignment is `=`, not `<-` (except inside a call's arguments). data.table, not dplyr.
  Calls to other packages are namespaced; a package in `Suggests` needs a `requireNamespace()`
  guard in code and `skip_if_not_installed()` in tests.
- Roxygen is the source: a changed signature or behaviour needs its `@param`/`@return` text
  changed and `man/` and `NAMESPACE` regenerated (`devtools::document()`). Flag a hand-edited
  `.Rd` file and `man/` or `NAMESPACE` that do not match the roxygen in the same PR.
- A new dependency goes into `DESCRIPTION` or `python/pyproject.toml` **and**
  `environment.yml` (`r-<name>`, `bioconductor-<name>`); it is also the container recipe.
- Python: the extractor's options are documented in `python/README.md`, one table per
  command; flag an option added or changed without its table row. Code follows the ruff rules
  of `python/pyproject.toml`.
- Versions: R `X.Y.Z.9000` and Python `X.Y.Z.devN` between releases, plain `X.Y.Z` only in a
  release PR (`tools/check_versions.sh`).
- User-visible changes have a `NEWS.md` entry under `# lasco (development version)`.
  `README.md`, the vignettes and `python/README.md` describe what the code does; flag a change
  that makes one of them wrong.
- New top-level files that are not part of the R package need a `.Rbuildignore` entry.

## Public repository

The repository is public. Flag internal file system paths, cluster, account or project names,
sample ids and private file names in code, comments, tests, documentation or commit messages.

## Do not comment on

- Formatting, line wrapping and comment wording.
- Generated files: `man/*.Rd`, `NAMESPACE` (beyond being out of date).
- The `version` and `sha256` values in `recipes/`, which change only in release PRs.
