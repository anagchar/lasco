# Contributing to LASCO

The repository holds two packages that are released together under one version: the R package (the caller, at the
root) and the Python extractor (`python/`). Bug reports and pull requests are welcome on
[GitHub](https://github.com/ljwharbers/lasco/issues).

## Development setup

```bash
git clone https://github.com/ljwharbers/lasco && cd lasco
conda env create -f environment.yml && conda activate lasco     # or: micromamba create -f environment.yml
pip install -e "./python[test]"                                    # the extractor, editable, with pytest
R CMD INSTALL .                                                    # the R package (needed by the command-line tests)
```

For R development also install `devtools` and `roxygen2` (not part of `environment.yml`). `environment.yml` is also
the recipe of the container image (`containers/Dockerfile`): a new R `Imports` / `Suggests` package or Python
dependency goes into `DESCRIPTION` or `python/pyproject.toml` and into `environment.yml` (`r-<name>` or
`bioconductor-<name>`); `tools/check_env.sh` checks this.

## Tests

- R: `devtools::test()` (files run in parallel, `Config/testthat/parallel`; `devtools::test(filter = "io")` runs one
  file). The tests of the command-line scripts (`inst/scripts/call_scn.R`, `plot_cells.R`) load the installed package:
  they run under `R CMD check`, or with `LASCO_TEST_CLI=true` after `R CMD INSTALL .`.
- Python: `pytest python/tests` (on the installed package; for a source tree without installing,
  `PYTHONPATH=python/src pytest python/tests`). `python/tests/conftest.py` builds a tiny BAM and VCF with pysam.
- Both together: `python tools/tiny_extraction.py <dir>` writes the extraction directory of the Python test sample and
  `Rscript tools/check_extraction_io.R <dir>` reads it with the installed R package.
- Installation: `bash tools/smoke_test.sh [dir]` writes a tiny BAM, reference and phased VCF, runs `lasco run` on
  them, then runs `call_scn.R` on a simulated sample, and checks the outputs. `--extract-only` runs the extractor part
  alone (no R needed); `LASCO_BIN` replaces the `lasco` command (e.g.
  `LASCO_BIN="python -m lasco.cli"` with `PYTHONPATH=python/src`). The container workflow runs it inside
  the image. The documentation writes `call_scn.R` / `plot_cells.R` as commands on the PATH (the container; a conda
  environment with the `install` line of the README); the smoke test falls back to their `system.file()` path.
- `R CMD check --no-manual` before a pull request that changes documentation, `DESCRIPTION` or vignettes.

## House rules

- R code uses `=` for assignment (not `<-`) and data.table. Functions are documented with roxygen2: edit the
  comments in `R/`, run `devtools::document()` and commit the regenerated `man/` and `NAMESPACE`.
- Results stay bit-identical unless a change says otherwise: a change that alters a call, threshold, clone or written
  value on input that worked before says so in `NEWS.md`, and new behaviour that is a choice comes behind a parameter
  whose default keeps the old behaviour.
- Exported functions keep their names and arguments (scripts use them); new arguments go at the end with a default
  that keeps the old behaviour.
- A new caller parameter goes into `caller_defaults()` and `inst/config/caller.yaml` (a test checks that they mirror
  each other); tumour-mode options go into `clone_defaults()`.
- Every fix comes with a test that fails before it. Keep tests fast (small simulated inputs).
- Python: the extractor's options are documented in `python/README.md` (one table per command); `ruff check python`
  with the rules of `python/pyproject.toml` runs in CI.
- This is a public repository: no internal paths, cluster or account names, sample ids or private file names in code,
  comments, tests, documentation or commit messages.

## Continuous integration

`.github/workflows/check.yaml` runs on pull requests, pushes to `main`, weekly (Monday) and on demand. `ci-ok` sums up
its jobs and is the status check required for merging; a job skipped by the paths filter counts as passed.

- Always: `consistency` (`tools/check_versions.sh`, the two copies of the centromere table, `tools/check_env.sh`) and
  `lint` (ruff).
- When their inputs change (paths filter): `python` (pytest on Python 3.10 and 3.12, with line coverage and a floor on
  3.12, plus sdist / wheel metadata), `integration` (the R readers on real extractor output, then
  `tools/smoke_test.sh`: a tiny BAM through `lasco run`, simulated data through `call_scn.R`), `r-cmd-check` and
  `r-tests` (below) and `pkgdown-check` (`pkgdown::check_pkgdown()`).
- R tests on pull requests: `r-cmd-check` runs `R CMD check --as-cran --no-tests` (Ubuntu, R release) and `r-tests`
  runs only the test files that exercise what the pull request changes, on the installed package with
  `NOT_CRAN=true` and `LASCO_TEST_CLI=true`. `tools/select_tests.R` picks them: for each changed top-level function in
  `R/` the test files that the coverage map `tests/test-map.tsv` lists for it (a change outside any function selects
  every test of that file), every changed test file, and for `inst/scripts/`, `inst/config/` and `inst/extdata/` the
  test files that name the changed file. Changes to the test helpers, `DESCRIPTION`, `NAMESPACE`, the map, the
  selector, the sharder or their tests (`tools/tests/`) or `check.yaml`, or a changed function the map does not know,
  run every test file. A changed function that no test runs (new, or listed in the map without a test file) selects
  nothing and gets a warning in the job summary: add a test for it. Pushes to `main` run every test file in `r-tests`
  on Ubuntu and macOS, and R CMD check without the tests.
- Sharding: `plan-tests` packs the test files into shards of about 10 min (`tools/shard_tests.R`, from the run times in
  `tests/test-times.tsv`; a file not listed there counts as the median), `r-tests` runs one job per platform and shard,
  and `r-tests-sum` checks that every planned test file ran exactly once on every platform. The tools' own tests:
  `TESTTHAT_PARALLEL=FALSE Rscript -e 'testthat::test_dir("tools/tests")'`.
- The map comes from covr (`Rscript tools/build_test_map.R`, which also writes the line coverage per file to
  `tests/coverage-summary.tsv` and the run time per test file to `tests/test-times.tsv`). The weekly run rebuilds them
  and opens a pull request when they changed; rebuild the map by hand after moving tests between files or splitting a
  file in `R/`, and add the new files' times to `tests/test-times.tsv` when splitting a test file.
- Only in the weekly scheduled run and manual runs (`gh workflow run check.yaml`): every job regardless of the paths
  filter, with the R tests and R CMD check also on R oldrel-1 (Ubuntu) and macOS (R CMD check runs the tests only on
  Ubuntu R release), pytest also on Python 3.11 and 3.13, and `test-map`.

`.github/workflows/container.yaml` builds the image on pull requests that change it or the packages' dependencies
(`containers/`, `environment.yml`, `DESCRIPTION`, `python/pyproject.toml`, `inst/scripts/`, `tools/smoke_test.sh`),
runs the smoke test in it and uploads the image's resolved package versions (artifact `image-lock`); on a tag `vX.Y.Z`
(and on manual runs) it pushes the tested image to `ghcr.io/ljwharbers/lasco`. `.github/workflows/pkgdown.yaml`
deploys the documentation site on pushes to `main` and on releases.

`.github/workflows/claude-review.yaml` reviews pull requests with Claude and posts inline comments and a summary,
following `REVIEW.md`. It runs when a pull request from a branch of this repository is opened, reopened or marked
ready for review (drafts wait); a maintainer comment `@claude review` re-runs it on any pull request, including one
from a fork. It is not part of `ci-ok`.

## Release checklist

1. On a branch: set the versions to the plain release `X.Y.Z` in `DESCRIPTION` (`Version:`) and
   `python/src/lasco/__init__.py` (`__version__`). `tools/check_versions.sh` requires plain `X.Y.Z` on a release
   tag and a development marker anywhere else (R `X.Y.Z.9000`, Python `X.Y.Z.devN`), so this commit fails the
   `consistency` job on `main` by design until step 5.
2. `NEWS.md`: rename the heading `# lasco (development version)` to `# lasco X.Y.Z`. Update the container
   tag and the latest release in `README.md`. Merge.
3. Tag the merge commit `vX.Y.Z` and push the tag: the container workflow checks that both versions are `X.Y.Z`,
   builds, smoke-tests and pushes `ghcr.io/ljwharbers/lasco:X.Y.Z` and `:X.Y`.
4. Create the GitHub release of the tag right away (`gh release create vX.Y.Z --notes-file <notes>`), so that it exists
   when the image is pushed and the workflow can attach `lasco-image-lock.txt` (the resolved package versions of
   the image) to it; otherwise attach that file from the run's `image-lock` artifact by hand. Publishing the release
   also rebuilds the documentation site.
5. Right after tagging, bump both versions to the next development version on `main`: R `X.Y.Z.9000`, Python
   `X.Y.(Z+1).dev0`, and open a new `# lasco (development version)` heading in `NEWS.md`.
6. Bioconda: `recipes/lasco/meta.yaml` and `recipes/r-lasco/meta.yaml` hold the version and `sha256` of the
   last release. Set `version` to `X.Y.Z` and `sha256` to that of the GitHub tarball
   (`curl -sL https://github.com/ljwharbers/lasco/archive/refs/tags/vX.Y.Z.tar.gz | sha256sum`), commit them with
   step 5, and update `recipes/lasco` and `recipes/r-lasco` in bioconda-recipes (the bioconda autobump bot may open
   that pull request first). Releases up to 0.1.1 were published as `scphasedcn` / `r-scphasedcn`.