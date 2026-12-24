# Tests of tools/select_tests.R on throwaway git repositories: a tiny fake package with a fake tests/test-map.tsv,
# a `base` tag on main and a `pr` branch with one commit on top. Run from the repository root:
#   TESTTHAT_PARALLEL=FALSE Rscript -e 'testthat::test_dir("tools/tests")'
# (serially: testthat would take Config/testthat/parallel from the package's DESCRIPTION, and its workers fail
# outside a package)

library(testthat)

selector = normalizePath(file.path("..", "select_tests.R"), mustWork = TRUE)  # test_dir() runs in tools/tests
rscript = file.path(R.home("bin"), "Rscript")
skip_if(!nzchar(Sys.which("git")), "no git")

git = function(...) {
  out = suppressWarnings(system2("git", shQuote(c("-c", "user.name=test", "-c", "user.email=test@example.com", "-c", "commit.gpgsign=false",
                                          "-c", "core.hooksPath=/dev/null", ...)), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(out, "status"))) stop("git ", paste(c(...), collapse = " "), ": ", paste(out, collapse = "\n"))
  invisible(out)
}
write_files = function(files) {
  for (p in names(files)) {
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    writeLines(files[[p]], p)
  }
}

# R/a.R: constant K, f (uses K), g (with a nested function), h; R/b.R: u (names data.tsv), untested; R/c.R: w (not in
# the map although it exists on the base: a stale map), run_cli
base_files = list(
  "DESCRIPTION" = "Package: fake",
  "R/a.R" = c("# a.R: fake functions", "", "K = 3", "", "#' doc of f", "f = function(x) {", "  y = x + K", "  y", "}", "",
              "g = function(x) {", "  inner = function(z) z * 2", "  w = inner(x)", "  w + 1", "}", "", "h = function() 1"),
  "R/b.R" = c("u = function() {", "  read.delim(system.file(\"extdata\", \"data.tsv\", package = \"fake\"))", "}", "",
              "untested = function() 2"),
  "R/c.R" = c("w = function() 0", "", "run_cli = function() 0"),
  "tests/testthat/helper-x.R" = "x = 1",
  "tests/testthat/test-a.R" = "test_that(\"f\", expect_equal(f(1), 4))",
  "tests/testthat/test-b.R" = "test_that(\"u\", expect_true(is.data.frame(u())))",
  "tests/testthat/test-cli.R" = "script = system.file(\"scripts\", \"run.R\", package = \"fake\")",
  "tests/testthat/test-cfg.R" = "cfg = system.file(\"config\", \"x.yaml\", package = \"fake\")",
  "inst/scripts/run.R" = "cat(1)",
  "inst/scripts/other.R" = "cat(2)",
  "inst/config/x.yaml" = "a: 1",
  "inst/extdata/data.tsv" = "a",
  "inst/extdata/unused.tsv" = "a",
  "README.md" = "fake",
  "man/f.Rd" = "% fake",
  "python/x.py" = "x = 1",
  "tests/test-map.tsv" = c("r_file\tfunction\ttest_file", "R/a.R\tf\ta", "R/a.R\tf\tb", "R/a.R\tg\ta", "R/a.R\th\tcfg",
                           "R/b.R\tu\tb", "R/b.R\tuntested\t", "R/c.R\trun_cli\tcli")
)

make_repo = function(files = base_files) {
  d = tempfile("seltest")
  dir.create(d)
  old = setwd(d)
  on.exit(setwd(old))
  write_files(files)
  git("init", "-q", "-b", "main")
  git("add", "-A")
  git("commit", "-q", "-m", "base")
  git("tag", "base")
  git("checkout", "-q", "-b", "pr")
  d
}
# one commit on the pr branch: `edits` replaces whole files (NULL deletes), `lines` replaces one exact line of a file
# by zero or more lines (list(path, from, to))
commit = function(d, edits = list(), lines = list()) {
  old = setwd(d)
  on.exit(setwd(old))
  for (e in lines) {
    x = readLines(e[[1]])
    i = match(e[[2]], x)
    if (is.na(i)) stop("no line ", e[[2]], " in ", e[[1]])
    writeLines(append(x[-i], e[[3]], after = i - 1), e[[1]])
  }
  for (p in names(edits)) if (is.null(edits[[p]])) unlink(p) else write_files(edits[p])
  git("add", "-A")
  git("commit", "-q", "--allow-empty", "-m", "pr")
}
select = function(d, base = "base", summary = FALSE) {
  old = setwd(d)
  on.exit(setwd(old))
  err = tempfile()
  sfile = tempfile(fileext = ".md")
  out = suppressWarnings(system2(rscript, c(shQuote(selector), base, if (summary) c("--summary", sfile)), stdout = TRUE, stderr = err))
  list(out = out, err = readLines(err), summary = if (summary) readLines(sfile) else NULL)
}
one = function(...) {
  d = make_repo()
  commit(d, ...)
  r = select(d)
  expect_length(r$out, 1)
  r$out
}

test_that("an edit inside a function runs the test files of that function", {
  expect_identical(one(lines = list(list("R/a.R", "  y = x + K", "  y = x + K + 0"))), "^(a|b)$")
})

test_that("an edit inside a nested function counts as its enclosing top-level function", {
  expect_identical(one(lines = list(list("R/a.R", "  inner = function(z) z * 2", "  inner = function(z) z * 3"))), "^(a)$")
})

test_that("a pure deletion inside a function selects that function", {
  expect_identical(one(lines = list(list("R/a.R", "  w = inner(x)", character()))), "^(a)$")
})

test_that("top-level code runs the test files of its R file and of the functions using a changed name", {
  # K: tests of R/a.R (a, b, cfg); f uses K (a, b)
  expect_identical(one(lines = list(list("R/a.R", "K = 3", "K = 4"))), "^(a|b|cfg)$")
})

test_that("comment and blank lines outside functions select nothing", {
  expect_identical(one(lines = list(list("R/a.R", "#' doc of f", c("#' doc of f, longer", "#' and more")),
                                    list("R/a.R", "# a.R: fake functions", c("# a.R", "")))), "NONE")
})

test_that("a deleted function runs its test files (base side)", {
  expect_identical(one(lines = list(list("R/a.R", "h = function() 1", character()))), "^(cfg)$")
})

test_that("a renamed function runs the test files of the old name and reports the new one as not covered", {
  d = make_repo()
  commit(d, lines = list(list("R/a.R", "h = function() 1", "h2 = function() 1")))
  r = select(d, summary = TRUE)
  expect_identical(r$out, "^(cfg)$")
  expect_true(any(grepl("::warning file=R/a.R::h2() is new", r$err, fixed = TRUE)))
  expect_true(any(grepl("`h2()` in R/a.R (new)", r$summary, fixed = TRUE)))
})

test_that("a function moved to another file runs its test files", {
  expect_identical(one(lines = list(list("R/a.R", "h = function() 1", character()),
                                    list("R/b.R", "untested = function() 2", c("untested = function() 2", "", "h = function() 1")))),
                   "^(cfg)$")
})

test_that("a new function no test runs selects nothing and is reported", {
  d = make_repo()
  commit(d, lines = list(list("R/b.R", "untested = function() 2", c("untested = function() 2", "", "k = function() 3"))))
  r = select(d, summary = TRUE)
  expect_identical(r$out, "NONE")
  expect_identical(r$err, "::warning file=R/b.R::k() is new and no test file runs it")
  expect_true(any(grepl("`k()` in R/b.R (new)", r$summary, fixed = TRUE)))
})

test_that("a changed function the map lists without tests is reported, not ALL", {
  d = make_repo()
  commit(d, lines = list(list("R/b.R", "untested = function() 2", "untested = function() 3")))
  r = select(d)
  expect_identical(r$out, "NONE")
  expect_identical(r$err, "::warning file=R/b.R::untested() changed, but no test file runs it")
})

test_that("a changed function absent from the map that exists on the base runs everything (stale map)", {
  expect_identical(one(lines = list(list("R/c.R", "w = function() 0", "w = function() 1"))), "ALL")
})

test_that("helpers, DESCRIPTION, the map, the selector, the sharder and their tests run everything", {
  expect_identical(one(edits = list("tests/testthat/helper-x.R" = "x = 2")), "ALL")
  expect_identical(one(edits = list("DESCRIPTION" = c("Package: fake", "Version: 1"))), "ALL")
  expect_identical(one(edits = list("tests/test-map.tsv" = c(base_files[["tests/test-map.tsv"]], "R/c.R\tw\ta"))), "ALL")
  expect_identical(one(edits = list("tools/select_tests.R" = "# x")), "ALL")
  expect_identical(one(edits = list("tools/shard_tests.R" = "# x")), "ALL")
  expect_identical(one(edits = list("tools/build_test_map.R" = "# x")), "ALL")
  expect_identical(one(edits = list("tools/tests/test-select-tests.R" = "# x")), "ALL")
  expect_identical(one(edits = list("R/sysdata.rda" = "x")), "ALL")
})

test_that("changed test files run; deleted ones are ignored", {
  expect_identical(one(edits = list("tests/testthat/test-b.R" = "test_that(\"u\", expect_true(TRUE))")), "^(b)$")
  expect_identical(one(edits = list("tests/testthat/test-b.R" = NULL)), "NONE")
  expect_identical(one(edits = list("tests/testthat/test-new.R" = "test_that(\"n\", expect_true(TRUE))")), "^(new)$")
})

test_that("snapshots run their test file; other files under tests/testthat run everything", {
  expect_identical(one(edits = list("tests/testthat/_snaps/b.md" = "# b")), "^(b)$")
  expect_identical(one(edits = list("tests/testthat/_snaps/cfg/plot.svg" = "<svg/>")), "^(cfg)$")
  expect_identical(one(edits = list("tests/testthat/fixture.tsv" = "a")), "ALL")
})

test_that("a script runs the test files naming it; an unnamed script runs everything", {
  expect_identical(one(edits = list("inst/scripts/run.R" = "cat(3)")), "^(cli)$")
  expect_identical(one(edits = list("inst/scripts/other.R" = "cat(3)")), "ALL")
})

test_that("config and data files run the test files and tested functions naming them; unnamed ones run everything", {
  expect_identical(one(edits = list("inst/config/x.yaml" = "a: 2")), "^(cfg)$")
  expect_identical(one(edits = list("inst/extdata/data.tsv" = "b")), "^(b)$")   # named by u() in R/b.R
  expect_identical(one(edits = list("inst/extdata/unused.tsv" = "b")), "ALL")
})

test_that("documentation, Python and man pages alone run nothing", {
  expect_identical(one(edits = list("README.md" = "fake 2", "python/x.py" = "x = 2", "man/f.Rd" = "% fake 2")), "NONE")
})

test_that("the test run times (they only change the shard packing) and the coverage summary alone run nothing", {
  expect_identical(one(edits = list("tests/test-times.tsv" = c("test_file\tseconds", "a\t1.0", "b\t2.0"))), "NONE")
  expect_identical(one(edits = list("tests/coverage-summary.tsv" = c("r_file\tlines\tcovered\tpercent", "TOTAL\t1\t1\t100.0"))),
                   "NONE")
})

test_that("test files the map does not know run with any selection", {
  files = base_files
  files[["tests/testthat/test-extra.R"]] = "test_that(\"e\", expect_true(TRUE))"
  d = make_repo(files)
  commit(d, lines = list(list("R/a.R", "h = function() 1", "h = function() 2")))
  expect_identical(select(d)$out, "^(cfg|extra)$")
})

test_that("the comparison starts at the merge base: later changes on the base branch do not count", {
  d = make_repo()
  old = setwd(d)
  git("checkout", "-q", "main")
  writeLines(c("Package: fake", "Version: 2"), "DESCRIPTION")
  git("commit", "-q", "-am", "main moves on")
  git("checkout", "-q", "pr")
  setwd(old)
  commit(d, edits = list("README.md" = "fake 2"))
  expect_identical(select(d, base = "main")$out, "NONE")
})

test_that("an unknown base, a missing map or an R file that does not parse run everything", {
  d = make_repo()
  commit(d, edits = list("README.md" = "fake 2"))
  expect_identical(select(d, base = "no-such-ref")$out, "ALL")
  nomap = base_files[names(base_files) != "tests/test-map.tsv"]
  d = make_repo(nomap)
  commit(d, lines = list(list("R/a.R", "h = function() 1", "h = function() 2")))
  expect_identical(select(d)$out, "ALL")
  d = make_repo(nomap)
  commit(d, edits = list("README.md" = "fake 2"))
  expect_identical(select(d)$out, "NONE")
  expect_identical(one(lines = list(list("R/a.R", "h = function() 1", "h = function() {"))), "ALL")
})

test_that("a usage error or an unwritable summary still prints one decision", {
  d = make_repo()
  commit(d, lines = list(list("R/a.R", "h = function() 1", "h = function() 2")))
  old = setwd(d)
  on.exit(setwd(old))
  run = function(...) suppressWarnings(system2(rscript, c(shQuote(selector), ...), stdout = TRUE, stderr = FALSE))
  expect_identical(run(), "ALL")
  expect_identical(run("base", "extra"), "ALL")
  expect_identical(run("base", "--summary", file.path(d, "no-such-dir", "summary.md")), "^(cfg)$")
})

test_that("the summary names the decision and the reason of each test file", {
  d = make_repo()
  commit(d, lines = list(list("R/a.R", "  y = x + K", "  y = x + K + 0")))
  r = select(d, summary = TRUE)
  expect_identical(r$out, "^(a|b)$")
  expect_true(any(grepl("2 of 4 R test files run", r$summary, fixed = TRUE)))
  expect_true(any(grepl("| a | `f()` in R/a.R |", r$summary, fixed = TRUE)))
  d2 = make_repo()
  commit(d2, edits = list("DESCRIPTION" = "Package: fake2"))
  r2 = select(d2, summary = TRUE)
  expect_true(any(grepl("`DESCRIPTION` changed", r2$summary, fixed = TRUE)))
})
