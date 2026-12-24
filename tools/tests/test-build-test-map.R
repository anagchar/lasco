# Tests of tools/build_test_map.R --merge on a throwaway directory: a fake package with fake test files and fake shard
# output (*.lines.tsv, *.status.tsv), checking the three tables it writes. Run from the repository root:
#   TESTTHAT_PARALLEL=FALSE Rscript -e 'testthat::test_dir("tools/tests")'

library(testthat)

builder = normalizePath(file.path("..", "build_test_map.R"), mustWork = TRUE)  # test_dir() runs in tools/tests
rscript = file.path(R.home("bin"), "Rscript")

# a fake package whose test files are `names`, an optional existing tests/test-times.tsv and shard output with the
# given seconds per test file; runs --merge and returns the package directory
merge_fake = function(seconds, old_times = NULL) {
  root = tempfile("btm")
  dir.create(file.path(root, "tests", "testthat"), recursive = TRUE)
  dir.create(file.path(root, "map"))
  writeLines("Package: fake", file.path(root, "DESCRIPTION"))
  for (n in names(seconds)) {
    writeLines("", file.path(root, "tests", "testthat", paste0("test-", n, ".R")))
    write.table(data.frame(r_file = "R/a.R", line = 1:2, `function` = c("f", "g"), hit = c(1L, 0L), check.names = FALSE),
                file.path(root, "map", paste0(n, ".lines.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(data.frame(test_file = n, tests = 1L, failed = 0L, errors = 0L, skipped = 0L, seconds = seconds[[n]]),
                file.path(root, "map", paste0(n, ".status.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  }
  if (!is.null(old_times))
    write.table(data.frame(test_file = names(old_times), seconds = sprintf("%.1f", old_times)),
                file.path(root, "tests", "test-times.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  out = withr::with_dir(root, system2(rscript, c(shQuote(builder), "--merge", "map"), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(out, "status"))) stop(paste(out, collapse = "\n"))
  root
}
read_times = function(root) read.delim(file.path(root, "tests", "test-times.tsv"), colClasses = c("character", "numeric"))

test_that("--merge writes the run times when there is no table yet, sorted by test file", {
  root = merge_fake(c(b = 12.34, a = 100))
  expect_identical(readLines(file.path(root, "tests", "test-times.tsv")), c("test_file\tseconds", "a\t100.0", "b\t12.3"))
})

test_that("--merge keeps a time within 25 %, rewrites one further off, drops removed files and adds new ones", {
  # keep: 120 vs 100 (20 %), 1.2 vs 1 (20 %); rewrite: 130 vs 100, 60 vs 100; gone dropped; new added
  root = merge_fake(c(keep = 120, small = 1.2, up = 130, down = 60, new = 7),
                    old_times = c(down = 100, gone = 50, keep = 100, small = 1, up = 100))
  t = read_times(root)
  expect_identical(t$test_file, c("down", "keep", "new", "small", "up"))
  expect_identical(t$seconds, c(60, 100, 7, 1, 130))
})

test_that("--merge writes the map and the coverage summary from the shard output", {
  root = merge_fake(c(a = 1, b = 2))
  map = read.delim(file.path(root, "tests", "test-map.tsv"), colClasses = "character", check.names = FALSE)
  expect_identical(map$test_file, c("a", "b", ""))
  expect_identical(map[["function"]], c("f", "f", "g"))
  summ = read.delim(file.path(root, "tests", "coverage-summary.tsv"), colClasses = "character")
  expect_identical(summ$percent, c("50.0", "50.0"))
})
