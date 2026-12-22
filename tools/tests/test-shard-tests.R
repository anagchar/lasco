# Tests of tools/shard_tests.R on throwaway directories: fake tests/testthat/test-<name>.R files and a fake
# tests/test-times.tsv. Run from the repository root:
#   TESTTHAT_PARALLEL=FALSE Rscript -e 'testthat::test_dir("tools/tests")'
# (serially: testthat would take Config/testthat/parallel from the package's DESCRIPTION, and its workers fail
# outside a package)

library(testthat)

sharder = normalizePath(file.path("..", "shard_tests.R"), mustWork = TRUE)  # test_dir() runs in tools/tests
rscript = file.path(R.home("bin"), "Rscript")

# names that are prefixes of other names (an unanchored filter would leak across shards), and a name with a regex
# metacharacter
NAMES = c("call-scn", "caller", "caller-core", "cli", "robust-cli-io", "medicc2", "medicc2-cells", "window-gain",
          "window-gain-tier2", "a.b", "axb")

# a directory with tests/testthat/test-<name>.R for each name (plus a helper, not a test file) and, when `times` is
# given (named seconds), tests/test-times.tsv
make_dir = function(names = NAMES, times = setNames(seq_along(names) * 60, names)) {
  d = tempfile("shardtest")
  td = file.path(d, "tests", "testthat")
  dir.create(td, recursive = TRUE)
  for (n in names) writeLines("test_that(\"x\", expect_true(TRUE))", file.path(td, paste0("test-", n, ".R")))
  writeLines("x = 1", file.path(td, "helper-x.R"))
  if (!is.null(times))
    write.table(data.frame(test_file = names(times), seconds = sprintf("%.1f", times)), file.path(d, "tests", "test-times.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
  d
}
run = function(d, ...) {
  old = setwd(d)
  on.exit(setwd(old))
  err = tempfile()
  out = suppressWarnings(system2(rscript, c(shQuote(sharder), shQuote(c(...))), stdout = TRUE, stderr = err))
  st = attr(out, "status")
  list(out = out, err = readLines(err), status = if (is.null(st)) 0L else st)
}
# the shards of the one JSON line, parsed without a JSON package (the format is fixed)
parse_shards = function(json) {
  expect_length(json, 1)
  re = "\\{\"name\": \"([^\"]*)\", \"filter\": \"((?:[^\"\\\\]|\\\\.)*)\", \"files\": \"([^\"]*)\", \"est_min\": ([0-9.]+)\\}"
  m = regmatches(json, gregexpr(re, json, perl = TRUE))[[1]]
  # nothing else in the line than the objects
  expect_identical(json, paste0("[", paste(m, collapse = ", "), "]"))
  lapply(regmatches(m, regexec(re, m, perl = TRUE)), function(x) {
    list(name = x[2], filter = gsub("\\\\(.)", "\\1", x[3], perl = TRUE), files = strsplit(x[4], " ", fixed = TRUE)[[1]],
         est_min = as.numeric(x[5]))
  })
}
shards_of = function(d, ...) {
  r = run(d, ...)
  expect_identical(r$status, 0L)
  parse_shards(r$out)
}
# every selected name is in exactly one shard, whose filter (testthat semantics: grepl on the name) matches exactly
# that shard's files among all the names
expect_partition = function(shards, selected, names = NAMES) {
  files = unlist(lapply(shards, `[[`, "files"))
  expect_setequal(files, selected)
  expect_false(anyDuplicated(files) > 0)
  for (s in shards) expect_setequal(names[grepl(s$filter, names)], s$files)
}

test_that("ALL puts every test file in exactly one shard, and each filter runs exactly its shard's files", {
  d = make_dir()
  sh = shards_of(d, "ALL", "--check")
  expect_partition(sh, NAMES)
  # 66 min in all, target 10 min: 7 shards
  expect_length(sh, 7)
})

test_that("a regex selection is sharded with testthat's semantics; prefix names do not leak into other shards", {
  d = make_dir()
  sel = "^(caller|cli|medicc2|window-gain)$"
  sh = shards_of(d, sel, "--target-min", "0.01")  # one shard per file
  expect_length(sh, 4)
  expect_partition(sh, c("caller", "cli", "medicc2", "window-gain"))
  # unanchored, the selection would also match the longer names; the shard filters must not
  expect_true(all(c("caller-core", "robust-cli-io", "medicc2-cells", "window-gain-tier2") %in% NAMES[grepl("caller|cli|medicc2|window-gain", NAMES)]))
  # every file in its own shard: each filter matches its one file only
  sh = shards_of(d, "ALL", "--target-min", "0.01", "--max-shards", "100")
  expect_length(sh, length(NAMES))
  expect_partition(sh, NAMES)
  # an unanchored regex selection selects what testthat would run
  expect_partition(shards_of(d, "cli"), c("cli", "robust-cli-io"))
})

test_that("regex metacharacters in names are escaped (a.b does not run axb)", {
  d = make_dir()
  sh = shards_of(d, "^(a\\.b)$")
  expect_length(sh, 1)
  expect_identical(sh[[1]]$filter, "^(a\\.b)$")
  expect_identical(sh[[1]]$files, "a.b")
  expect_false(grepl(sh[[1]]$filter, "axb"))
  r = run(d, "^(a\\.b)$")
  expect_true(grepl("\"filter\": \"^(a\\\\.b)$\"", r$out, fixed = TRUE))  # the backslash is escaped in the JSON
})

test_that("NONE, or a selection that matches no test file, gives []", {
  d = make_dir()
  expect_identical(run(d, "NONE")$out, "[]")
  r = run(d, "^(no-such-file)$")
  expect_identical(r$out, "[]")
  expect_identical(r$status, 0L)
  expect_true(any(grepl("matches no test file", r$err, fixed = TRUE)))
})

test_that("files missing from the times table are estimated at its median, and the summary says so", {
  times = c(a = 60, b = 120, c = 600)  # median 120 s
  d = make_dir(c("a", "b", "c", "new"), times = times)
  sfile = tempfile(fileext = ".md")
  r = run(d, "ALL", "--target-min", "0.01", "--summary", sfile)
  sh = parse_shards(r$out)
  est = setNames(vapply(sh, `[[`, numeric(1), "est_min"), vapply(sh, function(s) s$files, ""))
  expect_equal(est[c("a", "b", "c", "new")], c(a = 1, b = 2, c = 10, new = 2))
  expect_true(any(grepl("new", r$err) & grepl("median", r$err)))
  s = readLines(sfile)
  expect_true(any(grepl("estimated at the median (120.0 s): `new`", s, fixed = TRUE)))
  expect_true(any(grepl("| 1-c | c | 10.0 |", s, fixed = TRUE)))
  # no times table at all: every file still runs
  d2 = make_dir(c("a", "b"), times = NULL)
  expect_partition(shards_of(d2, "ALL"), c("a", "b"), c("a", "b"))
})

test_that("the number of shards follows the target, at most --max-shards and the number of files, at least one", {
  d = make_dir()  # 66 min in all
  expect_length(shards_of(d, "ALL", "--target-min", "1000"), 1)
  expect_length(shards_of(d, "ALL", "--target-min", "20"), 4)
  expect_length(shards_of(d, "ALL", "--target-min", "0.01"), 10)  # default --max-shards
  expect_length(shards_of(d, "ALL", "--max-shards", "2"), 2)
  expect_length(shards_of(d, "ALL", "--max-shards", "1"), 1)
  expect_length(shards_of(d, "^(cli|caller)$", "--target-min", "0.01"), 2)  # no more shards than files
})

test_that("packing is longest first onto the lightest shard, ties to the lower index; names are index and slowest file", {
  d = make_dir(c("a", "b", "c", "d"), times = c(a = 600, b = 300, c = 300, d = 200))  # 23.3 min: 3 shards
  sh = shards_of(d, "ALL")
  expect_identical(vapply(sh, `[[`, "", "name"), c("1-a", "2-b", "3-c"))
  expect_identical(lapply(sh, `[[`, "files"), list("a", c("b", "d"), "c"))
  expect_identical(vapply(sh, `[[`, numeric(1), "est_min"), c(10, 8.3, 5))
  expect_identical(vapply(sh, `[[`, "", "filter"), c("^(a)$", "^(b|d)$", "^(c)$"))
  # the same input gives the same output
  expect_identical(run(d, "ALL")$out, run(d, "ALL")$out)
})

test_that("the JSON parses as an array of shard objects", {
  skip_if_not_installed("jsonlite")
  d = make_dir()
  r = run(d, "ALL")
  j = jsonlite::fromJSON(r$out, simplifyVector = FALSE)
  expect_length(j, 7)
  expect_identical(names(j[[1]]), c("name", "filter", "files", "est_min"))
  expect_true(is.numeric(j[[1]]$est_min))
  expect_identical(j, lapply(parse_shards(r$out), function(s) list(name = s$name, filter = s$filter,
                                                                     files = paste(s$files, collapse = " "),
                                                                     est_min = s$est_min)))
  expect_identical(jsonlite::fromJSON(run(d, "NONE")$out, simplifyVector = FALSE), list())
  r = run(d, "^(a\\.b)$")
  expect_identical(jsonlite::fromJSON(r$out)$filter, "^(a\\.b)$")
})

test_that("errors exit non-zero and print nothing on stdout (never [])", {
  d = make_dir()
  for (args in list(character(), c("ALL", "NONE"), c("ALL", "--bogus"), c("ALL", "--target-min", "0"),
                    c("ALL", "--max-shards", "x"), c("ALL", "--times"), "^(unclosed")) {
    r = do.call(run, c(list(d), as.list(args)))
    expect_false(r$status == 0L, label = paste(args, collapse = " "))
    expect_length(r$out, 0)
  }
  bad = tempfile("noshardtests")
  dir.create(bad)
  r = run(bad, "ALL")
  expect_false(r$status == 0L)
  expect_length(r$out, 0)
})
