# build_test_map.R: which R functions each test file runs, from covr line coverage.
# Run from the repository root (needs covr and testthat, and the package's dependencies):
#   Rscript tools/build_test_map.R                             every test file, one after the other, then --merge
#   Rscript tools/build_test_map.R --list                      the test file names (testthat filter names), one per line
#   Rscript tools/build_test_map.R --files a,b --out-dir DIR   coverage of test files a and b into DIR
#   Rscript tools/build_test_map.R --shard K/N --out-dir DIR   the same for every N-th test file, starting at the K-th
#   Rscript tools/build_test_map.R --merge DIR                 combine the shard outputs in DIR into the three tables
# Outputs of --merge (sorted, so a rebuild on the same code gives the same files):
#   tests/test-map.tsv           r_file, function, test_file: the test file runs at least one line of the function. A
#                                function that no test file runs has one row with an empty test_file (so the selector
#                                can tell "not tested" from "added after the map was built").
#   tests/coverage-summary.tsv   r_file, lines, covered, percent: line coverage of the whole suite, plus a TOTAL row.
#   tests/test-times.tsv         test_file, seconds: run time of each test file under covr (the `seconds` of the
#                                *.status.tsv shard files, rounded to 0.1; a file keeps its old time unless the new
#                                one is more than 25 % off); tools/shard_tests.R packs the `r-tests`
#                                shards with it (covr makes the files slower, but alike, so the balance holds).
# Each test file runs on its own instrumented install (covr::package_coverage), so the simulations the helpers cache
# count towards every test file that uses them. Functions are top-level: a function defined inside another one counts
# as its enclosing function. The tests run with NOT_CRAN=true and LASCO_TEST_CLI=true, one process per file (no
# testthat parallel workers); the command-line tests call inst/scripts/*.R through Rscript, and covr records those
# subprocesses too, as long as they load the instrumented package. tools/select_tests.R reads the map.

args = commandArgs(trailingOnly = TRUE)
opt = function(name, default = NULL) {
  i = match(name, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop(name, " needs a value")
  args[i + 1]
}

test_dir_src = "tests/testthat"
if (!file.exists("DESCRIPTION") || !dir.exists(test_dir_src)) stop("run from the package root")
pkg = read.dcf("DESCRIPTION", fields = "Package")[1, 1]
all_tests = sort(sub("^test-(.*)\\.R$", "\\1", list.files(test_dir_src, pattern = "^test-.*\\.R$")), method = "radix")

# ---- one test file under covr -------------------------------------------------------------------------------------------

# line-level coverage of one test file: r_file, line, function, hit (0/1); and the test counts
cover_one = function(name, out_dir) {
  status_file = file.path(out_dir, paste0(name, ".status.tsv"))
  code = sprintf(paste0(
    "res = as.data.frame(testthat::test_dir(%s, filter = %s, package = %s, load_package = 'installed', ",
    "stop_on_failure = FALSE, stop_on_warning = FALSE, reporter = 'summary'));\n",
    "st = data.frame(test_file = %s, tests = nrow(res), failed = sum(res$failed > 0), errors = sum(res$error), ",
    "skipped = sum(res$skipped), seconds = round(sum(res$real), 1));\n",
    "write.table(st, %s, sep = '\\t', quote = FALSE, row.names = FALSE)"),
    deparse(normalizePath(test_dir_src)), deparse(paste0("^", name, "$")), deparse(pkg), deparse(name),
    deparse(normalizePath(status_file, mustWork = FALSE)))
  t0 = Sys.time()
  cov = covr::package_coverage(".", type = "none", code = code, quiet = TRUE)
  message(sprintf("%s: %.1f min", name, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (!file.exists(status_file)) stop("test file ", name, " wrote no status (the test run failed)")
  d = covr::tally_coverage(cov, by = "line")
  d = data.frame(r_file = d$filename, line = d$line, `function` = d$functions, hit = as.integer(d$value > 0),
                 check.names = FALSE)
  d = d[order(d$r_file, d$line, d[["function"]], method = "radix"), ]
  write.table(d, file.path(out_dir, paste0(name, ".lines.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}

run_files = function(names, out_dir) {
  bad = setdiff(names, all_tests)
  if (length(bad)) stop("no test file: ", paste(bad, collapse = ", "))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  # inherited by the covr subprocess and the Rscript processes of the command-line tests
  Sys.setenv(NOT_CRAN = "true", LASCO_TEST_CLI = "true", TESTTHAT_PARALLEL = "false", OMP_NUM_THREADS = "1",
             OPENBLAS_NUM_THREADS = "1", R_DATATABLE_NUM_THREADS = "1")
  for (n in names) cover_one(n, out_dir)
}

# ---- merge ------------------------------------------------------------------------------------------------------------

read_tsv = function(f) read.delim(f, colClasses = "character", check.names = FALSE, na.strings = character())

merge_dir = function(dir) {
  have = sub("\\.lines\\.tsv$", "", list.files(dir, pattern = "\\.lines\\.tsv$"))
  miss = setdiff(all_tests, have)
  if (length(miss)) stop("no coverage for test file(s): ", paste(miss, collapse = ", "))
  extra = setdiff(have, all_tests)
  if (length(extra)) message("ignored (no such test file now): ", paste(extra, collapse = ", "))
  st = do.call(rbind, lapply(file.path(dir, paste0(all_tests, ".status.tsv")), read_tsv))
  bad = st[as.integer(st$failed) > 0 | as.integer(st$errors) > 0, ]
  if (nrow(bad)) stop("test file(s) with failures or errors: ", paste(bad$test_file, collapse = ", "))

  lines = do.call(rbind, lapply(all_tests, function(n) {
    d = read_tsv(file.path(dir, paste0(n, ".lines.tsv")))
    d$test_file = n
    d
  }))
  lines$line = as.integer(lines$line)
  lines$hit = as.integer(lines$hit)

  # map: every (file, function) a test file runs; functions no test file runs get one row with an empty test_file
  hit = unique(lines[lines$hit > 0, c("r_file", "function", "test_file")])
  fns = unique(lines[, c("r_file", "function")])
  untested = fns[!paste(fns$r_file, fns[["function"]]) %in% paste(hit$r_file, hit[["function"]]), ]
  if (nrow(untested)) untested$test_file = ""
  map = rbind(hit, untested)
  map = map[order(map$r_file, map[["function"]], map$test_file, method = "radix"), ]
  write.table(map, "tests/test-map.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

  # whole-suite line coverage: a line counts as covered when any test file runs it
  per_line = aggregate(hit ~ r_file + line, data = lines, FUN = max)
  summ = aggregate(hit ~ r_file, data = per_line, FUN = function(h) c(lines = length(h), covered = sum(h)))
  summ = data.frame(r_file = summ$r_file, lines = summ$hit[, "lines"], covered = summ$hit[, "covered"])
  summ = summ[order(summ$r_file, method = "radix"), ]
  summ = rbind(summ, data.frame(r_file = "TOTAL", lines = sum(summ$lines), covered = sum(summ$covered)))
  summ$percent = sprintf("%.1f", 100 * summ$covered / summ$lines)
  write.table(summ, "tests/coverage-summary.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

  # run time of each test file (read by tools/shard_tests.R)
  # a file keeps its old time unless the new one differs by more than 25 % (run time noise alone would otherwise change
  # the table, and open the weekly pull request, every week)
  new_s = round(as.numeric(st$seconds), 1)
  times_file = "tests/test-times.tsv"
  if (file.exists(times_file)) {
    old = read.delim(times_file, colClasses = c("character", "numeric"))
    old_s = old$seconds[match(st$test_file, old$test_file)]
    keep = !is.na(old_s) & abs(new_s - old_s) <= 0.25 * pmax(old_s, 1)
    new_s[keep] = old_s[keep]
  }
  times = data.frame(test_file = st$test_file, seconds = sprintf("%.1f", new_s))
  times = times[order(times$test_file, method = "radix"), ]
  write.table(times, "tests/test-times.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

  message(sprintf("tests/test-map.tsv: %d rows, %d functions (%d run by no test file), %d test files",
                  nrow(map), nrow(fns), nrow(untested), length(all_tests)))
  message(sprintf("tests/coverage-summary.tsv: %s %% of %d lines", summ$percent[nrow(summ)], summ$lines[nrow(summ)]))
  message(sprintf("tests/test-times.tsv: %d test files, %.1f min in all", nrow(times), sum(as.numeric(times$seconds)) / 60))
}

# ---- main ---------------------------------------------------------------------------------------------------------------

if ("--list" %in% args) {
  writeLines(all_tests)
} else if (!is.null(opt("--merge"))) {
  merge_dir(opt("--merge"))
} else if (!is.null(opt("--files")) || !is.null(opt("--shard"))) {
  out_dir = opt("--out-dir")
  if (is.null(out_dir)) stop("--files / --shard need --out-dir")
  if (!is.null(opt("--files"))) {
    names = strsplit(opt("--files"), ",", fixed = TRUE)[[1]]
  } else {
    kn = as.integer(strsplit(opt("--shard"), "/", fixed = TRUE)[[1]])
    if (length(kn) != 2 || anyNA(kn) || kn[1] < 1 || kn[1] > kn[2]) stop("--shard takes K/N with 1 <= K <= N")
    names = all_tests[seq(kn[1], length(all_tests), by = kn[2])]
  }
  run_files(names, out_dir)
} else if (!length(args)) {
  out_dir = file.path(tempdir(), "test-map")
  run_files(all_tests, out_dir)
  merge_dir(out_dir)
} else {
  stop("unknown arguments; see the comments at the top of tools/build_test_map.R")
}
