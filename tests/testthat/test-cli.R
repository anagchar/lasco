# test-cli.R: the helpers of the command-line scripts (R/cli.R): the timestamped log, the TSV writer, the sample's
# event regions and arm regions from annotated bins. The scripts themselves: test-call-scn-*.R, test-plot-cells.R,
# test-robust-cli-io.R.

test_that("cli_log: one message, the HH:MM:SS time then the pasted arguments", {
  expect_message(cli_log("wrote ", 3, " files"), "^[0-9]{2}:[0-9]{2}:[0-9]{2} wrote 3 files\n$")
  expect_silent(suppressMessages(cli_log("x")))
  expect_null(suppressMessages(cli_log("x")))
})

test_that("cli_write: creates the output directory, writes a TSV, logs the row count and returns the path invisibly", {
  out = file.path(tempdir(), "cli_write_test", "nested")
  unlink(dirname(out), recursive = TRUE)
  d = data.table(cell = c("a", "b", "c"), n = c(1L, 2L, 3L), f = c(0.5, NA, 1))
  expect_message(p <- cli_write(d, out, "t.tsv"), "wrote .*t\\.tsv \\(3 rows\\)")
  expect_identical(p, file.path(out, "t.tsv"))
  expect_invisible(suppressMessages(cli_write(d, out, "t.tsv")))
  expect_identical(readLines(p)[1], "cell\tn\tf")
  expect_equal(fread(p), d)
  # an existing file is replaced
  suppressMessages(cli_write(d[1], out, "t.tsv"))
  expect_equal(nrow(fread(p)), 1L)
})

test_that("cli_events: the sample's events as regions named by event; open ends closed by the chromosome sizes", {
  s = list(name = "s1", events = list(g20 = "chr20:28000000-", c5 = "chr5", d1 = "chr1:1000-2000"))
  sizes = c(chr1 = 248956422, chr5 = 181538259, chr20 = 64444167)
  ev = cli_events(s, sizes)
  expect_identical(names(ev), c("region", "chrom", "start", "end", "event"))
  expect_identical(ev$event, c("g20", "c5", "d1"))
  expect_identical(ev$region, unname(unlist(s$events)))
  expect_identical(ev$chrom, c("chr20", "chr5", "chr1"))
  expect_equal(ev$start, c(28e6, 0, 1000))
  expect_equal(ev$end, c(64444167, 181538259, 2000))
  # without sizes an open end stays NA (= to the chromosome end)
  expect_equal(cli_events(s)$end, c(NA, NA, 2000))
  # no events: NULL
  expect_null(cli_events(list(name = "s1")))
  expect_null(cli_events(list(name = "s1", events = list())))
  # from a sample yaml through cli_sample()
  f = tempfile(fileext = ".yaml")
  writeLines(c("samples:", "  s1:", "    sex: female", "    events:", "      g20: \"chr20:28000000-\"", "      c5: chr5"), f)
  ev2 = cli_events(cli_sample(read_config(f), "s1"), sizes)
  expect_identical(ev2$event, c("g20", "c5"))
  expect_equal(ev2$end, c(64444167, 181538259))
})

test_that("cli_events: scientific coordinates read as the number; a malformed event region stops naming it", {
  expect_equal(cli_events(list(name = "s1", events = list(g20 = "chr20:28e6-", d1 = "chr1:1,000-2e3")))[, .(start, end)],
               data.table(start = c(28e6, 1000), end = c(NA, 2000)))
  expect_error(cli_events(list(name = "s1", events = list(g20 = "chr20:28Mb-"))), "cannot read region 'chr20:28Mb-'", fixed = TRUE)
  # --events strings of call_scn.R: parse_event_arg() splits them, parse_region() checks them (the script fails on it)
  ev = parse_event_arg("g=chr20:28e6-;chr1:5Mb-")
  expect_identical(unname(ev), c("chr20:28e6-", "chr1:5Mb-"))
  expect_error(parse_region(ev), "cannot read region 'chr1:5Mb-'", fixed = TRUE)
})

test_that("arm_regions: one region per p / q arm from annotated bins; centromeric and unannotated bins left out", {
  cen = data.table(chr = c("chr1", "chr2"), start = 1, cen.left.base = c(4e5, 2e5), cen.right.base = c(6e5, 3e5), end = c(1e6, 5e5))
  b = annotate_arms(make_bins(c(chr1 = 1e6, chr2 = 5e5, chr3 = 3e5), 1e5), cen, pad = 0)
  a = arm_regions(b)
  expect_identical(names(a), c("region", "chrom", "start", "end", "name"))
  expect_identical(a$name, c("chr1p", "chr1q", "chr2p", "chr2q"))         # chr3 has no centromere row: no arms
  expect_identical(a$chrom, c("chr1", "chr1", "chr2", "chr2"))
  expect_equal(a$start, c(0, 6e5, 0, 3e5))                                # the "cen" bins between the arms are left out
  expect_equal(a$end, c(4e5, 1e6, 2e5, 5e5))
  # double bin coordinates: `region` without scientific notation, and it parses back
  expect_identical(a$region, c("chr1:0-400000", "chr1:600000-1000000", "chr2:0-200000", "chr2:300000-500000"))
  expect_equal(parse_region(a$region)[, .(chrom, start, end)], a[, .(chrom, start, end)])
  cen2 = data.table(chr = "chr1", start = 1, cen.left.base = 1.22e8, cen.right.base = 1.25e8, end = 2.5e8)
  a2 = arm_regions(annotate_arms(make_bins(c(chr1 = 2.5e8), 1e6), cen2, pad = 0))
  expect_identical(a2$region, c("chr1:0-122000000", "chr1:125000000-250000000"))
  expect_equal(parse_region(a2$region)[, .(chrom, start, end)], a2[, .(chrom, start, end)])
  # integer bin coordinates: `region` is chrom:start-end and parses back
  bi = copy(b)[, `:=`(start = as.integer(start), end = as.integer(end))]
  ai = arm_regions(bi)
  expect_identical(ai$region, c("chr1:0-400000", "chr1:600000-1000000", "chr2:0-200000", "chr2:300000-500000"))
  expect_equal(parse_region(ai$region)[, .(chrom, start, end)], ai[, .(chrom, start = as.numeric(start), end = as.numeric(end))])
})
