# test-bins.R: bin construction, lookup, windows, arm annotation.
test_that("make_bins and locate_bins agree", {
  b = make_bins(c(chr1 = 1e6, chr2 = 250001), 1e5)
  expect_equal(nrow(b), 10 + 3)
  expect_equal(b$end[13], 250001)
  idx = locate_bins(b, c("chr1", "chr2", "chr2", "chr3"), c(0, 99999, 250000, 5))
  expect_equal(idx, c(1L, 11L, 13L, NA))
})

test_that("window ids and window tables cover the bins", {
  scn = sim_flat$scn
  ids = window_ids(scn$bins, 1e6)
  wt = window_table(scn$bins, ids)
  expect_equal(sum(wt$n_bins), nrow(scn$bins))
  expect_true(all(wt$n_bins <= 10))
  expect_equal(unique(window_ids(scn$bins, "chrom")), unique(scn$bins$chrom))
})

test_that("arms are annotated", {
  b = make_bins(c(chr1 = 1e6), 1e5)
  cen = data.table::data.table(chr = "chr1", start = 1, cen.left.base = 400000, cen.right.base = 600000, end = 1e6)
  a = annotate_arms(b, cen, pad = 0)
  expect_equal(a$arm, c(rep("p", 4), "cen", "cen", rep("q", 4)))
  expect_true(all(a$is_centromere[5:6]))
  expect_identical(names(cen)[1], "chr")              # the input table is not modified
  # Battenberg names chrX chr23: chrX bins get arms and centromere flags
  bx = make_bins(c(chrX = 1e6), 1e5)
  ax = annotate_arms(bx, data.table::data.table(chr = "chr23", start = 1, cen.left.base = 400000,
                                                cen.right.base = 600000, end = 1e6), pad = 0)
  expect_equal(ax$arm, a$arm)
  expect_true(all(ax$is_centromere[5:6]))
  # the bundled hg38 table flags the chrX centromere
  ah = annotate_arms(make_bins(c(chrX = 156040895), 1e6))
  expect_true(any(ah$is_centromere) && !anyNA(ah$arm))
})

test_that("read_chrom_sizes: kept chromosomes in natural order, named sizes; the .fai suffix is optional", {
  fai = file.path(tempdir(), "rcs_genome.fa.fai")
  writeLines(c("chr10\t100\t6\t60\t61", "chr2\t200\t200\t60\t61", "chrX\t300\t400\t60\t61", "chr1\t400\t700\t60\t61",
               "chrUn_KI270302v1\t5\t1200\t60\t61", "chrM\t16\t1300\t60\t61"), fai)
  cs = read_chrom_sizes(fai)
  expect_identical(cs, c(chr1 = 400, chr2 = 200, chr10 = 100, chrX = 300))
  expect_type(cs, "double")
  expect_identical(read_chrom_sizes(sub("\\.fai$", "", fai)), cs)        # the FASTA path: .fai appended
  expect_identical(read_chrom_sizes(fai, chroms = c("chrM", "chr2")), c(chr2 = 200, chrM = 16))
  expect_length(read_chrom_sizes(fai, chroms = "chr3"), 0)
  # the sizes tile into bins with make_bins
  expect_equal(nrow(make_bins(cs, 100)), 4 + 2 + 1 + 3)
})

test_that("hg38_centromeres: the bundled Battenberg table (chr1-22 and chrX as chr23), the default of annotate_arms", {
  f = hg38_centromeres()
  expect_true(file.exists(f))
  ce = data.table::fread(f)
  expect_identical(names(ce), c("chr", "start", "cen.left.base", "cen.right.base", "end"))
  expect_identical(ce$chr, paste0("chr", 1:23))
  expect_true(all(ce$start < ce$cen.left.base & ce$cen.left.base < ce$cen.right.base & ce$cen.right.base < ce$end))
  expect_identical(ce[chr == "chr1", end], 248956422L)                  # hg38 chr1 length
  # annotate_arms() uses it by default: the chr1 centromere sits at 122.0-125.2 Mb
  b = annotate_arms(make_bins(c(chr1 = 248956422), 1e6), pad = 0)
  expect_identical(b[end <= 122026460, unique(arm)], "p")
  expect_identical(b[start >= 125184587, unique(arm)], "q")
  expect_identical(annotate_arms(make_bins(c(chr1 = 248956422), 1e6), f), annotate_arms(make_bins(c(chr1 = 248956422), 1e6)))
})
