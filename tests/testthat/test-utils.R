# test-utils.R: small helpers of R/utils.R that no topical file covers: bins overlapping regions and the sparse
# matrix coercion.

test_that("region_bins: bins overlapping each region (half-open), an open end runs to the chromosome end", {
  b = make_bins(c(chr1 = 1e6, chr2 = 250001), 1e5)
  r = data.table(chrom = c("chr1", "chr1", "chr2", "chr3", "chr1"), start = c(150000, 200000, 200000, 0, 999999),
                 end = c(350000, 300000, NA, NA, 1e6))
  rb = region_bins(b, r)
  expect_type(rb, "list")
  expect_length(rb, nrow(r))
  expect_identical(rb[[1]], 2:4)               # 150-350 kb overlaps [100k, 200k), [200k, 300k), [300k, 400k)
  expect_identical(rb[[2]], 3L)                # a region equal to one bin: that bin only (half-open ends)
  expect_identical(rb[[3]], 13L)               # chr2 from 200 kb to the end: the truncated last bin
  expect_identical(rb[[4]], integer())         # a chromosome without bins
  expect_identical(rb[[5]], 10L)
  # parse_region() output, as the simulator passes it
  expect_identical(region_bins(b, parse_region(c("chr2", "chr1:0-100000"))), list(11:13, 1L))
  expect_identical(region_bins(b, r[0]), list())
})

test_that("as_dgc: dense, logical, integer, diagonal and triplet input become a dgCMatrix with the same values and names", {
  x = matrix(c(1, 0, 2, 0, 0, 3), 2, dimnames = list(c("b1", "b2"), c("c1", "c2", "c3")))
  m = as_dgc(x)
  expect_s4_class(m, "dgCMatrix")
  expect_equal(as.matrix(m), x)
  expect_identical(dimnames(m), dimnames(x))
  expect_identical(as_dgc(m), m)                                            # a dgCMatrix is returned as it is
  ins = list(int = matrix(0:5, 2), lgl = matrix(c(TRUE, FALSE, TRUE, TRUE), 2), diag = diag(3), sym = matrix(c(2, 1, 1, 2), 2),
             ddi = Matrix::Diagonal(3), tri = as(Matrix::Matrix(matrix(c(1, 0, 2, 0), 2), sparse = TRUE), "TsparseMatrix"),
             zero = matrix(0, 2, 3))
  for (k in names(ins)) {
    m = as_dgc(ins[[k]])
    expect_s4_class(m, "dgCMatrix")
    expect_equal(as.matrix(m), matrix(as.numeric(as.matrix(ins[[k]])), nrow(ins[[k]])), ignore_attr = TRUE, info = k)
  }
  expect_identical(dim(as_dgc(matrix(0, 0, 3))), c(0L, 3L))
})
