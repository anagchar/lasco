# test-io.R: h5ad / fragments / config round trips and tolerance to missing layers.
test_that("bins h5ad round trip is exact and tolerates missing layers", {
  dir = file.path(tempdir(), "sim_io")
  paths = write_sim_dataset(sim_small, dir)
  scn2 = read_bins_h5ad(paths$bins)
  expect_equal(as.matrix(scn2$counts), as.matrix(sim_small$scn$counts), ignore_attr = TRUE)
  expect_equal(as.matrix(scn2$layers$hapA), as.matrix(sim_small$scn$layers$hapA), ignore_attr = TRUE)
  expect_equal(as.matrix(scn2$layers$span), as.matrix(sim_small$scn$layers$span), ignore_attr = TRUE)
  expect_equal(scn2$obsm$fraglen_hist, sim_small$scn$obsm$fraglen_hist, ignore_attr = TRUE)
  expect_identical(scn2$cells$cell, sim_small$scn$cells$cell)
  expect_identical(scn2$bins$chrom, sim_small$scn$bins$chrom)
  expect_equal(scn2$bins$start, sim_small$scn$bins$start)
  expect_true(is.logical(scn2$bins$is_centromere))
  # the caller's sample reader: same counts and cells, the fragments path and the cells_qc.tsv columns
  scn3 = lasco:::read_sample_depth(dir, layers = "span")
  expect_equal(as.matrix(scn3$counts), as.matrix(sim_small$scn$counts), ignore_attr = TRUE)
  expect_identical(scn3$cells$cell, sim_small$scn$cells$cell)
  expect_setequal(names(scn3$layers), "span")
  expect_identical(scn3$fragments, paths$fragments)
  expect_true(all(setdiff(names(sim_small$scn$cells), "cell") %in% names(scn3$cells)))
  # subset of layers written; asking for an absent layer is tolerated
  f2 = file.path(dir, "partial.h5ad")
  write_bins_h5ad(sim_small$scn, f2, layers = c("span", "frag_long"))
  expect_message(s3 <- read_bins_h5ad(f2, layers = c("span", "hapA")), "not in file")
  expect_setequal(names(s3$layers), "span")
  expect_null(s3$layers$hapA)
})

test_that("fragments are written with tabix and read by region", {
  skip_if_not_installed("Rsamtools")
  dir = file.path(tempdir(), "sim_io")
  if (!file.exists(file.path(dir, "fragments.tsv.gz"))) write_sim_dataset(sim_small, dir)
  fr = read_fragments(file.path(dir, "fragments.tsv.gz"), regions = parse_region("chr21:0-2000000"))
  expect_true(all(fr$chrom == "chr21"))
  expect_true(all(fr$start < 2e6))
  expect_true(all(fr$hap %in% c("U", "A", "B", "N")))
  all_fr = read_fragments(file.path(dir, "fragments.tsv.gz"))
  expect_equal(nrow(all_fr), nrow(sim_small$fragments))
  expect_true(all(c("len", "nsnp", "ps") %in% names(all_fr)))
})

test_that("read_fragments with tabix: each fragment once, as without the index; absent contigs give no rows", {
  skip_if_not_installed("Rsamtools")
  dir = file.path(tempdir(), "sim_io")
  if (!file.exists(file.path(dir, "fragments.tsv.gz"))) write_sim_dataset(sim_small, dir)
  f = file.path(dir, "fragments.tsv.gz")
  f2 = file.path(tempdir(), "frag_noindex.tsv.gz")             # the same file without its index: the fallback reader
  file.copy(f, f2, overwrite = TRUE)
  key = function(x) x[order(chrom, start, end, cell)]
  # adjacent and disjoint ranges: fragments spanning a boundary once
  rg = parse_region(c("chr21:0-1000000", "chr21:1000000-2000000", "chr21:2000500-3000000", "chr21:5000000-6000000"))
  a = read_fragments(f, regions = rg)
  b = read_fragments(f2, regions = rg)
  expect_gt(nrow(a), 0)
  expect_equal(key(a), key(b), ignore_attr = TRUE)
  # a contig absent from the index: no rows (also next to a present one)
  expect_equal(nrow(read_fragments(f, regions = parse_region("chrNOPE"))), 0)
  one = read_fragments(f, regions = parse_region("chr21:0-1000000"))
  expect_equal(read_fragments(f, regions = rbind(parse_region("chrNOPE"), parse_region("chr21:0-1000000"))), one)
  expect_equal(key(one), key(read_fragments(f2, regions = parse_region("chr21:0-1000000"))), ignore_attr = TRUE)
})

test_that("h5_read_df: anndata boolean columns come back logical, nullable arrays as plain vectors", {
  # the HDF5 structures anndata writes for an obs table: a bool column is an enum {FALSE, TRUE} dataset, a nullable
  # boolean / integer column a group with `values` and an enum `mask` (encoding-type nullable-boolean / -integer)
  f = tempfile(fileext = ".h5")
  rhdf5::h5createFile(f)
  rhdf5::h5createGroup(f, "obs")
  rhdf5::h5createGroup(f, "obs/nbool")
  rhdf5::h5createGroup(f, "obs/nint")
  rhdf5::h5write(c("a", "b", "c"), f, "obs/cell")
  rhdf5::h5write(c("x", "TRUE", "y"), f, "obs/label")
  rhdf5::h5write(c(1.5, 2, 3), f, "obs/num")
  rhdf5::h5write(c(1L, 0L, 3L), f, "obs/nint/values")
  fid = rhdf5::H5Fopen(f)
  wenum = function(path, v) {
    tid = rhdf5::H5Tenum_create(dtype_id = "H5T_NATIVE_INT")
    rhdf5::H5Tenum_insert(tid, name = "FALSE", value = 0L)
    rhdf5::H5Tenum_insert(tid, name = "TRUE", value = 1L)
    sid = rhdf5::H5Screate_simple(length(v))
    did = rhdf5::H5Dcreate(fid, path, tid, sid)
    rhdf5::H5Dwrite(did, as.integer(v), h5type = tid)
    rhdf5::H5Dclose(did)
    rhdf5::H5Sclose(sid)
  }
  wenum("obs/flat", c(TRUE, FALSE, TRUE))
  wenum("obs/nbool/values", c(TRUE, TRUE, FALSE))
  wenum("obs/nbool/mask", c(FALSE, TRUE, FALSE))
  wenum("obs/nint/mask", c(FALSE, TRUE, FALSE))
  g = rhdf5::H5Gopen(fid, "obs/nbool")
  rhdf5::h5writeAttribute("nullable-boolean", g, "encoding-type")
  rhdf5::H5Gclose(g)
  g = rhdf5::H5Gopen(fid, "obs/nint")
  rhdf5::h5writeAttribute("nullable-integer", g, "encoding-type")
  rhdf5::H5Gclose(g)
  g = rhdf5::H5Gopen(fid, "obs")
  rhdf5::h5writeAttribute("cell", g, "_index")
  rhdf5::H5Gclose(g)
  rhdf5::H5Fclose(fid)
  expect_s3_class(rhdf5::h5read(f, "obs/flat"), "factor")      # what rhdf5 gives for the enum
  df = lasco:::h5_read_df(f, "obs")
  expect_identical(df$flat, c(TRUE, FALSE, TRUE))
  expect_identical(df$nbool, c(TRUE, NA, FALSE))
  expect_null(dim(df$nint))
  expect_equal(df$nint, c(1, NA, 3))
  # string and numeric columns unchanged (a string column of "TRUE" stays a string)
  expect_identical(df$label, c("x", "TRUE", "y"))
  expect_identical(df$num, c(1.5, 2, 3))
  expect_identical(df$cell, c("a", "b", "c"))
})

test_that("the fallback yaml parser handles the config subset", {
  txt = c("# comment", "reference:", "  fasta: /a/b.fa", "outputs:", "  root: /x", "samples:", "  S1:",
          "    sex: male", "    chroms: [chr1, chrX]", "    events: {g20: \"chr20:28000000-\", c5: chr5}", "    n: 3")
  f = tempfile(fileext = ".yaml"); writeLines(txt, f)
  cfg = lasco:::parse_simple_yaml(readLines(f))
  expect_equal(cfg$reference$fasta, "/a/b.fa")
  expect_equal(cfg$samples$S1$sex, "male")
  expect_equal(unlist(cfg$samples$S1$chroms), c("chr1", "chrX"))
  expect_equal(cfg$samples$S1$events$g20, "chr20:28000000-")
  expect_equal(cfg$samples$S1$n, 3)
  if (requireNamespace("yaml", quietly = TRUE)) {
    ref = yaml::read_yaml(f)
    expect_false(is.null(cfg$samples$S1$events$c5))
    expect_equal(cfg$samples$S1$events$c5, ref$samples$S1$events$c5)
    # where the two parsers agree (yaml reads the key `n` as FALSE and a flow sequence as a vector)
    expect_equal(cfg$samples$S1$events, ref$samples$S1$events)
    expect_equal(cfg[c("reference", "outputs")], ref[c("reference", "outputs")])
    expect_equal(unlist(cfg$samples$S1$chroms), ref$samples$S1$chroms)
  }
})

# ---- audit fixes ------------------------------------------------------------------------------------------------

test_that("h5_read_df: a missing category (code -1) is NA in place; the values after it keep their category", {
  f = tempfile(fileext = ".h5")
  rhdf5::h5createFile(f)
  rhdf5::h5createGroup(f, "obs")
  rhdf5::h5createGroup(f, "obs/ct")
  rhdf5::h5write(c("c1", "c2", "c3", "c4"), f, "obs/cell")
  rhdf5::h5write(c(0L, -1L, 1L, 0L), f, "obs/ct/codes")
  rhdf5::h5write(c("a", "b"), f, "obs/ct/categories")
  fid = rhdf5::H5Fopen(f)
  g = rhdf5::H5Gopen(fid, "obs")
  rhdf5::h5writeAttribute("cell", g, "_index")
  rhdf5::H5Gclose(g)
  rhdf5::H5Fclose(fid)
  df = lasco:::h5_read_df(f, "obs")
  expect_identical(df$ct, c("a", NA, "b", "a"))
  expect_identical(df$cell, c("c1", "c2", "c3", "c4"))
})

test_that("cli_sample: without extract_dir and outputs.root the sample has no directory (NULL)", {
  cfg = list(samples = list(s1 = list(sex = "female")))
  expect_null(cli_sample(cfg, "s1")$dir)
  cfg$outputs = list(root = "out_root")
  expect_identical(cli_sample(cfg, "s1")$dir, file.path("out_root", "s1", "extract"))
  cfg$samples$s1$extract_dir = "ex"
  expect_identical(cli_sample(cfg, "s1")$dir, "ex")
  expect_error(cli_sample(cfg, "s2"), "sample not in config")
})

test_that("call_scn.R --config --sample without an extraction directory gives the usage message", {
  # the script loads the installed package: run it under R CMD check (or LASCO_TEST_CLI=true after an install)
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  script = system.file("scripts", "call_scn.R", package = "lasco")
  y = tempfile(fileext = ".yaml")
  writeLines(c("samples:", "  s1:", "    sex: female"), y)
  log = suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(script, "--config", y, "--sample", "s1"),
                                 stdout = TRUE, stderr = TRUE))
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("give --dir <extraction dir>", log, fixed = TRUE)))
  expect_false(any(grepl("missing value|argument is of length zero|invalid 'y' type", log)))
})

test_that("make_cell_meta: an existing qc_pass column is used as it is; qc_args are then not applied and warn", {
  qc = data.table(cell = c("AAAC", "AAAG", "AAAT"), n_clean = c(40000, 25000, 900), qc_pass = c(FALSE, TRUE, TRUE))
  expect_warning(make_cell_meta(qc, qc_args = list(min_frag = 10)), "qc_args")
  m = suppressWarnings(make_cell_meta(qc, qc_args = list(min_frag = 10)))
  expect_identical(m$qc_pass, c(FALSE, TRUE, TRUE))
  expect_no_warning(make_cell_meta(qc))
  expect_no_warning(make_cell_meta(qc[, !"qc_pass"], qc_args = list(min_frag = 30000)))
  expect_identical(make_cell_meta(qc[, !"qc_pass"], qc_args = list(min_frag = 30000))$qc_pass, c(TRUE, FALSE, FALSE))
})

test_that("subset_scn: integer and character selectors keep the requested order; duplicates and unknown cells stop", {
  m = matrix(as.numeric(1:12), 3, 4)
  s = new_scn(m, data.table(chrom = "chr1", start = c(0, 100, 200), end = c(100, 200, 300)), data.table(cell = c("a", "b", "c", "d")),
              obsm = list(e = matrix(1:8, 4, 2)))
  for (sel in list(c(3L, 1L), c(3, 1), c("c", "a"))) {
    x = subset_scn(s, cells = sel)
    expect_identical(x$cells$cell, c("c", "a"))
    expect_identical(as.matrix(x$counts), m[, c(3, 1)], ignore_attr = TRUE)
    expect_identical(x$obsm$e, matrix(1:8, 4, 2)[c(3, 1), ])
  }
  expect_identical(subset_scn(s, cells = c(TRUE, FALSE, TRUE, FALSE))$cells$cell, c("a", "c"))
  expect_identical(subset_scn(s, cells = -1)$cells$cell, c("b", "c", "d"))
  expect_identical(subset_scn(s)$cells$cell, c("a", "b", "c", "d"))
  expect_identical(subset_scn(s, cells = c(2, 1), bins = c(3, 1))$bins$start, c(200, 0))
  expect_error(subset_scn(s, cells = c(1, 1)), "duplicate")
  expect_error(subset_scn(s, cells = c("a", "a")), "duplicate")
  expect_error(subset_scn(s, cells = c("a", "z")), "not in")
})

test_that("bins_file: bins_100kb.h5ad when present, else the one bins_<tag>.h5ad; none or several stop", {
  d = file.path(tempdir(), "binsfile_test")
  unlink(d, recursive = TRUE)
  dir.create(d)
  expect_error(bins_file(d), "no bins file")
  file.create(file.path(d, c("bins_50kb.h5ad", "bins_100kb.h5ad", "alleles_dna.h5ad")))
  expect_identical(bins_file(d), file.path(d, "bins_100kb.h5ad"))         # preferred when present
  file.remove(file.path(d, "bins_100kb.h5ad"))
  expect_identical(bins_file(d), file.path(d, "bins_50kb.h5ad"))
  file.create(file.path(d, "bins_1Mb.h5ad"))
  expect_error(bins_file(d), "2 bins files .*bins_1Mb.h5ad, bins_50kb.h5ad")
})

test_that("the sample reader reads an extraction directory whose bins file is bins_50kb.h5ad", {
  d = file.path(tempdir(), "binsfile_50kb")
  unlink(d, recursive = TRUE)
  p = write_sim_dataset(simulate_scn(n_cells = 12, seed = 1), d)
  ref = read_sample_depth(d)
  file.rename(p$bins, file.path(d, "bins_50kb.h5ad"))
  s = read_sample_depth(d)
  expect_identical(s$cells, ref$cells)
  expect_identical(s$bins, ref$bins)
  expect_identical(s$counts, ref$counts)
  file.copy(file.path(d, "bins_50kb.h5ad"), file.path(d, "bins_20kb.h5ad"))
  expect_error(read_sample_depth(d), "2 bins files")
})

test_that("call_scn.R --dir without a bins file names what it looked for", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  script = system.file("scripts", "call_scn.R", package = "lasco")
  d = file.path(tempdir(), "binsfile_cli_empty")
  dir.create(d, showWarnings = FALSE)
  log = suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(script, "--dir", d, "--out", file.path(d, "out"),
                                                                         "--sex", "female"), stdout = TRUE, stderr = TRUE))
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("no bins file (bins_<tag>.h5ad, by default bins_100kb.h5ad)", log, fixed = TRUE)))
})

test_that("write_bins_h5ad: a missing string reads back as NA (anndata categorical, code -1), not as the string \"NA\"", {
  s = simulate_scn(n_cells = 6, seed = 1, snp_density = 1 / 2e5)
  scn = s$scn
  scn$cells[, cell_type := c("a", NA, "NA", "b", NA, "a")]
  scn$cells[, none := NA_character_]
  scn$bins[, arm := ifelse(seq_len(.N) %% 7 == 0, NA_character_, arm)]
  f = tempfile(fileext = ".h5ad")
  write_bins_h5ad(scn, f)
  b = read_bins_h5ad(f)
  expect_identical(b$cells$cell_type, c("a", NA, "NA", "b", NA, "a"))   # the string "NA" stays a string
  expect_identical(b$cells$none, rep(NA_character_, 6))
  expect_identical(b$bins$arm, scn$bins$arm)
  expect_identical(b$cells$sex, scn$cells$sex)                         # a column without NA: a plain string array
  at = rhdf5::h5readAttributes(f, "obs/cell_type")
  expect_identical(at[["encoding-type"]], "categorical")
  expect_false(at$ordered)
  expect_identical(as.integer(rhdf5::h5read(f, "obs/cell_type/codes")), c(1L, -1L, 0L, 2L, -1L, 1L))
  expect_identical(rhdf5::h5readAttributes(f, "obs/sex")[["encoding-type"]], "string-array")
  # the alleles file (same data-frame writer): a missing value in a SNP column
  snps = copy(scn$alleles$snps)[, ref := ifelse(seq_len(.N) == 2, NA_character_, ref)]
  fa = tempfile(fileext = ".h5ad")
  write_alleles_h5ad(list(AD = scn$alleles$AD, DP = scn$alleles$DP, snps = snps), scn$cells, fa)
  expect_identical(lasco:::h5_read_df(fa, "var")$ref, snps$ref)
  rhdf5::h5closeAll()
})

# ---- config and QC readers ---------------------------------------------------------------------------------------

test_that("read_config: the bundled caller.yaml has one key per caller_defaults() entry plus the normal / tumour blocks", {
  y = read_config(system.file("config", "caller.yaml", package = "lasco"))
  d = caller_defaults()
  expect_type(y, "list")
  expect_setequal(names(y), c(names(d), "normal", "tumour"))
  expect_equal(y$null_q, d$null_q)
  expect_equal(unlist(y$shifts)[c("loss", "gain")], d$shifts[c("loss", "gain")])
  expect_equal(as.numeric(unlist(y$strata_breaks)), as.numeric(d$strata_breaks))
  expect_equal(unlist(y$tile_sizes)[names(d$tile_sizes)], d$tile_sizes)
  expect_identical(unlist(y$acrocentric_p), d$acrocentric_p)
  expect_identical(y$tabix, "")                                    # "" = the tabix on the PATH
  expect_type(y$normal, "list")
  expect_true(all(names(y$normal) %in% names(formals(caller_normal))))
  expect_true(all(names(y$tumour) %in% names(clone_defaults())))
})

test_that("read_config: a user yaml comes back as written, unknown keys included; caller_params() warns on those and applies the rest", {
  f = tempfile(fileext = ".yaml")
  writeLines(c("# a user copy of caller.yaml", "null_q: 0.99   # stricter", "shifts:", "  loss: -1.0", "  gain: 0.6",
               "acrocentric_p: [chr13p, chr21p]", "my_key: 3", "normal:", "  n_draws: 500"), f)
  y = read_config(f)
  expect_identical(names(y), c("null_q", "shifts", "acrocentric_p", "my_key", "normal"))
  expect_equal(y$null_q, 0.99)
  expect_equal(unlist(y$shifts), c(loss = -1, gain = 0.6))
  expect_identical(unlist(y$acrocentric_p), c("chr13p", "chr21p"))
  expect_equal(y$my_key, 3)
  expect_equal(y$normal$n_draws, 500)
  # the fallback parser (no yaml package) reads the same values
  z = lasco:::parse_simple_yaml(readLines(f))
  expect_identical(names(z), names(y))
  expect_equal(z$null_q, y$null_q)
  expect_equal(unlist(z$shifts), unlist(y$shifts))
  expect_identical(unlist(z$acrocentric_p), unlist(y$acrocentric_p))
  expect_equal(z$normal$n_draws, y$normal$n_draws)
  # the reader does not judge keys: caller_params() does
  expect_warning(p <- caller_params(f), "unknown key\\(s\\) in .*: my_key")
  expect_equal(p$null_q, 0.99)
  expect_equal(p$shifts, c(loss = -1, gain = 0.6))
  expect_identical(p$acrocentric_p, c("chr13p", "chr21p"))
  expect_false("my_key" %in% names(p))
  expect_equal(p$normal$n_draws, 500)
  expect_equal(p[setdiff(names(caller_defaults()), c("null_q", "shifts", "acrocentric_p"))],
               caller_defaults()[setdiff(names(caller_defaults()), c("null_q", "shifts", "acrocentric_p"))])
})

test_that("read_config: the sample template reads into the layout cli_sample() expects", {
  cfg = read_config(system.file("extdata", "sample_template.yaml", package = "lasco"))
  expect_true(all(c("reference", "outputs", "samples") %in% names(cfg)))
  s = cli_sample(cfg, names(cfg$samples)[1])
  expect_identical(s$name, names(cfg$samples)[1])
  expect_true(s$sex %in% c("female", "male"))
  expect_identical(s$dir, file.path(cfg$outputs$root, s$name, "extract"))
})

test_that("read_config: a missing, empty or multiple path stops naming it", {
  expect_error(read_config(file.path(tempdir(), "no_such_config.yaml")), "read_config: no such file: '.*no_such_config\\.yaml'")
  expect_error(read_config(""), "read_config: no such file: ''", fixed = TRUE)
  f = tempfile(fileext = ".yaml"); writeLines("a: 1", f)
  expect_error(read_config(c(f, f)), "read_config: no such file")
  expect_error(read_config(character()), "read_config: no such file")
})

test_that("read_cells_qc: a `cell` column is moved first; without one the first column is the cell", {
  f = tempfile(fileext = ".tsv")
  writeLines(c("n_pass\tcell\tn_clean", "10\tAAAC-1\t9", "5\tAAAG-1\t4"), f)
  q = read_cells_qc(f)
  expect_s3_class(q, "data.table")
  expect_identical(names(q), c("cell", "n_pass", "n_clean"))
  expect_identical(q$cell, c("AAAC-1", "AAAG-1"))
  expect_equal(q$n_clean, c(9, 4))
  writeLines(c("barcode\tn_pass\tn_clean", "AAAC\t10\t9", "AAAG\t5\t4"), f)
  q = read_cells_qc(f)
  expect_identical(names(q), c("cell", "n_pass", "n_clean"))
  expect_identical(q$cell, c("AAAC", "AAAG"))
  # the cells_qc.tsv of a written simulation: one row per cell, in the cell order
  d = file.path(tempdir(), "sim_io_qc")
  paths = write_sim_dataset(sim_flat, d)
  q = read_cells_qc(paths$cells_qc)
  expect_identical(q$cell, sim_flat$scn$cells$cell)
  expect_equal(q$n_frag, sim_flat$scn$cells$n_frag)
})
