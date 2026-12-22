# test-plot-cells.R: single-cell tracks (R/plot_cells.R) on the sim_tum2 tumour simulation, with a result built from
# the simulation's truth (clones = cell types; cloneA chr21 2:1, cloneB chr1 2:0 CN-LOH).

pc_cache = new.env()
pc_features = function() {
  if (is.null(pc_cache$feat)) {
    s = sim_tum2
    d = file.path(tempdir(), "plotcells_sim_tum2")
    dir.create(d, showWarnings = FALSE)
    sc = s$scn; sc$layers = list(); sc$obsm = list()
    invisible(capture.output(suppressMessages(write_bins_h5ad(sc, file.path(d, "bins_100kb.h5ad")))))
    fr = copy(s$fragments)[, cell := s$scn$cells$cell[cell]]
    write_fragments(fr, file.path(d, "fragments.tsv.gz"))
    fwrite(s$scn$cells, file.path(d, "cells_qc.tsv"), sep = "\t")
    cs = s$scn$bins[, .(len = max(end)), by = chrom]
    ce = cs[, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)]
    pc_cache$feat = suppressMessages(cell_features(d, cells = s$scn$cells$cell, centromeres = ce, sex = "male",
                                                   method = "model"))
  }
  pc_cache$feat
}

pc_result = function(feat) {
  ct = sim_tum2$scn$cells[, .(cell, clone = c(normal = "N0", cloneA = "CA", cloneB = "CB")[cell_type])]
  chroms = feat$win$windows[, .(start = min(start), end = max(end)), by = chrom]
  seg = rbindlist(lapply(c("N0", "CA", "CB"), function(k) chroms[, .(clone = k, chrom, start, end)]))
  seg[, state := fifelse(chrom == "chrX", "1:0", "1:1")]
  seg[clone == "CA" & chrom == "chr21", state := "2:1"]
  seg[clone == "CB" & chrom == "chr1", state := "2:0"]
  seg[, `:=`(n_win = 1L, nA = 0L, nB = 0L, cn = nA_of(state) + nB_of(state), log2 = 0, f = 0.5, llr = 0,
             confident = TRUE, label = fifelse(state == "2:1", "gain", fifelse(state == "2:0", "cnloh", "neutral")),
             ploidy = fifelse(chrom == "chrX", 1L, 2L))]
  cb = ct[clone == "CB", cell]
  c1 = chroms[chrom == "chr1"]
  # as caller_tumour() writes them: every cell carries its clone's segments; `called` (score above the confirmation
  # threshold) exactly when `source` is "confirmed", the others are "inherited" (reportable when the clone is confident)
  sc = c(10, 0.5)[seq_along(cb) %% 2 + 1]
  calls = data.table(cell = cb, region = "seg|CB|chr1", class = "segment", chrom = "chr1", start = c1$start,
                     end = c1$end, state = "cnloh", score = sc, thr = 1, called = sc > 1, level = "cell",
                     source = fifelse(sc > 1, "confirmed", "inherited"), reportable = TRUE)
  asg = ct[, .(cell, clone, posterior = 1, assigned = TRUE, ref_pool = clone == "N0")]
  clones = data.table(clone = c("N0", "CA", "CB"), c = c(1, 0.8, 0.8), a = c(1, 0.9, 0.9))
  regs = feat$regions
  new_lasco("tumour", cells = sim_tum2$scn$cells[, .(cell, n_frag)], regions = regs, calls = calls,
                 assignments = asg, segments = seg, clones = clones)
}

test_that("cell_tracks returns depth, oriented BAF and fitted segments that follow the clone states", {
  feat = pc_features()
  res = pc_result(feat)
  tr = cell_tracks(feat, res)
  expect_s3_class(tr, "cell_tracks")
  expect_identical(attr(tr, "orient"), "clone")
  expect_setequal(names(tr), c("depth", "baf", "fit", "meta", "genome"))
  expect_setequal(unique(tr$depth$size), c(1e6, 5e6))           # 1 Mb and agg, as in 0.2.2 (no further `bins`)
  expect_identical(unique(tr$baf$size), 5e6)                     # agg
  asg = res$assignments
  ct = function(k) asg[clone == k, cell]
  # cloneB chr1 CN-LOH: clone-oriented BAF near 1 (major haplotype); normal cells near 0.5
  b = tr$baf[chrom == "chr1", .(f = sum(nA) / sum(n_hap)), by = .(cb = cell %in% ct("CB"))]
  expect_gt(b[cb == TRUE, f], 0.8)
  expect_lt(abs(b[cb == FALSE, f] - 0.5), 0.1)
  # cloneA chr21 gain: higher depth than normal cells
  d = tr$depth[size == 5e6 & chrom == "chr21", .(m = stats::median(log2)), by = .(ca = cell %in% ct("CA"))]
  expect_gt(d[ca == TRUE, m] - d[ca == FALSE, m], 0.3)
  # fitted segments: sources from the calls, expected values from the clone parameters
  f = tr$fit[chrom == "chr1" & cell %in% ct("CB")]
  expect_setequal(unique(f$source), c("confirmed", "inherited"))
  expect_equal(tr$meta[cell %in% ct("CB"), sum(n_inherited)], sum(!res$calls$called))
  # an inherited call that is not reportable (clone not confident) stays a plain clone segment
  r_nr = res; r_nr$calls = copy(res$calls)[called == FALSE, reportable := FALSE]
  expect_false("inherited" %in% cell_tracks(feat, r_nr, cells = ct("CB"))$fit$source)
  # ... and so does a confirmed call that is not reportable (it is not among the result's events)
  r_cn = res; r_cn$calls = copy(res$calls)[called == TRUE, reportable := FALSE]
  t_cn = cell_tracks(feat, r_cn, cells = ct("CB"))
  expect_false("confirmed" %in% t_cn$fit$source)
  expect_true(all(t_cn$meta$n_confirmed == 0L))
  expect_equal(sum(t_cn$meta$n_inherited), sum(!res$calls$called))
  expect_equal(unique(f$f_exp), 0.5 + 0.9 * 0.5)
  expect_equal(unique(f$log2_exp), 0)   # 2:0 keeps the copy number
  g = tr$fit[chrom == "chr21" & cell %in% ct("CA")]
  expect_equal(unique(g$log2_exp), 0.8 * log2(3 / 2))
  expect_true(all(tr$fit[cell %in% ct("N0"), source] == "clone"))
  expect_equal(nrow(tr$meta), nrow(res$cells))
  # subset of cells
  tr2 = cell_tracks(feat, res, cells = ct("CB")[1:3])
  expect_setequal(unique(tr2$depth$cell), ct("CB")[1:3])
  expect_error(cell_tracks(feat, res, cells = "nope"), "not in the features")
})

test_that("plot_cell_tracks builds a plot and plot_cells_pdf writes a multi-page PDF", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1:3]
  tr = cell_tracks(feat, res, cells = cb)
  p = plot_cell_tracks(tr, cb[1], raster = FALSE)
  expect_s3_class(p, "patchwork")
  f = tempfile(fileext = ".png")
  grDevices::png(f, width = 1400, height = 600)
  print(p)
  grDevices::dev.off()
  expect_gt(file.size(f), 0)
  expect_error(plot_cell_tracks(tr, "nope"), "not in the tracks")
  pdf_f = tempfile(fileext = ".pdf")
  plot_cells_pdf(tr, pdf_f, per_page = 2, raster = FALSE)
  expect_gt(file.size(pdf_f), 0)
})

test_that("normal-mode tracks use the cell's events on a neutral baseline", {
  feat = pc_features()
  res = pc_result(feat)
  cells = res$cells$cell[1:4]
  ev = data.table(cell = cells[1], chrom = "chr21", start = 0, end = 2e7, state = "gain", top_region = "chr21",
                  score = 5, level = "cell", top_class = "chrom", n_regions = 1L)
  nres = new_lasco("normal", cells = res$cells, regions = res$regions, events = ev)
  tr = cell_tracks(feat, nres, cells = cells, orient = "pseudobulk")
  expect_identical(attr(tr, "orient"), "pseudobulk")
  f = tr$fit[cell == cells[1] & source == "confirmed"]
  expect_identical(f$state, "2:1")
  expect_equal(f$log2_exp, log2(3 / 2))
  expect_true(all(tr$fit[cell != cells[1], label] == "neutral"))
  expect_identical(tr$fit[cell == cells[2] & chrom == "chrX", state], "1:0")
})

# ---- edge inputs and results of the current caller --------------------------------------------------

# the sim_tum2 extraction directory of pc_features(), and features with cell-type matched depth (normal mode's)
pc_dir = function() { pc_features(); file.path(tempdir(), "plotcells_sim_tum2") }
pc_features_celltype = function() {
  if (is.null(pc_cache$feat_ct)) {
    s = sim_tum2
    cs = s$scn$bins[, .(len = max(end)), by = chrom]
    ce = cs[, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)]
    pc_cache$feat_ct = suppressMessages(cell_features(pc_dir(), cells = s$scn$cells$cell, centromeres = ce, sex = "male",
                                                      method = "celltype"))
  }
  pc_cache$feat_ct
}
# the call_scn() tumour-mode result on pc_features() (cached)
pc_tumour_run = function() {
  if (is.null(pc_cache$tum))
    pc_cache$tum = suppressWarnings(call_scn(pc_dir(), "tumour", features = pc_features(), cells = sim_tum2$scn$cells$cell,
                                             verbose = FALSE))
  pc_cache$tum
}
# the colours of the segments of a plot's first (depth) panel
pc_segment_colours = function(p) {
  ld = ggplot2::layer_data(p[[1]], 5)   # shading, hline, 1 Mb points, agg points, segments
  unique(ld$colour)
}

test_that("male chrX: the neutral segment follows the depth reference (cell-type matched depth sits at 0)", {
  s = sim_tum2
  n0 = s$scn$cells[cell_type == "normal", cell][1:20]
  for (m in c("celltype", "model")) {
    feat = if (m == "celltype") pc_features_celltype() else pc_features()
    nres = new_lasco("normal", cells = s$scn$cells[, .(cell, n_frag)], regions = feat$regions)
    tr = cell_tracks(feat, nres, cells = n0, orient = "pseudobulk")
    obs = tr$depth[size == 5e6 & chrom == "chrX", stats::median(log2)]
    ex = unique(tr$fit[chrom == "chrX", log2_exp])
    expect_length(ex, 1L)
    expect_lt(abs(obs - ex), 0.25, label = sprintf("%s depth: chrX data %.2f vs fitted %.2f", m, obs, ex))
  }
})

test_that("normal-mode events on a haploid chromosome get haploid states", {
  feat = pc_features()
  res = pc_result(feat)
  cells = res$cells$cell[1:3]
  cx = feat$win$windows[chrom == "chrX", .(start = min(start), end = max(end))]
  ev = data.table(cell = cells[1:2], chrom = "chrX", start = cx$start, end = cx$end, state = c("loss", "gain"),
                  top_region = "chrX", score = 5, level = "cell", top_class = "chrom", n_regions = 1L)
  nres = new_lasco("normal", cells = res$cells, regions = res$regions, events = ev)
  tr = cell_tracks(feat, nres, cells = cells, orient = "pseudobulk")
  f = tr$fit[chrom == "chrX" & source == "confirmed"]
  expect_identical(f[cell == cells[1], state], "0:0")
  expect_identical(f[cell == cells[2], state], "2:0")
  expect_true(all(is.na(f$f_exp)))
  expect_true(all(f$ploidy == 1L))
  # an event without coordinates takes those of its top region
  r21 = res$regions[region == "chr21"]
  ev2 = data.table(cell = cells[3], chrom = "chr21", start = NA_real_, end = NA_real_, state = "loss",
                   top_region = "chr21", score = 5, level = "cell", top_class = "chrom", n_regions = 1L)
  tr2 = cell_tracks(feat, new_lasco("normal", cells = res$cells, regions = res$regions, events = ev2), cells = cells[3])
  g = tr2$fit[source == "confirmed"]
  expect_equal(c(g$start, g$end), c(r21$start, r21$end))
})

test_that("cell_tracks takes partial tumour results (no calls, clones without c / a, no allelic_ok, no ploidy)", {
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1:2]
  r1 = res; r1$calls = NULL
  tr = cell_tracks(feat, r1, cells = cb)
  expect_true(all(tr$fit$source == "clone"))
  r2 = res; r2$clones = r2$clones[, .(clone)]
  r2$segments = copy(r2$segments)[clone == "CB" & chrom == "chr2", state := "0:0"]
  tr2 = cell_tracks(feat, r2, cells = cb)
  expect_equal(unique(tr2$fit[chrom == "chr1", f_exp]), 1)          # a = 1: 2:0 at its full major fraction
  expect_equal(unique(tr2$fit[chrom == "chr2", log2_exp]), log2(0.2 / 2))   # the clone-state emission's floor
  r3 = res; r3$regions = r3$regions[, !"allelic_ok"]; r3$segments = r3$segments[, !"ploidy"]
  tr3 = cell_tracks(feat, r3, cells = cb)
  expect_true(all(tr3$fit[chrom == "chrX", ploidy] == 2L))          # sex unknown without allelic_ok: diploid
  expect_identical(cell_tracks(feat, res, cells = c(cb, cb))$meta$cell, cb)
})

test_that("expected log2 lines are relative to the clone's ploidy baseline (clones$baseline)", {
  feat = pc_features()
  res = pc_result(feat)
  ca = res$assignments[clone == "CA", cell][1:2]
  # CA: baseline 3 copies; its chr21 2:1 then sits at the cell's median, a 2:2 on chr22 above it
  res$clones = copy(res$clones)[, baseline := c(2, 3, NA)]
  res$segments = copy(res$segments)[clone == "CA" & chrom == "chr22", state := "2:2"]
  for (pool in c(TRUE, FALSE)) {
    r = res
    if (!pool) r$assignments = copy(r$assignments)[, ref_pool := FALSE]   # model depth, no reference pool
    tr = cell_tracks(feat, r, cells = c(ca, res$assignments[clone == "CB", cell][1]))
    f = tr$fit[cell %in% ca]
    expect_equal(unique(f[chrom == "chr21", log2_exp]), 0, info = paste("pool", pool))
    expect_equal(unique(f[chrom == "chr22", log2_exp]), 0.8 * log2(4 / 3), info = paste("pool", pool))
    expect_equal(unique(f[chrom == "chr1", log2_exp]), 0.8 * log2(2 / 3), info = paste("pool", pool))
    # male chrX (one copy): against a pool of the same sex the baseline is 1 x 3 / 2 copies, on model depth 3
    expect_equal(unique(f[chrom == "chrX", log2_exp]), 0.8 * log2(1 / if (pool) 1.5 else 3), info = paste("pool", pool))
    # a clone with baseline NA keeps the diploid baseline
    expect_equal(unique(tr$fit[!cell %in% ca & chrom == "chr2", log2_exp]), 0)
  }
  # without the column: as before
  r0 = pc_result(feat)
  expect_equal(unique(cell_tracks(feat, r0, cells = ca)$fit[chrom == "chr21", log2_exp]), 0.8 * log2(3 / 2))
})

test_that("tumour tracks without a reference pool follow the caller's expected depth, whatever the depth method", {
  # a male tumour result without a pool on cell-type matched features: caller_tumour() scores the cells without a pool
  # against B copies (a male chrX 1:0 at c log2(1 / B)), so the tracks do too; with a pool the ploidy x B / 2
  feat = pc_features_celltype()
  expect_identical(lasco:::features_depth_method(feat), "celltype")
  res = pc_result(feat)
  res$clones = copy(res$clones)[, baseline := c(2, 3, NA)]
  ca = res$assignments[clone == "CA", cell][1:2]
  n0 = res$assignments[clone == "N0", cell][1]
  r0 = res; r0$assignments = copy(r0$assignments)[, ref_pool := FALSE]
  f = cell_tracks(feat, r0, cells = c(ca, n0))$fit
  expect_equal(unique(f[cell %in% ca & chrom == "chrX", log2_exp]), 0.8 * log2(1 / 3))
  expect_equal(unique(f[cell %in% ca & chrom == "chrX", base]), 3)
  expect_equal(unique(f[cell %in% ca & chrom == "chr1", log2_exp]), 0.8 * log2(2 / 3))
  expect_equal(unique(f[cell == n0 & chrom == "chrX", log2_exp]), log2(1 / 2))
  expect_equal(unique(f[cell == n0 & chrom == "chr1", log2_exp]), 0)
  # with the pool: unchanged (ploidy x B / 2)
  fp = cell_tracks(feat, res, cells = c(ca, n0))$fit
  expect_equal(unique(fp[cell %in% ca & chrom == "chrX", log2_exp]), 0.8 * log2(1 / 1.5))
  expect_equal(unique(fp[cell == n0 & chrom == "chrX", log2_exp]), 0)
  # normal mode keeps the features' depth method: cell-type matched depth puts a male chrX at the ploidy
  nres = new_lasco("normal", cells = res$cells, regions = res$regions)
  expect_equal(unique(cell_tracks(feat, nres, cells = n0, orient = "pseudobulk")$fit[chrom == "chrX", log2_exp]), 0)
})

test_that("plots colour every state label, including imbalance and labels the palette does not know", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_result(feat)
  res$segments[clone == "CB" & chrom == "chr1", label := "imbalance"]
  res$segments[clone == "CB" & chrom == "chr2", `:=`(state = "2:1", label = "some_new_label")]
  cb = res$assignments[clone == "CB", cell][1]
  tr = cell_tracks(feat, res, cells = cb)
  p = plot_cell_tracks(tr, cb, raster = FALSE, style = "classic")
  cols = pc_segment_colours(p)
  expect_false(anyNA(cols))
  expect_false("grey50" %in% cols)                                   # the scale's NA colour
  expect_length(cols, 3L)                                            # neutral, imbalance, the unknown label
  # no known label at all
  tr$fit[, label := "unknown_state"]
  p2 = plot_cell_tracks(tr, cb, raster = FALSE, style = "classic")
  expect_false("grey50" %in% pc_segment_colours(p2))
})

test_that("plots build for a cell without BAF points and on one chromosome", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1]
  tr = cell_tracks(feat, res, cells = cb)
  for (st in c("cn", "classic")) {
    p = plot_cell_tracks(tr, cb, raster = FALSE, min_hap = 1e9, style = st)
    expect_s3_class(ggplot2::ggplot_build(p[[2]]), "ggplot_built")
    t1 = tr
    for (k in c("depth", "baf", "fit")) t1[[k]] = t1[[k]][chrom == "chr21"]
    t1$genome = genome_layout(feat$win$windows[chrom == "chr21"])
    p1 = plot_cell_tracks(t1, cb, raster = FALSE, style = st)
    for (i in 1:3) expect_s3_class(ggplot2::ggplot_build(p1[[i]]), "ggplot_built")
  }
})

test_that("plot_cells_pdf checks the cells before opening the file and closes only its own device", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1:2]
  tr = cell_tracks(feat, res, cells = cb)
  f = tempfile(fileext = ".pdf")
  expect_error(plot_cells_pdf(tr, f, cells = c(cb[1], "nope")), "not in the tracks")
  expect_false(file.exists(f))
  expect_error(plot_cells_pdf(tr, f, cells = character()), "no cells")
  expect_false(file.exists(f))
  png_f = tempfile(fileext = ".png")
  grDevices::png(png_f)
  dev0 = grDevices::dev.cur()
  plot_cells_pdf(tr, f, per_page = 1, raster = FALSE)
  expect_identical(grDevices::dev.cur(), dev0)
  grDevices::dev.off(dev0)
  expect_gt(file.size(f), 0)
})

test_that("cell_tracks and the plots run on call_scn() results, the same after write / read", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_tumour_run()
  tr = cell_tracks(feat, res)
  expect_identical(attr(tr, "orient"), "clone")
  expect_true(all(tr$fit$source %in% c("confirmed", "inherited", "clone")))
  cc = as.data.table(res$calls)[level == "cell" & called %in% TRUE & reportable %in% TRUE]
  if (nrow(cc) && "source" %in% names(cc)) {
    # every called reportable cell-level row of an assigned cell is found among the cell's fitted segments
    cc = cc[cell %in% tr$meta[!is.na(clone), cell]]
    hit = tr$fit[source != "clone"][cc, on = .(cell, chrom, start, end), nomatch = NULL]
    expect_equal(nrow(unique(hit[, .(cell, chrom, start, end)])), nrow(unique(cc[, .(cell, chrom, start, end)])))
  }
  # the confirmed segments of each cell are its reported events (the reportable confirmed calls)
  ev = as.data.table(res$events)[level == "cell", .(n_ev = .N), by = cell]
  nc = ev[tr$meta[, .(cell, n_confirmed)], on = "cell"][is.na(n_ev), n_ev := 0L]
  expect_gt(sum(nc$n_ev), 0)
  expect_identical(nc$n_confirmed, nc$n_ev)
  # reportable inherited calls (called FALSE by construction) are drawn as inherited segments
  inh = as.data.table(res$calls)[level == "cell" & source == "inherited" & reportable %in% TRUE &
                                   cell %in% tr$meta[!is.na(clone), cell]]
  inh = unique(inh[, .(cell, chrom, start, end)])
  inh = inh[!tr$fit[source == "confirmed"], on = .(cell, chrom, start, end)]
  expect_gt(nrow(inh), 0)
  expect_equal(nrow(tr$fit[source == "inherited"]), nrow(inh))
  expect_equal(sum(tr$meta$n_inherited), nrow(inh))
  out = file.path(tempdir(), "plotcells_tum_out")
  write_lasco(res, out)
  tr2 = cell_tracks(feat, read_lasco(out))
  expect_equal(tr2, tr)
  cl = tr$meta[!is.na(clone)][order(-n_confirmed)]$cell[1]
  expect_s3_class(ggplot2::ggplot_build(plot_cell_tracks(tr, cl, raster = FALSE)[[1]]), "ggplot_built")
  # normal mode on cell-type matched depth
  fct = pc_features_celltype()
  nres = suppressWarnings(call_scn(pc_dir(), "normal", features = fct, cells = sim_tum2$scn$cells$cell, verbose = FALSE,
                                   embedding = FALSE))
  ntr = cell_tracks(fct, nres)
  expect_identical(attr(ntr, "mode"), "normal")
  ev = if (is.null(nres$events)) data.table(level = character()) else as.data.table(nres$events)
  if (nrow(ev[level == "cell"])) {
    expect_gt(nrow(ntr$fit[source == "confirmed"]), 0)
    expect_false(anyNA(ntr$fit$state))
  }
  c1 = ntr$meta[order(-n_confirmed)]$cell[1]
  expect_s3_class(ggplot2::ggplot_build(plot_cell_tracks(ntr, c1, raster = FALSE)[[3]]), "ggplot_built")
})

test_that("inst/scripts/plot_cells.R --help exits 0 without data", {
  script = system.file("scripts", "plot_cells.R", package = "lasco")
  expect_true(file.exists(script))
  rs = file.path(R.home("bin"), "Rscript")
  out = suppressWarnings(system2(rs, c(script, "--help"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out, "status"))
  expect_true(any(grepl("--run", out)))
  expect_true(any(grepl("--orient", out)))
})

test_that("plot_cells.R fails with usage on bad input and plots a written run", {
  # the script loads the installed package: run it under R CMD check (or LASCO_TEST_CLI=true after an install)
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  script = system.file("scripts", "plot_cells.R", package = "lasco")
  rs = file.path(R.home("bin"), "Rscript")
  run = function(...) suppressWarnings(system2(rs, c(script, ...), stdout = TRUE, stderr = TRUE))
  bad = list(list(args = character(), msg = "--run is required"),
             list(args = c("--run", file.path(tempdir(), "no_such_run")), msg = "no result.rds"),
             list(args = c("--run", tempdir(), "--bogus", "1"), msg = "unknown option"),
             list(args = c("--run", tempdir(), "--orient", "sideways"), msg = "--orient must be"),
             list(args = c("--run", tempdir(), "--per-page", "0"), msg = "--per-page must be"))
  for (b in bad) {
    log = run(b$args)
    expect_false(is.null(attr(log, "status")), info = b$msg)
    expect_true(any(grepl(b$msg, log, fixed = TRUE)), info = paste(b$msg, paste(log, collapse = "\n")))
    expect_true(any(grepl("--help", log, fixed = TRUE)), info = b$msg)
  }
  feat = pc_features()
  res = pc_result(feat)
  rd = file.path(tempdir(), "plotcells_cli_run")
  unlink(rd, recursive = TRUE)
  write_lasco(res, rd)
  ff = file.path(tempdir(), "plotcells_cli_features.rds")
  saveRDS(feat, ff)
  od = file.path(tempdir(), "plotcells_cli_out")
  cb = shQuote(paste(res$assignments[clone == "CB", cell][1:2], collapse = ";"))   # system2 runs a shell: quote the ";"
  log = run("--run", rd, "--features", ff, "--out", od, "--cells", cb, "--cores", "1")
  expect_null(attr(log, "status"))
  expect_true(file.exists(file.path(od, "CB.pdf")))
  expect_identical(nrow(fread(file.path(od, "cells.tsv"))), 2L)
})

test_that("plot_cells_pdf falls back to pdf() when cairo_pdf() opens no device, and restores the device list", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1:2]
  tr = cell_tracks(feat, res, cells = cb)
  # a device of the caller's, current before and after each call
  grDevices::pdf(NULL)
  dev0 = grDevices::dev.cur()
  on.exit(if (dev0 %in% grDevices::dev.list()) grDevices::dev.off(dev0), add = TRUE)
  list0 = grDevices::dev.list()
  check = function(cairo, label) {
    f = tempfile(fileext = ".pdf")
    local_mocked_bindings(has_cairo = function() TRUE, pdf_cairo = cairo)
    plot_cells_pdf(tr, f, per_page = 1, raster = FALSE)
    expect_gt(file.size(f), 0, label = label)
    expect_identical(grDevices::dev.cur(), dev0, label = label)
    expect_identical(grDevices::dev.list(), list0, label = label)
  }
  # (a) cairo_pdf() warns and opens nothing (cairo reported but not loadable)
  check(function(...) { warning("unable to load the cairo library"); invisible(NULL) }, "cairo warns")
  # (a') it opens a device and warns: that device is closed again
  check(function(...) { grDevices::pdf(NULL); warning("cairo trouble"); invisible(NULL) }, "cairo opens and warns")
  # (b) it throws an error
  check(function(...) stop("cairo-based devices are not supported"), "cairo errors")
  # (c) no cairo: cairo_pdf() is not called
  f = tempfile(fileext = ".pdf")
  local({
    local_mocked_bindings(has_cairo = function() FALSE, pdf_cairo = function(...) stop("must not be called"))
    plot_cells_pdf(tr, f, per_page = 2, raster = FALSE)
  })
  expect_gt(file.size(f), 0)
  expect_identical(grDevices::dev.cur(), dev0)
  expect_identical(grDevices::dev.list(), list0)
  # neither device opens: a clear error, the device list as it was
  f = tempfile(fileext = ".pdf")
  local({
    local_mocked_bindings(has_cairo = function() TRUE, pdf_cairo = function(...) stop("no cairo"),
                          pdf_plain = function(...) { warning("cannot open file"); invisible(NULL) })
    expect_error(plot_cells_pdf(tr, f, raster = FALSE), "could not open a PDF device")
  })
  expect_identical(grDevices::dev.cur(), dev0)
  expect_identical(grDevices::dev.list(), list0)
  # plotting fails midway: the opened device is closed and the previous one current again
  local({
    local_mocked_bindings(plot_cell_tracks = function(...) stop("plot failed"))
    expect_error(plot_cells_pdf(tr, tempfile(fileext = ".pdf"), raster = FALSE), "plot failed")
  })
  expect_identical(grDevices::dev.cur(), dev0)
  expect_identical(grDevices::dev.list(), list0)
})

test_that("raster = TRUE degrades to unrasterised points with one message when ggrastr cannot rasterise", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  skip_if_not_installed("ggrastr")
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1]
  tr = cell_tracks(feat, res, cells = cb)
  # the session's probe result is reset for the test and put back afterwards
  rc = lasco:::.lasco_raster
  old = rc$ok
  on.exit(if (is.null(old)) rm(list = intersect("ok", ls(rc)), envir = rc) else rc$ok = old, add = TRUE)
  rm(list = intersect("ok", ls(rc)), envir = rc)
  grDevices::pdf(NULL)
  dev0 = grDevices::dev.cur()
  on.exit(if (dev0 %in% grDevices::dev.list()) grDevices::dev.off(dev0), add = TRUE)
  msgs = character()
  seen = logical()
  real_points = points_layer
  local_mocked_bindings(raster_probe = function() stop("Cairo is not available"),
                        points_layer = function(..., raster = TRUE) { seen <<- c(seen, raster); real_points(..., raster = raster) })
  p = withCallingHandlers(plot_cell_tracks(tr, cb, raster = TRUE),
                          message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_length(msgs, 1L)
  expect_match(msgs, "cannot rasterise here")
  expect_false(any(seen))
  expect_s3_class(ggplot2::ggplot_build(p[[1]]), "ggplot_built")
  # one message per session
  expect_no_message(plot_cell_tracks(tr, cb, raster = TRUE), message = "rasterise")
  f = tempfile(fileext = ".pdf")
  expect_no_message(plot_cells_pdf(tr, f, raster = TRUE), message = "rasterise")
  expect_gt(file.size(f), 0)
  expect_identical(grDevices::dev.cur(), dev0)
  expect_false(any(seen))
})

test_that("the rasterisation probe draws on a throw-away device and closes it again", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("ggrastr")
  grDevices::pdf(NULL)
  dev0 = grDevices::dev.cur()
  on.exit(if (dev0 %in% grDevices::dev.list()) grDevices::dev.off(dev0), add = TRUE)
  list0 = grDevices::dev.list()
  try(lasco:::raster_probe(), silent = TRUE)
  expect_identical(grDevices::dev.list(), list0)
  expect_identical(grDevices::dev.cur(), dev0)
  # a probe whose device cannot be opened fails without touching the device list
  local_mocked_bindings(pdf_plain = function(...) stop("no device"))
  expect_error(lasco:::raster_probe(), "no device to draw on")
  expect_identical(grDevices::dev.list(), list0)
})

# ---- the copy-number style, bins and clone tracks ---------------------------------------------------------------

# tracks as cell_tracks() of lasco 0.2.2 returned them: 1 Mb and agg depth, agg BAF without `size`, the fit's first 13
# columns, no attributes beyond orient and mode
pc_old_tracks = function(tr, agg = 5e6) {
  old = tr
  old$depth = tr$depth[size %in% c(1e6, agg)]
  old$baf = tr$baf[size == agg][, size := NULL]
  old$fit = tr$fit[, 1:13]
  attributes(old) = attributes(old)[c("names", "class", "orient", "mode")]
  old
}
# the data of every layer of every panel of a patchwork
pc_layers = function(p, n = 3) lapply(seq_len(n), function(i) lapply(seq_along(p[[i]]$layers), function(j) ggplot2::layer_data(p[[i]], j)))
# index of the first layer of a ggplot whose geom is `geom`
pc_layer_of = function(p, geom) which(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1)))[1]

test_that("cell_tracks: bins add depth and BAF sizes; the rows of earlier versions stay as they were", {
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1:3]
  tr = cell_tracks(feat, res, cells = cb, bins = c(1e6, 5e6, 1e7))
  expect_identical(attr(tr, "agg"), 5e6)
  expect_identical(attr(tr, "bins"), c(1e6, 5e6, 1e7))
  expect_setequal(unique(tr$depth$size), c(1e6, 5e6, 1e7))
  expect_setequal(unique(tr$baf$size), c(5e6, 1e7))              # agg and the sizes of `bins` above it
  # the default (no further bins): the depth (1 Mb, agg) and BAF (agg) of earlier versions, which the explicit bins
  # contain unchanged
  t0 = cell_tracks(feat, res, cells = cb)
  expect_identical(attr(t0, "bins"), numeric())
  expect_identical(eval(formals(cell_tracks)$bins), numeric())
  expect_setequal(unique(t0$depth$size), c(1e6, 5e6))
  expect_identical(unique(t0$baf$size), 5e6)
  expect_equal(cell_tracks(feat, res, cells = cb, bins = NULL), t0)
  expect_equal(tr$depth[size %in% c(1e6, 5e6)], t0$depth)
  expect_equal(tr$baf[size == 5e6], t0$baf)
  expect_identical(names(tr$baf), c("cell", "chrom", "start", "end", "nA", "n_hap", "baf", "se", "size"))
  # 10 Mb windows: the votes and the depth of two 5 Mb windows
  b10 = tr$baf[size == 1e7]
  expect_true(all(b10$end - b10$start == 1e7))
  expect_equal(sum(b10$n_hap), sum(t0$baf$n_hap), tolerance = 0.05)   # orientation drops a few tied blocks
  # fit: contrast and baseline as new trailing columns
  expect_identical(names(tr$fit), c("cell", "clone", "chrom", "start", "end", "state", "cn", "label", "source", "ploidy",
                                    "base", "log2_exp", "f_exp", "contrast", "baseline"))
  expect_equal(unique(tr$fit$contrast), 0.8)
  expect_equal(unique(tr$fit$baseline), 2)
  expect_error(cell_tracks(feat, res, cells = cb, bins = 5e5), "at least 1e6")
  # orient = "none" also gets every BAF size
  expect_setequal(unique(cell_tracks(feat, res, cells = cb[1], orient = "none", bins = 1e7)$baf$size), c(5e6, 1e7))
})

test_that("style = \"classic\" draws the figure of 0.2.2, also from tracks of earlier versions", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  expect_identical(names(formals(plot_cell_tracks)),
                   c("tracks", "cell", "ylim_log2", "min_hap", "raster", "base_size", "style", "bin", "cn_max"))
  expect_identical(eval(formals(plot_cell_tracks)$style), c("cn", "classic"))
  feat = pc_features()
  res = pc_result(feat)
  cells = res$assignments[clone %in% c("CA", "CB"), .SD[1:2], by = clone]$cell
  tr = cell_tracks(feat, res, cells = cells)
  old = pc_old_tracks(tr)
  for (cc in cells) {
    pn = plot_cell_tracks(tr, cc, raster = FALSE, style = "classic")
    po = plot_cell_tracks(old, cc, raster = FALSE, style = "classic")
    expect_equal(pc_layers(pn), pc_layers(po))
    expect_identical(pn[[1]]$labels$title, po[[1]]$labels$title)
    # the figure of 0.2.2 (layers: shading, 0 line, 1 Mb points, agg points, segments): grey 1 Mb log2 and black agg
    # log2 (no 10 Mb points) squished into [-2, 2], segments at the expected log2 coloured by state label and dashed
    # when inherited; the BAF points are the agg windows
    sq = function(v) pmin(pmax(v, -2), 2)
    l3 = ggplot2::layer_data(pn[[1]], 3); l4 = ggplot2::layer_data(pn[[1]], 4); l5 = ggplot2::layer_data(pn[[1]], 5)
    expect_equal(l3$y, sq(tr$depth[cell == cc & size == 1e6, log2]))
    expect_identical(unique(l3$colour), "grey60")
    expect_equal(l4$y, sq(tr$depth[cell == cc & size == 5e6, log2]))
    expect_identical(unique(l4$colour), "black")
    f = tr$fit[cell == cc]
    expect_equal(l5$y, sq(f$log2_exp))
    expect_identical(l5$colour, unname(lasco:::state_colours(f$label)[f$label]))
    expect_identical(as.character(l5$linetype), ifelse(f$source == "inherited", "22", "solid"))
    expect_identical(nrow(ggplot2::layer_data(pn[[2]], 3)), nrow(tr$baf[cell == cc & size == 5e6 & n_hap >= 3]))
    # the cn style of the old tracks (no `contrast`): the clone's contrast recovered from the expected log2 of its
    # segments off the baseline, so the depth points of chr2 (1:1, base 2) sit at base * 2^(log2 / c) with the
    # fixture's c = 0.8, as from the new tracks; a clone without such a segment gets c = 1
    expect_identical(unique(f$contrast), 0.8)
    off = any(f$cn != f$base)
    if (cc %in% res$assignments[clone == "CA", cell]) expect_true(off)   # CA: the chr21 gain
    co = plot_cell_tracks(old, cc, raster = FALSE, bin = 5e6)[[1]]
    lo = ggplot2::layer_data(co, pc_layer_of(co, "GeomPoint"))
    g2 = tr$genome[chrom == "chr2"]
    # chr2's points: window midpoints from its offset to half a window past its end (chr3's first is a full window on)
    yo = lo$y[lo$x > g2$offset & lo$x < g2$offset + g2$len + 2.5e6]
    lr = tr$depth[cell == cc & size == 5e6 & chrom == "chr2", log2]
    expect_length(yo, length(lr))
    expect_identical(unique(f[chrom == "chr2", base]), 2)
    top = attr(tr, "cn_max") + 0.6
    c_old = if (off) 0.8 else 1
    expect_equal(sort(yo), sort(pmin(2 * 2^(lr / c_old), top)))
    if (off) {
      expect_false(isTRUE(all.equal(sort(yo), sort(pmin(2 * 2^lr, top)))))
      cn = plot_cell_tracks(tr, cc, raster = FALSE, bin = 5e6)[[1]]
      expect_equal(lo$y, ggplot2::layer_data(cn, pc_layer_of(cn, "GeomPoint"))$y)
    }
  }
  expect_true(any(cells %in% res$assignments[clone == "CA", cell]))
  # the recovered contrast per clone: the median ratio on segments off the baseline, 1 for a clone without one
  oc = lasco:::old_contrast
  fo = data.table(clone = c("A", "A", "A", "B", NA), cn = c(3, 1, 2, 2, 3), base = 2,
                  log2_exp = c(0.8 * log2(3 / 2), 0.7 * log2(1 / 2), 0, 0, log2(3 / 2)))
  expect_equal(oc(fo), c(0.75, 0.75, 0.75, 1, 1))
  expect_identical(oc(fo[, !"log2_exp"]), rep(1, 5))
})

test_that("bin = \"auto\" picks the window size by the fragment count; a number forces it", {
  sz = c(1e6, 5e6, 1e7)
  pb = lasco:::pick_bin
  expect_identical(pb("auto", 1e5, sz), 1e6)
  expect_identical(pb("auto", 99999, sz), 5e6)
  expect_identical(pb("auto", 2e4, sz), 5e6)
  expect_identical(pb("auto", 19999, sz), 1e7)
  expect_identical(pb("auto", NA, sz), 5e6)                  # unknown fragment count
  expect_identical(pb("auto", 1e4, c(1e6, 5e6)), 5e6)        # tracks without 10 Mb windows: the nearest size
  expect_identical(pb("auto", 2e5, c(5e6, 1e7)), 5e6)
  expect_identical(pb(1e7, 2e5, sz), 1e7)
  expect_error(pb(2e6, 2e5, sz), "`bin` must be \"auto\" or one of the window sizes")
  expect_error(pb("big", 2e5, sz), "`bin` must be")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1]
  tr = cell_tracks(feat, res, cells = cb, bins = c(1e6, 5e6, 1e7))
  nf = tr$meta$n_frag
  want = if (nf >= 1e5) 1e6 else if (nf >= 2e4) 5e6 else 1e7
  p = plot_cell_tracks(tr, cb, raster = FALSE)
  expect_match(p[[1]]$labels$title, sprintf("%g Mb bins$", want / 1e6))
  pt = pc_layer_of(p[[1]], "GeomPoint")
  expect_identical(nrow(ggplot2::layer_data(p[[1]], pt)), nrow(tr$depth[size == want]))
  # one window size per figure: 1 Mb depth with the BAF at agg (not below it), named in the title
  p1 = plot_cell_tracks(tr, cb, raster = FALSE, bin = 1e6)
  expect_match(p1[[1]]$labels$title, "1 Mb bins (BAF 5 Mb)", fixed = TRUE)
  expect_identical(nrow(ggplot2::layer_data(p1[[1]], pt)), nrow(tr$depth[size == 1e6]))
  expect_identical(nrow(ggplot2::layer_data(p1[[2]], pc_layer_of(p1[[2]], "GeomPoint"))), nrow(tr$baf[size == 5e6 & n_hap >= 3]))
  p10 = plot_cell_tracks(tr, cb, raster = FALSE, bin = 1e7)
  expect_identical(nrow(ggplot2::layer_data(p10[[2]], pc_layer_of(p10[[2]], "GeomPoint"))), nrow(tr$baf[size == 1e7 & n_hap >= 3]))
  expect_error(plot_cell_tracks(tr, cb, bin = 2e6), "`bin` must be")
  # tracks with the default bins (1 Mb and agg): "auto" chooses among those
  t0 = cell_tracks(feat, res, cells = cb)
  expect_match(plot_cell_tracks(t0, cb, raster = FALSE)[[1]]$labels$title,
               sprintf("%g Mb bins", lasco:::pick_bin("auto", nf, c(1e6, 5e6)) / 1e6))
  expect_error(plot_cell_tracks(t0, cb, bin = 1e7), "`bin` must be")
  # point size grows as the number of points shrinks (a genome of 1 Mb windows, of 5 Mb, of 10 Mb)
  ps = lasco:::track_point_size
  expect_lt(ps(3000), ps(600))
  expect_lt(ps(600), ps(300))
  expect_identical(ggplot2::layer_data(p1[[1]], pt)$size[1], ps(nrow(tr$depth[size == 1e6])))
})

test_that("the copy-number axis ends at the highest call of the result: at least 4, at most 8", {
  ax = lasco:::cn_axis_max
  expect_identical(ax(c(2, 3)), 4)
  expect_identical(ax(4), 4)
  expect_identical(ax(6), 6)
  expect_identical(ax(12), 8)
  expect_identical(ax(numeric()), 4)
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1:2]
  # the highest call of this result: 2:1 (3 copies) -> an axis to 4
  expect_identical(attr(cell_tracks(feat, res, cells = cb), "cn_max"), 4)
  # a 4:2 in a clone none of the plotted cells belongs to sets the axis of every cell's plot
  r6 = res; r6$segments = copy(res$segments)[clone == "CA" & chrom == "chr8", state := "4:2"]
  expect_identical(attr(cell_tracks(feat, r6, cells = cb), "cn_max"), 6)
  # not capped at the run's max_cn (a clone with a baseline above 2 can be called above it)
  r6$params = list(tumour = list(max_cn = 5))
  expect_identical(attr(cell_tracks(feat, r6, cells = cb), "cn_max"), 6)
  r12 = res; r12$segments = copy(res$segments)[clone == "CA" & chrom == "chr8", state := "9:3"]
  expect_identical(attr(cell_tracks(feat, r12, cells = cb), "cn_max"), 8)
  # normal mode: the nominal states of the events (an amp, 3:1)
  ev = data.table(cell = cb[1], chrom = "chr21", start = 0, end = 2e7, state = "amp", top_region = "chr21", score = 5,
                  level = "cell", top_class = "chrom", n_regions = 1L)
  expect_identical(attr(cell_tracks(feat, new_lasco("normal", cells = res$cells, regions = res$regions, events = ev),
                                    cells = cb[2], orient = "pseudobulk"), "cn_max"), 4)
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  yr = function(p) ggplot2::ggplot_build(p[[1]])$layout$panel_params[[1]]$y.range
  tr = cell_tracks(feat, res, cells = cb)
  expect_equal(yr(plot_cell_tracks(tr, cb[1], raster = FALSE)), c(-0.15, 4.75))
  expect_equal(yr(plot_cell_tracks(tr, cb[1], raster = FALSE, cn_max = 6)), c(-0.15, 6.75))
  expect_error(plot_cell_tracks(tr, cb[1], cn_max = "big"), "`cn_max` must be NULL or one number")
  # tracks of earlier versions: the highest copy number of their segments, at least 4
  expect_equal(yr(plot_cell_tracks(pc_old_tracks(tr), cb[1], raster = FALSE)), c(-0.15, 4.75))
  # points above the axis are drawn on its top edge
  t2 = copy(tr)
  t2$depth = copy(tr$depth)[cell == cb[1] & chrom == "chr2", log2 := 3]
  p2 = plot_cell_tracks(t2, cb[1], raster = FALSE)[[1]]
  d = ggplot2::layer_data(p2, pc_layer_of(p2, "GeomPoint"))
  expect_equal(max(d$y), 4.6)
})

test_that("the copy-number style: depth on the copy-number scale, colours by the call, faded when not confirmed", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_result(feat)
  ca = res$assignments[clone == "CA", cell][1]
  cb = res$assignments[clone == "CB", cell]
  cb_conf = intersect(cb, res$calls[source == "confirmed", cell])[1]
  cb_inh = intersect(cb, res$calls[source == "inherited", cell])[1]
  tr = cell_tracks(feat, res, cells = c(ca, cb_conf, cb_inh))
  pal = lasco:::track_total_colours()
  mpal = lasco:::track_minor_colours()
  # depth points: base * 2^(log2 / c) of the segment under them (CA: c 0.8; base 2, 1 on the male chrX against the
  # reference pool), squished onto the top of the axis (4 + 0.6)
  p = plot_cell_tracks(tr, ca, raster = FALSE, bin = 5e6)
  pt = pc_layer_of(p[[1]], "GeomPoint")
  d = as.data.table(ggplot2::layer_data(p[[1]], pt))
  dd = tr$depth[cell == ca & size == 5e6]
  fa = tr$fit[cell == ca]
  expect_identical(unique(fa[chrom == "chrX", base]), 1)
  expect_equal(d$y, pmin(fa$base[match(dd$chrom, fa$chrom)] * 2^(dd$log2 / 0.8), 4.6))
  # CA's chr21 2:1 (3 copies) is a clone segment without a call in the cell: the faded colour of +1; elsewhere the grey
  x21 = tr$genome[chrom == "chr21", c(offset, offset + len)]
  expect_true(all(d[x > x21[1] & x < x21[2], colour] == pal[["1f"]]))
  expect_true(all(d[x < x21[1], colour] == pal[["0"]]))
  expect_identical(unname(pal[["0"]]), "#9E9E9E")
  # the fitted copy number: a line at 3 copies on chr21, labelled with its state
  sg = as.data.table(ggplot2::layer_data(p[[1]], pc_layer_of(p[[1]], "GeomSegment")))
  expect_true(any(abs(sg$y - 3) < 1e-9 & sg$x >= x21[1] & sg$xend <= x21[2]))
  lb = ggplot2::layer_data(p[[1]], pc_layer_of(p[[1]], "GeomText"))
  expect_true("2:1" %in% lb$label)
  # a confirmed call keeps its colour; the inherited one is lighter. CB chr1 2:0: the total at the baseline (grey in
  # both), the minor-allele strip black (LOH) when confirmed and lighter when inherited
  strip_fill = function(cc) {
    p = plot_cell_tracks(tr, cc, raster = FALSE)
    s = as.data.table(ggplot2::layer_data(p[[3]], 1))
    x1 = tr$genome[chrom == "chr1", offset + len / 2]
    s[xmin <= x1 & xmax > x1, fill]
  }
  expect_identical(strip_fill(cb_conf), unname(mpal[["0"]]))
  expect_identical(strip_fill(cb_inh), unname(mpal[["0f"]]))
  # no strip on the haploid chrX
  s = as.data.table(ggplot2::layer_data(plot_cell_tracks(tr, cb_conf, raster = FALSE)[[3]], 1))
  xx = tr$genome[chrom == "chrX", offset + len / 2]
  expect_identical(nrow(s[xmin <= xx & xmax > xx]), 0L)
  # BAF: the expected major and minor fractions (mirrored), a guide at 0.5
  pb = plot_cell_tracks(tr, cb_conf, raster = FALSE)[[2]]
  fl = ggplot2::layer_data(pb, pc_layer_of(pb, "GeomSegment"))
  expect_true(all(c(0.95, 0.05) %in% round(fl$y, 6)))
  # normal mode: an event on the cell's whole-chromosome neutral row; one fitted line at each position
  ev = data.table(cell = ca, chrom = "chr21", start = 0, end = 1e7, state = "gain", top_region = "chr21", score = 5,
                  level = "cell", top_class = "chrom", n_regions = 1L)
  nt = cell_tracks(feat, new_lasco("normal", cells = res$cells, regions = res$regions, events = ev), cells = ca,
                   orient = "pseudobulk")
  pn = plot_cell_tracks(nt, ca, raster = FALSE)[[1]]
  sn = as.data.table(ggplot2::layer_data(pn, pc_layer_of(pn, "GeomSegment")))
  o21 = nt$genome[chrom == "chr21", offset]
  ev_x = c(o21 + nt$fit[source == "confirmed", start], o21 + nt$fit[source == "confirmed", end])
  expect_identical(nrow(sn[abs(y - 3) < 1e-9]), 1L)
  expect_equal(c(sn[abs(y - 3) < 1e-9, x], sn[abs(y - 3) < 1e-9, xend]), ev_x)
  expect_identical(nrow(sn[abs(y - 2) < 1e-9 & x < ev_x[2] & xend > ev_x[1]]), 0L)   # no neutral line under the event
  expect_true(any(abs(sn$y - 2) < 1e-9 & abs(sn$x - ev_x[2]) < 1e-6))                 # the rest of chr21 at 2
  # whole-chromosome events (no coordinates) at 1 Mb: many more windows under two segments (the event and the neutral
  # row) than the fit has rows; every window keyed to the event, drawn at its copy number's scale
  wc = c("chr1", "chr2", "chr8")
  evw = data.table(cell = ca, chrom = wc, start = NA_real_, end = NA_real_, state = c("gain", "loss", "cnloh"),
                   top_region = wc, score = 5, level = "cell", top_class = "chrom", n_regions = 1L)
  wt = cell_tracks(feat, new_lasco("normal", cells = res$cells, regions = res$regions, events = evw), cells = ca,
                   orient = "pseudobulk")
  n_under = nrow(wt$depth[size == 1e6 & chrom %in% wc])
  expect_gt(n_under, nrow(wt$fit))
  pw = plot_cell_tracks(wt, ca, raster = FALSE, bin = 1e6)
  for (i in 1:3) expect_s3_class(ggplot2::ggplot_build(pw[[i]]), "ggplot_built")
  dw = wt$depth[size == 1e6]
  kw = lasco:::seg_under(dw, wt$fit)
  expect_identical(nrow(kw), nrow(dw))
  expect_identical(wt$fit$label[kw$k_[dw$chrom == "chr1"]], rep("gain", sum(dw$chrom == "chr1")))
  expect_identical(wt$fit$label[kw$k_[dw$chrom == "chr2"]], rep("loss", sum(dw$chrom == "chr2")))
  # one fitted line on each of these chromosomes, at the event's copy number (the neutral row is not drawn under it)
  sw = as.data.table(ggplot2::layer_data(pw[[1]], pc_layer_of(pw[[1]], "GeomSegment")))
  for (k in seq_along(wc)) {
    gk = wt$genome[chrom == wc[k]]
    yk = sw[x < gk$offset + gk$len & xend > gk$offset, y]
    expect_identical(length(yk), 1L, info = wc[k])
    expect_equal(yk, c(3, 1, 2)[k], info = wc[k])
  }
  # the colours are the heatmap's keys
  expect_identical(lasco:::hm_total_key(c(0, 1, 2, 3, 9), c(2L, 2L, 2L, 1L, 2L)), c("-2", "-1", "0", "2", "6"))
  expect_identical(lasco:::hm_minor_key(c(0, 1, 3, 0), c(2L, 2L, 2L, 1L)), c("0", "1", "2", "1"))
})

test_that("plot_cells_pdf puts one legend on each page of the copy-number style", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1:3]
  tr = cell_tracks(feat, res, cells = cb)
  pages = list()
  real_page = lasco:::track_page
  local_mocked_bindings(track_page = function(ps, per_page, legend) { p = real_page(ps, per_page, legend); pages[[length(pages) + 1]] <<- p; p })
  f = tempfile(fileext = ".pdf")
  plot_cells_pdf(tr, f, per_page = 2, raster = FALSE)
  expect_gt(file.size(f), 0)
  expect_length(pages, 2L)
  lg = pages[[1]][[3]]                                       # two cells, then the legend
  expect_s3_class(lg, "ggplot")
  expect_identical(lg$scales$get_scales("colour")$labels, lasco:::hm_total_labels(8))
  expect_identical(lg$scales$get_scales("fill")$labels, lasco:::hm_minor_labels())
  expect_s3_class(ggplot2::ggplot_build(lg), "ggplot_built")
  # the last page holds one cell: the legend right under it, the free space below the legend (the cell keeps its height)
  p2 = pages[[2]]
  expect_s3_class(p2[[1]], "patchwork")
  expect_identical(p2[[2]]$scales$get_scales("colour")$labels, lasco:::hm_total_labels(8))
  expect_s3_class(p2[[3]], "spacer")
  expect_equal(p2$patches$layout$heights, c(1, 0.06, 1))
  expect_equal(pages[[1]]$patches$layout$heights, c(1, 1, 0.06))
  # the classic style: the pages of 0.2.2, without the legend
  pages = list()
  plot_cells_pdf(tr, f, per_page = 2, raster = FALSE, style = "classic")
  expect_length(pages, 0L)
})

test_that("ylim_log2 with the cn style: one message per call, also through plot_cells_pdf()", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1:3]
  tr = cell_tracks(feat, res, cells = cb)
  msg = "ylim_log2 applies to style = \"classic\" only; the cn style's axis is set by cn_max"
  expect_message(plot_cell_tracks(tr, cb[1], raster = FALSE, ylim_log2 = c(-3, 3)), msg, fixed = TRUE)
  expect_no_message(plot_cell_tracks(tr, cb[1], raster = FALSE))
  expect_no_message(plot_cell_tracks(tr, cb[1], raster = FALSE, style = "classic", ylim_log2 = c(-3, 3)))
  n = 0L
  f = tempfile(fileext = ".pdf")
  withCallingHandlers(plot_cells_pdf(tr, f, cells = cb, per_page = 2, raster = FALSE, ylim_log2 = c(-3, 3)),
                      message = function(m) {
                        if (grepl("ylim_log2", conditionMessage(m), fixed = TRUE)) n <<- n + 1L
                        invokeRestart("muffleMessage")
                      })
  expect_identical(n, 1L)
  expect_gt(file.size(f), 0)
  expect_no_message(plot_cells_pdf(tr, f, cells = cb[1], raster = FALSE, style = "classic", ylim_log2 = c(-3, 3)))
})

test_that("clone_tracks and plot_clone_tracks draw a clone pseudobulk from a tumour-mode result", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  res = pc_tumour_run()
  ct = clone_tracks(res)
  expect_s3_class(ct, "clone_tracks")
  expect_setequal(names(ct), c("depth", "baf", "fit", "meta", "genome"))
  sg = as.data.table(res$segments)
  expect_setequal(ct$meta$clone, unique(sg$clone))
  expect_identical(names(ct$fit), c("clone", "chrom", "start", "end", "state", "cn", "label", "source", "ploidy", "base",
                                    "log2_exp", "f_exp", "contrast", "baseline"))
  expect_identical(nrow(ct$fit), nrow(sg))
  prof = as.data.table(res$profiles)
  expect_identical(nrow(ct$depth), nrow(prof))
  expect_equal(ct$depth$log2, prof$log2)
  # the expected major fraction of the state, attenuated by the clone's a; NA on haploid chromosomes
  cl = as.data.table(res$clones)
  f = ct$fit[ploidy == 2L & cn > 0]
  a_ = cl$a[match(f$clone, cl$clone)]
  expect_equal(f$f_exp, 0.5 + a_ * (nA_of(f$state) / f$cn - 0.5))
  expect_true(all(is.na(ct$fit[ploidy == 1L, f_exp])))
  expect_equal(ct$fit$contrast, cl$c[match(ct$fit$clone, cl$clone)])
  expect_identical(attr(ct, "cn_max"), lasco:::cn_axis_max(max(nA_of(sg$state) + nB_of(sg$state))))
  # the same from the written run directory
  out = file.path(tempdir(), "plotcells_clone_tracks_run")
  unlink(out, recursive = TRUE)
  write_lasco(res, out)
  expect_equal(clone_tracks(out), ct)
  expect_identical(clone_tracks(res, clones = ct$meta$clone[1])$meta$clone, ct$meta$clone[1])
  expect_error(clone_tracks(res, clones = "nope"), "without segments or profiles")
  expect_output(print(ct), sprintf("<clone_tracks> %d clones: %s", nrow(ct$meta), paste(ct$meta$clone, collapse = ", ")),
                fixed = TRUE)
  # the plot: one window size, the BAF of windows with min_hap votes, one expected line per diploid segment
  k = ct$meta[normal == FALSE, clone][1]
  p = plot_clone_tracks(ct, k, raster = FALSE)
  expect_s3_class(p, "patchwork")
  expect_match(p[[1]]$labels$title, sprintf("Clone %s pseudobulk", k), fixed = TRUE)
  expect_match(p[[1]]$labels$title, "1 Mb bins", fixed = TRUE)
  bp = as.data.table(ggplot2::layer_data(p[[2]], pc_layer_of(p[[2]], "GeomPoint")))
  expect_identical(nrow(bp), nrow(ct$baf[clone == k & n_hap >= 50]))
  bl = ggplot2::layer_data(p[[2]], pc_layer_of(p[[2]], "GeomSegment"))
  expect_identical(nrow(bl), nrow(ct$fit[clone == k & !is.na(f_exp)]))       # not mirrored
  expect_identical(nrow(ggplot2::layer_data(plot_clone_tracks(ct, k, raster = FALSE, min_hap = 0)[[2]], pc_layer_of(p[[2]], "GeomPoint"))),
                   nrow(ct$baf[clone == k]))
  for (i in 1:3) expect_s3_class(ggplot2::ggplot_build(p[[i]]), "ggplot_built")
  expect_error(plot_clone_tracks(ct, "nope"), "clone not in the tracks")
  # a clone with ploidy baseline 3: the segments' base is the profile's base x 3 / 2, the expected log2 follows it,
  # and the depth points sit at base * 2^(log2 / c)
  r3 = res
  r3$clones = copy(as.data.table(res$clones))
  if (!"baseline" %in% names(r3$clones)) r3$clones[, baseline := NA_real_]
  r3$clones[clone == k, baseline := 3]
  c3 = clone_tracks(r3)
  pf = as.data.table(res$profiles)[clone == k]
  if (!"base" %in% names(pf)) pf[, base := 2]
  pb = pf[, .(pbase = as.numeric(base[1])), by = chrom]
  f3 = c3$fit[clone == k]
  expect_equal(f3$base, pb$pbase[match(f3$chrom, pb$chrom)] * 3 / 2)
  expect_identical(unique(f3$baseline), 3)
  ck = cl$c[cl$clone == k]
  expect_equal(f3$log2_exp, ck * log2(pmax(f3$cn, 0.2) / f3$base))
  expect_equal(c3$fit[clone != k], ct$fit[clone != k])                   # the other clones unchanged
  expect_match(plot_clone_tracks(c3, k, raster = FALSE)[[1]]$labels$title, "baseline 3", fixed = TRUE)
  p3 = plot_clone_tracks(c3, k, raster = FALSE)[[1]]
  y3 = ggplot2::layer_data(p3, pc_layer_of(p3, "GeomPoint"))$y
  d3 = c3$depth[clone == k]
  top = attr(c3, "cn_max") + 0.6
  expect_equal(sort(y3), sort(pmin(pb$pbase[match(d3$chrom, pb$chrom)] * 3 / 2 * 2^(d3$log2 / ck), top)))
  f = tempfile(fileext = ".pdf")
  plot_clones_pdf(ct, f, raster = FALSE)
  expect_gt(file.size(f), 0)
  expect_error(plot_clones_pdf(ct, f, clones = "nope"), "not in the tracks")
  # a normal-mode result, or one without profiles: a clear error
  feat = pc_features()
  expect_error(clone_tracks(new_lasco("normal", cells = res$cells, regions = res$regions)), "needs a tumour-mode result")
  expect_error(clone_tracks(pc_result(feat)), "clone segments and clone profiles")
})

test_that("cells and clones without any BAF window plot in both styles", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  feat = pc_features()
  res = pc_result(feat)
  cb = res$assignments[clone == "CB", cell][1]
  tr = cell_tracks(feat, res, cells = cb, bins = c(1e6, 5e6, 1e7))
  tr$baf = tr$baf[0]
  for (st in c("cn", "classic")) {
    p = plot_cell_tracks(tr, cb, raster = FALSE, style = st)
    for (i in 1:3) expect_s3_class(ggplot2::ggplot_build(p[[i]]), "ggplot_built")
  }
  # the title names the BAF size the tracks would have had
  expect_match(plot_cell_tracks(tr, cb, raster = FALSE, bin = 1e6)[[1]]$labels$title, "1 Mb bins (BAF 5 Mb)", fixed = TRUE)
  expect_false(grepl("BAF", plot_cell_tracks(tr, cb, raster = FALSE, bin = 1e7)[[1]]$labels$title))
  # tracks of earlier versions without BAF rows (no `size` column)
  old = pc_old_tracks(cell_tracks(feat, res, cells = cb))
  old$baf = old$baf[0]
  expect_s3_class(ggplot2::ggplot_build(plot_cell_tracks(old, cb, raster = FALSE)[[2]]), "ggplot_built")
  ct = clone_tracks(pc_tumour_run())
  ct$baf = ct$baf[0]
  p = plot_clone_tracks(ct, ct$meta$clone[1], raster = FALSE)
  for (i in 1:3) expect_s3_class(ggplot2::ggplot_build(p[[i]]), "ggplot_built")
})

test_that("plot_cells.R: --style, --bin and the clone profiles of a tumour run", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  script = system.file("scripts", "plot_cells.R", package = "lasco")
  rs = file.path(R.home("bin"), "Rscript")
  run = function(...) suppressWarnings(system2(rs, c(script, ...), stdout = TRUE, stderr = TRUE))
  res = pc_tumour_run()
  rd = file.path(tempdir(), "plotcells_cli_tum_run")
  unlink(rd, recursive = TRUE)
  write_lasco(res, rd)
  ff = file.path(tempdir(), "plotcells_cli_tum_features.rds")
  saveRDS(pc_features(), ff)
  tr = cell_tracks(pc_features(), res, cells = res$cells$cell[1:2])
  tf = file.path(tempdir(), "plotcells_cli_tum_tracks.rds")
  saveRDS(tr, tf)
  cl = shQuote(paste(res$cells$cell[1:2], collapse = ";"))
  od = file.path(tempdir(), "plotcells_cli_tum_out")
  unlink(od, recursive = TRUE)
  log = run("--run", rd, "--features", ff, "--out", od, "--cells", cl, "--cores", "1", "--heatmap", "off", "--bin", "1e6",
            "--save-tracks")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  # the script asks cell_tracks() for 1, 5 and 10 Mb windows (the default bins of cell_tracks() give 1 Mb and agg)
  expect_setequal(unique(readRDS(file.path(od, "tracks.rds"))$depth$size), c(1e6, 5e6, 1e7))
  expect_true(file.exists(file.path(od, "clone_profiles.pdf")))
  expect_true(any(grepl(sprintf("clone_profiles.pdf: %d clones", length(unique(res$segments$clone))), log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_identical(readChar(file.path(od, "clone_profiles.pdf"), 4L, useBytes = TRUE), "%PDF")
  # --clone-profiles off, --style classic
  od2 = file.path(tempdir(), "plotcells_cli_tum_out2")
  unlink(od2, recursive = TRUE)
  log = run("--run", rd, "--tracks", tf, "--out", od2, "--cores", "1", "--heatmap", "off", "--clone-profiles", "off",
            "--style", "classic")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_false(file.exists(file.path(od2, "clone_profiles.pdf")))
  expect_gt(nrow(fread(file.path(od2, "cells.tsv"))), 0)
  bad = list(list(args = c("--style", "fancy"), msg = "--style must be cn or classic"),
             list(args = c("--bin", "big"), msg = "--bin must be auto or a window size (bp)"),
             list(args = c("--bin", "-5"), msg = "--bin must be auto or a window size (bp)"),
             list(args = c("--clone-profiles", "maybe"), msg = "--clone-profiles must be on or off"),
             list(args = c("--bin", "2e6", "--tracks", tf, "--out", od2), msg = "--bin 2000000 is not a window size of the tracks"),
             list(args = c("--bin", "1e7", "--tracks", tf, "--out", od2), msg = "--bin 10000000 is not a window size of the tracks (1000000, 5000000)"),
             list(args = c("--bin"), msg = "--bin needs a value"))
  for (b in bad) {
    log = run("--run", rd, b$args)
    expect_false(is.null(attr(log, "status")), info = b$msg)
    expect_true(any(grepl(b$msg, log, fixed = TRUE)), info = paste(b$msg, paste(log, collapse = "\n")))
    expect_true(any(grepl("Usage: plot_cells.R --run", log, fixed = TRUE)), info = b$msg)
  }
  # without --tracks a size the tracks will not have stops before anything is read or computed (1 Mb, --agg and the
  # 5 and 10 Mb the script asks for); --agg makes its size valid
  od3 = file.path(tempdir(), "plotcells_cli_tum_out3")
  unlink(od3, recursive = TRUE)
  log = run("--run", rd, "--features", ff, "--out", od3, "--bin", "2e6")
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("--bin 2000000 is not a window size of the tracks (1000000, 5000000, 10000000)", log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_false(any(grepl("reading features", log, fixed = TRUE)))
  expect_false(dir.exists(od3))
  log = run("--run", rd, "--features", ff, "--out", od3, "--cells", cl, "--cores", "1", "--heatmap", "off",
            "--clone-profiles", "off", "--agg", "2e6", "--bin", "2e6")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(file.exists(file.path(od3, "cells.tsv")))
})
