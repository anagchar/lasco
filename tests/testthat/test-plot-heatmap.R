# test-plot-heatmap.R: copy-number heatmap (R/plot_heatmap.R) on a small hand-made tumour result: clone C2 (6 cells
# and an assigned cell that fails QC; chr1 gain 2:1 on its first half, chr2 CN-LOH 2:0), clone C1 (3 cells; chr2 loss
# 1:0 on its first half, chrX 2:0 on a haploid chrX), normal clone N0 (3 cells), one unassigned and one doublet-like cell.

hm_result = function(mode = "tumour") {
  chroms = data.table(chrom = c("chr1", "chr2", "chrX"), len = c(100e6, 80e6, 60e6))
  regs = chroms[, .(region = chrom, class = "chrom", sd_class = "chrom", chrom, start = 0, end = len, n_bins = 100L,
                    n_use = 100L, eligible = TRUE, null_region = TRUE, allelic_ok = chrom != "chrX")]
  seg = rbindlist(list(
    data.table(clone = "C2", chrom = c("chr1", "chr1", "chr2", "chrX"), start = c(0, 50e6, 0, 0), end = c(50e6, 100e6, 80e6, 60e6),
               state = c("1:2", "1:1", "2:0", "1:0")),
    data.table(clone = "C1", chrom = c("chr1", "chr2", "chr2", "chrX"), start = c(0, 0, 40e6, 0), end = c(100e6, 40e6, 80e6, 60e6),
               state = c("1:1", "1:0", "1:1", "2:0")),
    data.table(clone = "N0", chrom = c("chr1", "chr2", "chrX"), start = 0, end = c(100e6, 80e6, 60e6), state = c("1:1", "1:1", "1:0"))))
  seg[, `:=`(n_win = 10L, nA = 0L, nB = 0L, cn = nA_of(state) + nB_of(state), log2 = 0, f = 0.5, llr = 0, confident = TRUE,
             ploidy = fifelse(chrom == "chrX", 1L, 2L))]
  a = paste0("a", 1:6); b = paste0("b", 1:3); n = paste0("n", 1:3)
  cells = data.table(cell = c(a, b, n, "u1", "d1", "q1"), qc = c(rep(TRUE, 14), FALSE),
                     n_frag = c(60e3, 50e3, 40e3, 30e3, 20e3, 10e3, 9e3, 8e3, 7e3, 3e3, 5e3, 4e3, 6e3, 6e3, 6e3))
  asg = data.table(cell = cells$cell, clone = c(rep("C2", 6), rep("C1", 3), rep("N0", 3), "C2", "C1", "C2"),
                   assigned = c(rep(TRUE, 12), FALSE, FALSE, TRUE), doublet_like = c(rep(FALSE, 13), TRUE, FALSE))
  mk = function(cell, chrom, start, end, state, source, reportable = TRUE, level = "cell")
    data.table(cell, region = sprintf("seg|x|%s:%.0f-%.0f", chrom, start, end), class = "segment", chrom, start, end, state,
               score = 1, thr = 1, called = source == "confirmed", level, source, reportable)
  # C2 cells: a1, a3, a5 confirm both events; a2, a4, a6 only inherit them
  src = rep(c("confirmed", "inherited"), 3)
  calls = rbindlist(list(
    mk(a, "chr1", 0, 50e6, "gain", src), mk(a, "chr2", 0, 80e6, "cnloh", src),
    mk(b, "chr2", 0, 40e6, "loss", "confirmed"), mk(b, "chrX", 0, 60e6, "gain", c("confirmed", "inherited", "inherited")),
    mk("u1", "chr1", 0, 50e6, "gain", "inherited"), mk("d1", "chr2", 0, 40e6, "loss", "confirmed"),
    mk("q1", "chr1", 0, 50e6, "gain", "confirmed"),
    mk("a1", "chr1", 50e6, 100e6, "gain", "confirmed", reportable = FALSE),          # not reportable: left out
    mk("C2", "chr1", 0, 50e6, "gain", "cell", level = "clone")))                     # clone level: left out
  clones = data.table(clone = c("C1", "C2", "N0"), n_cells = c(4L, 7L, 3L), normal = c(FALSE, FALSE, TRUE))
  new_lasco(mode, cells = cells, regions = regs, calls = calls, assignments = asg, segments = if (mode == "tumour") seg,
            clones = clones)
}

# the fill at genome position x on row y: of the last rectangle of a layer drawn there (layer data of a built ggplot;
# a strip, in the lower part of a row, never covers the row's centre)
fill_at = function(p, layer, x, y) {
  d = ggplot2::layer_data(p, layer)
  toupper(utils::tail(d$fill[d$xmin <= x & d$xmax > x & d$ymin < y & d$ymax > y], 1))
}
# the strip rectangles of a layer (30 % of the drawn row height, 1 - the row gap)
strip_of = function(p, layer, gap = 0) {
  d = ggplot2::layer_data(p, layer)
  d[abs(d$ymax - d$ymin - 0.3 * (1 - gap)) < 1e-9, ]
}
# index of the first layer of a ggplot whose geom is `geom`
layer_of = function(p, geom = "GeomRect") which(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1)))[1]
# the colours of the segment layers of a ggplot, and the data of the segment layer of colour `col` (the strip line)
seg_cols = function(p) unlist(lapply(which(vapply(p$layers, function(l) inherits(l$geom, "GeomSegment"), logical(1))),
                                     function(i) unique(ggplot2::layer_data(p, i)$colour)))
line_of = function(p, col = "white") {
  i = which(vapply(seq_along(p$layers), function(i) inherits(p$layers[[i]]$geom, "GeomSegment") &&
                     identical(unique(ggplot2::layer_data(p, i)$colour), col), logical(1)))
  if (length(i)) ggplot2::layer_data(p, i[1])
}
n_rect_layers = function(p) sum(vapply(p$layers, function(l) inherits(l$geom, "GeomRect"), logical(1)))

test_that("cn_heatmap_data, clone level: clones by assigned cells with the normal clone last, major / minor, haploid chrX", {
  res = hm_result()
  hd = cn_heatmap_data(res)
  expect_s3_class(hd, "cn_heatmap_data")
  expect_identical(hd$level, "clone")
  expect_identical(hd$rows$row, c("C2", "C1", "N0"))
  expect_identical(hd$rows$n_cells, c(7L, 3L, 3L))            # assigned in `assignments` (q1 too), not u1 or d1
  s = hd$segments
  expect_identical(names(s), c("row", "chrom", "start", "end", "major", "minor", "ploidy", "faded"))
  expect_equal(unlist(s[row == "C2" & chrom == "chr1" & start == 0, .(major, minor)]), c(major = 2, minor = 1))  # "1:2"
  expect_identical(unique(s[chrom == "chrX", ploidy]), 1L)
  expect_identical(unique(s[chrom != "chrX", ploidy]), 2L)
  expect_false(any(s$faded))
  expect_identical(hd$genome$chrom, c("chr1", "chr2", "chrX"))
  expect_equal(hd$genome$len, c(100e6, 80e6, 60e6))
  expect_output(print(hd), "<cn_heatmap_data> clone level, 3 rows")
  # haploid: overrides the segments' ploidy, and is the only source without it
  expect_identical(unique(cn_heatmap_data(res, haploid = character())$segments$ploidy), 2L)
  r2 = res; r2$segments = copy(res$segments)[, ploidy := NULL]
  expect_identical(unique(cn_heatmap_data(r2)$segments$ploidy), 2L)
  expect_identical(unique(cn_heatmap_data(r2, haploid = "chrX")$segments[chrom == "chrX", ploidy]), 1L)
  # a run directory reads with read_lasco()
  d = file.path(tempdir(), "heatmap_run")
  dir.create(d, showWarnings = FALSE)
  saveRDS(res, file.path(d, "result.rds"))
  expect_equal(cn_heatmap_data(d), hd)
})

test_that("cn_heatmap_data, cell level: groups, filters, faded inherited calls and the order within groups", {
  res = hm_result()
  hd = cn_heatmap_data(res, level = "cell")
  r = hd$rows
  # q1 fails QC; groups: C2, C1, N0 (normal last), unassigned, doublet-like
  expect_false("q1" %in% r$row)
  expect_identical(rle(r$group)$values, c("C2", "C1", "N0", "unassigned", "doublet-like"))
  expect_identical(r[group == "unassigned", row], "u1")
  expect_identical(r[group == "doublet-like", row], "d1")
  # N0 cells have no calls: by decreasing n_frag
  expect_identical(r[group == "N0", row], c("n2", "n3", "n1"))
  # C2: cells with the same call profile are next to each other
  c2 = r[group == "C2", row]
  expect_setequal(c2, paste0("a", 1:6))
  expect_identical(length(rle(c2 %in% c("a1", "a3", "a5"))$lengths), 2L)
  s = hd$segments
  expect_identical(nrow(s), 6L * 2L + 3L * 2L + 2L)            # reportable cell-level calls of the kept cells
  expect_identical(s[faded == TRUE, .N], 3L * 2L + 2L + 1L)    # inherited: a2, a4, a6 (two each), b2, b3 (chrX), u1
  expect_equal(unlist(s[row == "a1" & chrom == "chr2", .(major, minor, ploidy)]), c(major = 2, minor = 0, ploidy = 2))
  expect_equal(unlist(s[row == "b1" & chrom == "chrX", .(major, minor, ploidy)]), c(major = 2, minor = 0, ploidy = 1))
  # the unassigned cell carries its best clone's state
  expect_equal(unlist(s[row == "u1", .(major, minor, faded)]), c(major = 2, minor = 1, faded = 1))
  expect_true(all(diff(s$end - s$start) <= 0))                 # longer calls first
  expect_output(print(hd), "groups: C2 6, C1 3, N0 3, unassigned 1, doublet-like 1")
  # filters: min_frag on n_frag, cells
  h2 = cn_heatmap_data(res, level = "cell", min_frag = 20e3)
  expect_setequal(h2$rows$row, paste0("a", 1:5))
  h3 = cn_heatmap_data(res, level = "cell", cells = c("b1", "n1"))
  expect_identical(h3$rows$row, c("b1", "n1"))
  expect_error(cn_heatmap_data(res, level = "cell", cells = "zz"), "1 cells are not in the result")
  expect_error(cn_heatmap_data(res, level = "cell", min_frag = 1e9), "no cells left")
})

test_that("cn_heatmap_data and plot_cn_heatmap: clear errors", {
  res = hm_result()
  expect_error(cn_heatmap_data(hm_result("normal")), "needs a tumour-mode run with clone segments; this result is normal mode")
  expect_error(cn_heatmap_data(list(a = 1)), "must be a lasco result, a caller run directory or a data.frame")
  expect_error(cn_heatmap_data(res, min_frag = -1), "`min_frag` must be one number >= 0")
  tb = data.table(row = "r1", chrom = "chr1", start = 0, end = 10, major = 1, minor = 1)
  expect_error(cn_heatmap_data(tb[0]), "the segment table is empty")
  expect_error(cn_heatmap_data(tb[, -"chrom"]), "needs columns row, chrom, start, end \\(missing: chrom\\)")
  expect_error(cn_heatmap_data(tb[, -"minor"]), "needs copy numbers: columns major \\+ minor, cn_a \\+ cn_b, or state")
  expect_error(cn_heatmap_data(copy(tb)[, minor := -1]), "negative copy numbers")
  expect_error(cn_heatmap_data(tb[, .(row, chrom, start, end, state = "two")]), "`state` must be \"a:b\" copy numbers")
  expect_error(cn_heatmap_data(copy(tb)[, end := 0]), "end > start")
  expect_error(cn_heatmap_data(copy(tb)[, ploidy := 3]), "`ploidy` must be 1 or 2")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  expect_error(plot_cn_heatmap(hm_result("normal")), "needs a tumour-mode run")
  expect_error(plot_cn_heatmap(tb[, -"end"]), "plot_cn_heatmap: the segment table needs columns")
  expect_error(plot_cn_heatmap(res, max_cn = 2), "`max_cn` must be one whole number >= 3")
  expect_error(plot_cn_heatmap(res, chroms = "chr9"), "chromosome\\(s\\) not in the data: chr9")
  expect_error(plot_cn_heatmap(res, annotate = data.frame(x = 1)), "`annotate` needs a `row` column")
  expect_error(plot_cn_heatmap(res, loh = "side"), "should be one of")
})

test_that("plot_cn_heatmap: total fill relative to the baseline, the strip, the panel and none", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  res = hm_result()
  hd = cn_heatmap_data(res)
  tcol = hm_total_colours(8)
  # rows: C2 at y = 3 (top), C1 at y = 2, N0 at y = 1; chr2 starts at 100e6, chrX at 180e6
  p = plot_cn_heatmap(hd, loh = "strip")
  expect_s3_class(p, "ggplot")
  expect_false(inherits(p, "patchwork"))
  b = ggplot2::ggplot_build(p)
  expect_equal(b$layout$panel_params[[1]]$y.range, c(0.5, 3.5))
  expect_identical(n_rect_layers(p), 1L)                           # background, total and strip in one layer
  tl = layer_of(p, "GeomRect")
  expect_identical(fill_at(p, tl, 25e6, 3), "#FBCDB4")           # C2 chr1 2:1: one copy above
  expect_identical(fill_at(p, tl, 120e6, 3), toupper(tcol[["0"]]))  # C2 chr2 2:0: total at the baseline
  expect_identical(fill_at(p, tl, 120e6, 2), "#7FB3D9")           # C1 chr2 1:0: one below
  expect_identical(fill_at(p, tl, 200e6, 2), "#FBCDB4")           # C1 chrX 2:0 on a haploid chrX: one above
  expect_identical(fill_at(p, tl, 200e6, 1), toupper(tcol[["0"]]))  # N0 chrX 1:0: haploid baseline
  ds = strip_of(p, tl)
  # the strip only where the minor allele differs from the baseline: C2 chr2 (LOH) and C1 chr2 first half
  expect_identical(nrow(ds), 2L)
  expect_identical(toupper(unique(ds$fill)), "#111111")
  expect_equal(sort(ds$ymin), c(1.5, 2.5))
  expect_equal(sort(ds$ymax), c(1.8, 2.8))                       # the lower 30 % of the row
  # y axis: the clones from the top
  expect_identical(b$layout$panel_params[[1]]$y$get_labels(), c("N0", "C1", "C2"))
  # none: no strip
  pn = plot_cn_heatmap(hd, loh = "none")
  expect_identical(nrow(strip_of(pn, layer_of(pn, "GeomRect"))), 0L)
  expect_identical(nrow(ggplot2::layer_data(pn, layer_of(pn, "GeomRect"))), 1L + nrow(hd$segments))
  expect_identical(fill_at(pn, layer_of(pn, "GeomRect"), 25e6, 3), "#FBCDB4")
  # panel: two heatmaps, the second the minor allele (black where it is lost, nothing else drawn on its baseline)
  pp = plot_cn_heatmap(hd, loh = "panel")
  expect_s3_class(pp, "patchwork")
  expect_identical(length(pp$patches$plots) + 1L, 2L)
  pm = pp[[2]]
  expect_identical(fill_at(pm, layer_of(pm, "GeomRect"), 120e6, 3), "#111111")
  expect_identical(nrow(ggplot2::layer_data(pm, layer_of(pm, "GeomRect"))), 1L + 2L)   # the background and two LOH segments
  expect_s3_class(patchwork::patchworkGrob(pp), "gtable")
  # chroms: subset and order of the axis
  pc = plot_cn_heatmap(hd, loh = "none", chroms = c("chr2", "chr1"))
  expect_identical(fill_at(pc, layer_of(pc, "GeomRect"), 10e6, 2), "#7FB3D9")  # C1 chr2 loss now at the left
  expect_identical(ggplot2::ggplot_build(pc)$layout$panel_params[[1]]$x$get_labels(), c("2", "1"))
})

test_that("plot_cn_heatmap: cell level with faded, full or hidden inherited calls, the group bar and annotations", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  res = hm_result()
  hd = cn_heatmap_data(res, level = "cell")
  n = nrow(hd$rows)
  y_of = function(cell) n - match(cell, hd$rows$row) + 1
  an = data.frame(row = hd$rows$row, batch = rep(c("x", "y"), length.out = n))
  p = plot_cn_heatmap(hd, loh = "none", raster = FALSE, annotate = an)
  expect_s3_class(p, "patchwork")
  expect_identical(length(p$patches$plots) + 1L, 3L)              # group bar, annotation bar, heatmap
  ph = p[[3]]
  tl = layer_of(ph, "GeomRect")
  expect_identical(fill_at(ph, tl, 25e6, y_of("a1")), "#FBCDB4")
  expect_identical(fill_at(ph, tl, 25e6, y_of("a2")), toupper(hm_blend("#fbcdb4")))   # inherited: 60 % toward white
  expect_identical(hm_blend("#000000"), "#999999")
  expect_identical(fill_at(ph, tl, 25e6, y_of("n1")), toupper(HM_NEUTRAL))            # no call: the background
  # group boundaries
  hl = ggplot2::layer_data(ph, layer_of(ph, "GeomHline"))
  expect_equal(sort(hl$yintercept), sort(n - cumsum(rle(hd$rows$group)$lengths)[-5] + 0.5))
  # the group bar: one rectangle per run of a group, C2 from the top
  gb = ggplot2::layer_data(p[[1]], 1)
  expect_identical(nrow(gb), 5L)
  expect_equal(gb$ymax[gb$ymin < y_of("a1") & gb$ymax > y_of("a1")], n + 0.5)
  expect_equal(gb$ymin[gb$ymin < y_of("a1") & gb$ymax > y_of("a1")], n - 6 + 0.5)
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  pf = plot_cn_heatmap(hd, loh = "none", inherited = "full", raster = FALSE)[[2]]
  expect_identical(fill_at(pf, layer_of(pf, "GeomRect"), 25e6, y_of("a2")), "#FBCDB4")
  ph2 = plot_cn_heatmap(hd, loh = "none", inherited = "hide", raster = FALSE)[[2]]
  expect_identical(fill_at(ph2, layer_of(ph2, "GeomRect"), 25e6, y_of("a2")), toupper(HM_NEUTRAL))
  expect_identical(nrow(ggplot2::layer_data(ph2, layer_of(ph2, "GeomRect"))), 1L + sum(!hd$segments$faded))
  # passing on to cn_heatmap_data
  p2 = plot_cn_heatmap(res, level = "cell", min_frag = 20e3, loh = "panel", raster = FALSE)
  expect_s3_class(patchwork::patchworkGrob(p2), "gtable")
})

test_that("plot_cn_heatmap on a table: cn_a / cn_b, state, row order from factor levels, max_cn and the auto switch", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  tb = data.frame(row = factor(c("t2", "t1", "t1"), levels = c("t1", "t2", "t3")), chrom = c("chr1", "chr1", "chr2"),
                  start = c(0, 0, 0), end = c(50e6, 50e6, 30e6), cn_a = c(0, 12, 1), cn_b = c(4, 0, 1))
  hd = cn_heatmap_data(tb)
  expect_identical(hd$level, "table")
  expect_identical(hd$rows$row, c("t1", "t2", "t3"))               # factor levels, t3 without segments
  expect_equal(hd$segments[row == "t2", c(major, minor)], c(4, 0))
  p = plot_cn_heatmap(tb, loh = "strip")
  tl = layer_of(p, "GeomRect")
  # t1 on top (y = 3): 12:0 clamped to max_cn 8; t2 (y = 2): 4 copies
  expect_identical(fill_at(p, tl, 10e6, 3), "#67001F")
  expect_identical(fill_at(p, tl, 10e6, 2), toupper(hm_total_colours(8)[["2"]]))
  expect_identical(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y$get_labels(), c("t3", "t2", "t1"))
  # max_cn 5: three red steps, the stops of the ramp; the legend ends with "5 or more"
  p5 = plot_cn_heatmap(tb, loh = "none", max_cn = 5)
  expect_identical(fill_at(p5, layer_of(p5, "GeomRect"), 10e6, 2), "#DE644E")
  expect_identical(fill_at(p5, layer_of(p5, "GeomRect"), 10e6, 3), "#67001F")
  expect_identical(tail(hm_total_labels(5), 1), "5 or more")
  expect_identical(hm_total_labels(8), c("0", "1", "2", "3", "4", "5", "6", "7", "8 or more"))
  # state column; haploid passed on
  ts = data.frame(row = c("r1", "r2"), chrom = "chrX", start = 0, end = 1e6, state = c("1:0", "2:0"))
  ps = plot_cn_heatmap(ts, loh = "none", haploid = "chrX")
  expect_identical(fill_at(ps, layer_of(ps, "GeomRect"), 5e5, 2), toupper(HM_NEUTRAL))  # r1 1:0 at the haploid baseline
  expect_identical(fill_at(ps, layer_of(ps, "GeomRect"), 5e5, 1), "#FBCDB4")
  # auto: the strip up to 60 rows, the panel above
  many = function(k) data.frame(row = sprintf("r%02d", seq_len(k)), chrom = "chr1", start = 0, end = 1e6, major = 2, minor = 0)
  p60 = plot_cn_heatmap(many(60), raster = FALSE)
  expect_false(inherits(p60, "patchwork"))
  expect_identical(nrow(strip_of(p60, layer_of(p60, "GeomRect"))), 60L)
  p61 = plot_cn_heatmap(many(61), raster = FALSE)
  expect_s3_class(p61, "patchwork")
  expect_identical(p61[[2]]$labels$title, "Minor-allele copies")
  # a group column gives the group bar
  g = cbind(many(4), group = c("x", "x", "y", "y"))
  expect_s3_class(plot_cn_heatmap(g, loh = "none"), "patchwork")
})

test_that("plot_cells.R writes the heatmaps of a tumour run, not with --heatmap off, and rejects a bad --heatmap", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  rs = file.path(R.home("bin"), "Rscript")
  run = function(...) suppressWarnings(system2(rs, c(system.file("scripts", "plot_cells.R", package = "lasco"), ...),
                                               stdout = TRUE, stderr = TRUE))
  res = hm_result()
  ro = file.path(tempdir(), "heatmap_cli_run")
  unlink(ro, recursive = TRUE)
  dir.create(ro)
  saveRDS(res, file.path(ro, "result.rds"))
  # minimal tracks of one cell (the script re-plots them with --tracks, without features)
  g = data.table(chrom = c("chr1", "chr2", "chrX"), len = c(100e6, 80e6, 60e6))
  g[, `:=`(offset = c(0, cumsum(len)[-.N]), shade = c(FALSE, TRUE, FALSE))][, mid := offset + len / 2]
  tr = structure(list(
    depth = data.table(cell = "a1", chrom = "chr1", start = c(0, 5e6), end = c(1e6, 10e6), size = c(1e6, 5e6), log2 = 0),
    baf = data.table(cell = "a1", chrom = "chr1", start = 0, end = 5e6, nA = 5, n_hap = 10, baf = 0.5, se = 0.1),
    fit = data.table(cell = "a1", clone = "C2", chrom = "chr1", start = 0, end = 100e6, state = "1:1", cn = 2L, label = "neutral",
                     source = "clone", ploidy = 2L, base = 2, log2_exp = 0, f_exp = 0.5),
    meta = data.table(cell = "a1", clone = "C2", posterior = 1, assigned = TRUE, n_frag = 6e4, stratum = NA_character_,
                      n_confirmed = 0L, n_inherited = 0L),
    genome = g), orient = "clone", mode = "tumour", class = c("cell_tracks", "list"))
  tf = file.path(tempdir(), "heatmap_cli_tracks.rds")
  saveRDS(tr, tf)
  po = file.path(tempdir(), "heatmap_cli_plots")
  unlink(po, recursive = TRUE)
  log = run("--run", ro, "--tracks", tf, "--out", po, "--cores", "1", "--heatmap", "panel")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  hm = file.path(po, c("cn_heatmap_clones.pdf", "cn_heatmap_cells.pdf"))
  expect_true(all(file.exists(hm)), info = paste(log, collapse = "\n"))
  expect_true(all(vapply(hm, function(f) readChar(f, 4L, useBytes = TRUE), "") == "%PDF"))
  expect_true(any(grepl("cn_heatmap_cells.pdf: 14 cells, 20 segments, minor-allele layer panel", log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_true(file.exists(file.path(po, "C2.pdf")))
  po2 = file.path(tempdir(), "heatmap_cli_plots_off")
  unlink(po2, recursive = TRUE)
  log2 = run("--run", ro, "--tracks", tf, "--out", po2, "--cores", "1", "--heatmap", "off")
  expect_null(attr(log2, "status"), info = paste(log2, collapse = "\n"))
  expect_setequal(list.files(po2), setdiff(list.files(po), basename(hm)))
  log3 = run("--run", ro, "--tracks", tf, "--out", po2, "--heatmap", "side")
  expect_false(is.null(attr(log3, "status")))
  expect_true(any(grepl("--heatmap must be auto, strip, panel, none or off", log3, fixed = TRUE)))
  expect_true(any(grepl("Usage: plot_cells.R --run", log3, fixed = TRUE)))
})

test_that("plot_cn_heatmap: a faded call at the baseline of a layer stays the neutral grey", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  tb = data.table(row = c("r1", "r2"), chrom = "chr1", start = 0, end = 10e6, major = c(2, 2), minor = c(0, 1), faded = TRUE)
  p = plot_cn_heatmap(tb, loh = "none", raster = FALSE)
  tl = layer_of(p, "GeomRect")
  expect_identical(fill_at(p, tl, 5e6, 2), toupper(HM_NEUTRAL))             # r1, 2:0: total at the baseline
  expect_identical(fill_at(p, tl, 5e6, 1), toupper(hm_blend("#fbcdb4")))    # r2, 2:1: a faded gain
})

test_that("plot_cn_heatmap: the defaults draw the 0.2.2 figure", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  hd = cn_heatmap_data(hm_result())
  expect_identical(utils::tail(names(formals(plot_cn_heatmap)), 5), c("base_size", "raster", "row_gap", "strip_line", "..."))
  expect_identical(formals(plot_cn_heatmap)$row_gap, 0)
  expect_identical(formals(plot_cn_heatmap)$strip_line, NA)
  # the rectangles of 0.2.2: one background, the totals over the full row in drawing order (longest first), the strip
  # (y - 0.5 to y - 0.2) only where the minor allele of a diploid segment differs from one copy
  s = copy(hd$segments)[order(-(end - start))]
  s[, y := 4 - match(row, hd$rows$row)][, off := c(chr1 = 0, chr2 = 100e6, chrX = 180e6)[chrom]]
  tcol = hm_total_colours(8)
  s[, tf := tcol[as.character(pmax(pmin(major + minor - fifelse(ploidy == 1L, 1L, 2L), 6L), -2L))]]
  st = s[ploidy == 2L & minor != 1L]
  exp = rbind(data.table(xmin = 0, xmax = 240e6, ymin = 0.5, ymax = 3.5, fill = HM_NEUTRAL),
              s[, .(xmin = off + start, xmax = off + end, ymin = y - 0.5, ymax = y + 0.5, fill = tf)],
              st[, .(xmin = off + start, xmax = off + end, ymin = y - 0.5, ymax = y - 0.2,
                     fill = hm_minor_colours()[as.character(pmin(minor, 2L))])])
  p = plot_cn_heatmap(hd, loh = "strip")
  d = as.data.table(ggplot2::layer_data(p, layer_of(p, "GeomRect")))[, .(xmin, xmax, ymin, ymax, fill)]
  expect_equal(d, exp, ignore_attr = TRUE)
  expect_true(is.na(layer_of(p, "GeomSegment")))                    # no strip line, no per-row chromosome lines
  expect_equal(ggplot2::layer_data(p, layer_of(p, "GeomVline"))$xintercept, c(100e6, 180e6))
  expect_identical(n_rect_layers(p), 1L)
})

test_that("plot_cn_heatmap: white space between rows and the arguments checked", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  hd = cn_heatmap_data(hm_result())
  rect_at = function(p, x, y) {                       # the last rectangle of the heatmap layer drawn at (x, y)
    d = ggplot2::layer_data(p, layer_of(p, "GeomRect"))
    utils::tail(d[d$xmin <= x & d$xmax > x & d$ymin < y & d$ymax > y, ], 1)
  }
  # a gap of 0.15: C2 (y = 3) chr1 drawn from 2.575 to 3.425, the y limits unchanged
  p = plot_cn_heatmap(hd, loh = "none", row_gap = 0.15)
  expect_equal(unlist(rect_at(p, 25e6, 3)[, c("ymin", "ymax")]), c(ymin = 2.575, ymax = 3.425))
  expect_equal(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y.range, c(0.5, 3.5))
  expect_identical(n_rect_layers(p), 1L)
  # the background: a white panel and one neutral rectangle per row, so that the gaps are white
  d = ggplot2::layer_data(p, layer_of(p, "GeomRect"))
  expect_identical(d$fill[1], "white")
  expect_equal(c(d$ymin[1], d$ymax[1]), c(0.5, 3.5))
  bg = d[toupper(d$fill) == toupper(HM_NEUTRAL) & d$xmin == 0 & d$xmax == 240e6, ]
  expect_equal(sort(bg$ymin), 1:3 - 0.425)
  expect_identical(nrow(d), 1L + 3L + nrow(hd$segments))
  expect_identical(fill_at(p, layer_of(p, "GeomRect"), 25e6, 2.5), "WHITE")               # in the gap
  # chromosome lines: one segment per row and boundary, not across the gaps
  expect_true(is.na(layer_of(p, "GeomVline")))
  vl = ggplot2::layer_data(p, layer_of(p, "GeomSegment"))
  expect_identical(nrow(vl), 2L * 3L)
  expect_equal(sort(unique(vl$x)), c(100e6, 180e6))
  expect_true(all(abs(vl$yend - vl$y - 0.85) < 1e-9))
  # the default, no gap: the extents, background and chromosome lines of 0.2.2
  p0 = plot_cn_heatmap(hd, loh = "none")
  expect_equal(unlist(rect_at(p0, 25e6, 3)[, c("ymin", "ymax")]), c(ymin = 2.5, ymax = 3.5))
  d0 = ggplot2::layer_data(p0, layer_of(p0, "GeomRect"))
  expect_identical(nrow(d0), 1L + nrow(hd$segments))
  expect_equal(c(d0$ymin[1], d0$ymax[1]), c(0.5, 3.5))
  expect_false(is.na(layer_of(p0, "GeomVline")))
  # another gap
  p4 = plot_cn_heatmap(hd, loh = "none", row_gap = 0.4)
  expect_equal(unlist(rect_at(p4, 120e6, 2)[, c("ymin", "ymax")]), c(ymin = 1.7, ymax = 2.3))
  # argument checks
  # above 60 rows the chromosome lines and annotation bars are drawn as without a gap (one vline per boundary, bars
  # merged by runs of rows), the heatmap rows still with it; up to 60 rows per row
  many = function(k) data.table(row = rep(sprintf("r%02d", seq_len(k)), 2), chrom = rep(c("chr1", "chr2"), each = k),
                                start = 0, end = 1e6, major = 3, minor = 1, group = rep(c("x", "y"), c(10, k - 10)))
  for (k in c(60L, 61L)) {
    pk = plot_cn_heatmap(many(k), loh = "none", row_gap = 0.15, raster = FALSE)
    hk = pk[[2]]
    dk = ggplot2::layer_data(hk, layer_of(hk, "GeomRect"))
    expect_true(all(abs(dk$ymax - dk$ymin - 0.85) < 1e-9 | dk$fill == "white"))
    gb = ggplot2::layer_data(pk[[1]], 1)
    if (k == 60L) {
      expect_true(is.na(layer_of(hk, "GeomVline")))
      expect_identical(nrow(ggplot2::layer_data(hk, layer_of(hk, "GeomSegment"))), k)
      expect_identical(nrow(gb), k)
    } else {
      expect_equal(ggplot2::layer_data(hk, layer_of(hk, "GeomVline"))$xintercept, 1e6)
      expect_true(is.na(layer_of(hk, "GeomSegment")))
      expect_identical(nrow(gb), 2L)
      expect_equal(sort(c(gb$ymin, gb$ymax)), c(0.5, k - 10 + 0.5, k - 10 + 0.5, k + 0.5))
    }
  }
  # the strip line, one vector segment per row, is rasterised with the heatmap above 60 rows (ggrastr wraps a layer
  # in a child with its own draw_geom)
  if (lasco:::raster_ok()) {
    own_draw = function(l) exists("draw_geom", envir = l, inherits = FALSE)
    for (k in c(60L, 61L)) {
      ps = plot_cn_heatmap(many(k)[, -"group"], loh = "strip", row_gap = 0.15, strip_line = "white")
      expect_identical(own_draw(ps$layers[[layer_of(ps, "GeomRect")]]), k > 60L)
      expect_identical(own_draw(ps$layers[[layer_of(ps, "GeomSegment")]]), k > 60L)
    }
  }
  for (bad in list(NULL, -0.1, 0.95, c(0.1, 0.2), "a", NA_real_))
    expect_error(plot_cn_heatmap(hd, row_gap = bad), "`row_gap` must be one number from 0 to 0.9")
  for (bad in list(3, c("white", "black"), "notacolour"))
    expect_error(plot_cn_heatmap(hd, strip_line = bad), "`strip_line` must be one colour, NA or NULL")
})

test_that("plot_cn_heatmap: the full strip band, the line above it, and the gap in the panel and the annotation bars", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  # r1: a gain with one minor copy on chr1, haploid chrX 2:0; r2: LOH on chr1, nothing on chrX
  tb = data.table(row = c("r1", "r1", "r2"), chrom = c("chr1", "chrX", "chr1"), start = 0, end = c(10e6, 5e6, 10e6),
                  major = c(3, 2, 2), minor = c(1, 0, 0), ploidy = c(2L, 1L, 2L))
  p = plot_cn_heatmap(tb, loh = "strip", row_gap = 0.15, strip_line = "white")
  tl = layer_of(p, "GeomRect")
  ds = strip_of(p, tl, gap = 0.15)
  # per row the neutral band over chr1, then one strip rectangle per diploid segment: neutral under the gain (minor 1),
  # black under the LOH; none on chrX
  expect_identical(nrow(ds), 2L + 2L)
  expect_true(all(ds$xmax <= 10e6))
  expect_identical(toupper(ds$fill[ds$ymin > 1.5]), rep(toupper(HM_NEUTRAL), 2))
  expect_identical(toupper(ds$fill[ds$ymin < 1.5]), c(toupper(HM_NEUTRAL), "#111111"))   # band first, LOH on top
  expect_equal(sort(unique(ds$ymin)), c(1, 2) - 0.425)
  expect_equal(sort(unique(ds$ymax)), c(1, 2) - 0.425 + 0.255)
  expect_identical(fill_at(p, tl, 5e6, 2), toupper(hm_total_colours(8)[["2"]]))          # r1 chr1 3:1: the gain above it
  expect_identical(fill_at(p, tl, 12e6, 1.7), toupper(hm_total_colours(8)[["1"]]))       # r1 chrX: the total fills the row
  # the line: white, at the top of the band of each row, over the diploid chromosomes only
  ln = line_of(p, "white")
  expect_identical(nrow(ln), 2L)
  expect_equal(sort(ln$y), c(1, 2) - 0.425 + 0.255)
  expect_equal(ln$yend, ln$y)
  expect_equal(unique(c(ln$x, ln$xend)), c(0, 10e6))
  expect_identical(nrow(line_of(plot_cn_heatmap(tb, loh = "strip", strip_line = "red"), "red")), 2L)
  expect_false("white" %in% seg_cols(plot_cn_heatmap(tb, loh = "strip", strip_line = NA)))
  expect_false("white" %in% seg_cols(plot_cn_heatmap(tb, loh = "strip", strip_line = NULL)))
  expect_false("white" %in% seg_cols(plot_cn_heatmap(tb, loh = "none")))
  # one line per row over the run of diploid chromosomes (chr1 and chr2), whatever the segments
  lc = line_of(plot_cn_heatmap(cn_heatmap_data(hm_result()), loh = "strip", strip_line = "white"), "white")
  expect_identical(nrow(lc), 3L)
  expect_true(all(lc$x == 0 & lc$xend == 180e6))
  # the defaults: the strip only under the LOH, in the lower 30 % of the row, no line
  p0 = plot_cn_heatmap(tb, loh = "strip")
  d0 = strip_of(p0, layer_of(p0, "GeomRect"))
  expect_equal(c(d0$ymin, d0$ymax), c(0.5, 0.8))
  expect_true(is.na(layer_of(p0, "GeomSegment")))
  # a gap without a line: the strip of 0.2.2 in the lower 30 % of the drawn row
  pg = plot_cn_heatmap(tb, loh = "strip", row_gap = 0.15)
  dg = strip_of(pg, layer_of(pg, "GeomRect"), gap = 0.15)
  expect_equal(c(dg$ymin, dg$ymax), c(0.575, 0.83))
  expect_identical(toupper(dg$fill), "#111111")
  expect_identical(fill_at(pg, layer_of(pg, "GeomRect"), 5e6, 1.8), toupper(hm_total_colours(8)[["2"]]))   # total over the row
  expect_false("white" %in% seg_cols(pg))
  # the panel: the minor-allele rectangles shrink with the gap
  pm = plot_cn_heatmap(tb, loh = "panel", row_gap = 0.15)[[2]]
  dm = ggplot2::layer_data(pm, layer_of(pm, "GeomRect"))
  dm = dm[toupper(dm$fill) == "#111111", ]
  expect_equal(c(dm$ymin, dm$ymax), c(0.575, 1.425))
  # the annotation bars: one rectangle per row, as high as the heatmap rows
  hd = cn_heatmap_data(hm_result(), level = "cell")
  n = nrow(hd$rows)
  an = data.frame(row = hd$rows$row, batch = rep(c("x", "y"), length.out = n))
  pa = plot_cn_heatmap(hd, loh = "none", raster = FALSE, annotate = an, row_gap = 0.15)
  for (i in 1:2) {
    gb = ggplot2::layer_data(pa[[i]], 1)
    expect_identical(nrow(gb), n)
    expect_equal(sort(gb$ymin), seq_len(n) - 0.425)
    expect_equal(sort(gb$ymax), seq_len(n) + 0.425)
  }
  hl = ggplot2::layer_data(pa[[3]], layer_of(pa[[3]], "GeomHline"))                    # group boundaries stay
  expect_equal(sort(hl$yintercept), sort(n - cumsum(rle(hd$rows$group)$lengths)[-5] + 0.5))
  expect_s3_class(patchwork::patchworkGrob(pa), "gtable")
})

test_that("plot_cn_heatmap: the strip band and its line span all diploid chromosomes of every row, whatever the segments", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  tcol = toupper(hm_total_colours(8))
  # the data know the haploid chromosomes, also those without segments in a row
  res = hm_result()
  expect_identical(cn_heatmap_data(res)$haploid, "chrX")
  hd = cn_heatmap_data(res, level = "cell")
  expect_identical(hd$haploid, "chrX")
  n = nrow(hd$rows)
  y_of = function(cell) n - match(cell, hd$rows$row) + 1
  # cell level: calls cover only parts of the genome (n1 none, b1 chr2 first half and chrX); every row gets the band
  # and the line over chr1 and chr2 (0 to 180e6), none over the haploid chrX
  p = plot_cn_heatmap(hd, loh = "strip", raster = FALSE, row_gap = 0.15, strip_line = "white")[[2]]
  tl = layer_of(p, "GeomRect")
  ds = strip_of(p, tl, gap = 0.15)
  band = ds[ds$xmin == 0 & ds$xmax == 180e6, ]
  expect_identical(nrow(band), n)
  expect_identical(unique(toupper(band$fill)), toupper(HM_NEUTRAL))
  expect_false(any(ds$xmax > 180e6))
  ln = line_of(p)
  expect_identical(nrow(ln), n)
  expect_true(all(ln$x == 0 & ln$xend == 180e6))
  expect_equal(sort(ln$y), seq_len(n) - 0.425 + 0.255)
  expect_true(any(abs(ln$y - (y_of("n1") - 0.17)) < 1e-9))                                 # a row without calls
  # b1: chr2 loss 1:0 in the upper part, LOH in the band; uncalled chr1 neutral in both; chrX 2:0 fills the row
  expect_identical(fill_at(p, tl, 110e6, y_of("b1") + 0.2), tcol[["-1"]])
  expect_identical(fill_at(p, tl, 110e6, y_of("b1") - 0.3), "#111111")
  expect_identical(fill_at(p, tl, 50e6, y_of("b1") - 0.3), toupper(HM_NEUTRAL))
  expect_identical(fill_at(p, tl, 200e6, y_of("b1") - 0.4), tcol[["1"]])
  # totals: on diploid chromosomes above the band, on haploid ones the whole drawn row
  d = ggplot2::layer_data(p, tl)
  tb1 = d[abs(d$ymax - (y_of("b1") + 0.425)) < 1e-9 & toupper(d$fill) %in% tcol[c("-1", "1")], ]
  expect_equal(tb1$ymin[tb1$xmin >= 180e6], y_of("b1") - 0.425)
  expect_equal(tb1$ymin[tb1$xmin < 180e6], y_of("b1") - 0.425 + 0.255)
  # a table: a gap between the segments of r1, r3 without segments, a haploid chrY; chr3 (40e6 to 45e6) haploid in
  # r1 from 40e6 to 42e6 only (not all its segments ploidy 1: band and line, but the ploidy-1 segment fills its row
  # and cuts the line of r1)
  tb = data.table(row = factor(c("r1", "r1", "r1", "r1", "r2", "r2"), levels = c("r1", "r2", "r3")),
                  chrom = c("chr1", "chr1", "chrY", "chr3", "chr2", "chr3"), start = c(0, 20e6, 0, 0, 0, 0),
                  end = c(10e6, 30e6, 5e6, 2e6, 10e6, 5e6), major = c(3, 2, 1, 2, 1, 1), minor = c(1, 0, 0, 0, 1, 1),
                  ploidy = c(2L, 2L, 1L, 1L, 2L, 2L))
  pt = plot_cn_heatmap(tb, loh = "strip", row_gap = 0.15, strip_line = "white")
  expect_identical(cn_heatmap_data(tb)$haploid, "chrY")
  lt = as.data.table(line_of(pt))[order(-y, x)]
  expect_identical(nrow(lt), 4L)                                                           # r3 too
  expect_equal(lt$y, c(3, 3, 2, 1) - 0.425 + 0.255)
  expect_equal(lt$x, c(0, 42e6, 0, 0))                                                     # chr1 to chr3, not chrY;
  expect_equal(lt$xend, c(40e6, 45e6, 45e6, 45e6))                                         # r1 without 40e6 to 42e6
  tl = layer_of(pt, "GeomRect")
  expect_identical(fill_at(pt, tl, 15e6, 3 - 0.3), toupper(HM_NEUTRAL))                    # r1 in the gap: the band
  expect_identical(fill_at(pt, tl, 25e6, 3 - 0.3), "#111111")
  expect_identical(fill_at(pt, tl, 41e6, 3 - 0.3), tcol[["1"]])                            # r1 chr3 ploidy 1: on top
  expect_identical(fill_at(pt, tl, 43e6, 3 - 0.3), toupper(HM_NEUTRAL))                    # r1 chr3 beyond: the band
  expect_identical(fill_at(pt, tl, 42e6, 2 - 0.3), toupper(HM_NEUTRAL))                    # r2 chr3 1:1
  expect_identical(fill_at(pt, tl, 46e6, 3 - 0.3), toupper(HM_NEUTRAL))                    # r1 chrY 1:0, full row
  dt = ggplot2::layer_data(pt, tl)
  expect_equal(dt$ymin[toupper(dt$fill) == tcol[["2"]]], 3 - 0.425 + 0.255)               # r1 chr1 3:1 above the band
  expect_equal(dt$ymin[toupper(dt$fill) == tcol[["1"]]], 3 - 0.425)                       # r1 chr3 ploidy 1: whole row
  expect_false(any(dt$xmin >= 45e6 & abs(dt$ymax - dt$ymin - 0.255) < 1e-9))              # no band on chrY
  # loh = "none": totals fill the drawn row on every chromosome
  dn = ggplot2::layer_data(plot_cn_heatmap(tb, loh = "none", row_gap = 0.15), 1)
  expect_equal(dn$ymin[toupper(dn$fill) == tcol[["2"]]], 3 - 0.425)
})

test_that("hm_minus: the parts of intervals not covered by holes", {
  iv = function(...) { x = c(...); data.table(gx0 = x[c(TRUE, FALSE)], gx1 = x[c(FALSE, TRUE)]) }
  chk = function(a, h, want) expect_equal(hm_minus(a, h), want, ignore_attr = TRUE)
  a = iv(0, 100)
  chk(a, iv()[0], a)                                         # no holes
  chk(a, iv(20, 30), iv(0, 20, 30, 100))
  chk(a, iv(20, 30, 30, 40), iv(0, 20, 40, 100))             # touching holes
  chk(a, iv(20, 35, 30, 40), iv(0, 20, 40, 100))             # overlapping holes
  chk(a, iv(0, 10), iv(10, 100))                             # at the start
  chk(a, iv(90, 100), iv(0, 90))                             # at the end
  chk(a, iv(-5, 10, 95, 120), iv(10, 95))                    # beyond both ends
  expect_identical(nrow(hm_minus(a, iv(0, 100))), 0L)        # the whole interval
  expect_identical(nrow(hm_minus(a, iv(-10, 200))), 0L)
  # two intervals (runs of diploid chromosomes), a hole in the second only; touching intervals merge
  chk(iv(0, 50, 60, 100), iv(70, 80), iv(0, 50, 60, 70, 80, 100))
  chk(iv(0, 50, 50, 100), iv(70, 80), iv(0, 70, 80, 100))
})

test_that("hm_ward_order clusters the distinct call profiles and keeps cells with the same profile together", {
  cells = paste0("c", 1:5)
  # c1 and c4 share a profile, c2 and c5 a second one close to it, c3 is far from both
  calls = data.table(cell = c("c1", "c4", "c2", "c2", "c5", "c5", "c3", "c3"),
                     k = c("k1", "k1", "k1", "k2", "k1", "k2", "k3", "k4"), w = c(1, 1, 1, 0.5, 1, 0.5, -1, -1))
  setnames(calls, "k", "key")                             # `key` is an argument of data.table()
  o = hm_ward_order(cells, calls)
  expect_setequal(o, cells)
  pos = function(x) match(x, o)
  expect_identical(abs(pos("c1") - pos("c4")), 1L)        # same profile: adjacent, in the order given
  expect_lt(pos("c1"), pos("c4"))
  expect_identical(abs(pos("c2") - pos("c5")), 1L)
  expect_true(pos("c3") %in% c(1L, 5L))                   # the outlier at an end
  # fewer than three distinct profiles: grouped by profile, no clustering
  expect_identical(hm_ward_order(cells[c(1, 2, 4)], calls[cell %in% cells[c(1, 2, 4)]]), c("c1", "c4", "c2"))
  # no calls: the order given
  expect_identical(hm_ward_order(cells, calls[0]), cells)
})
