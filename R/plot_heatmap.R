# plot_heatmap.R
# What: allele-specific copy-number heatmap of a tumour-mode result, one row per clone or per cell: total copy number
#       relative to the chromosome's baseline, with the copies of the minor allele as a strip under each row or as a
#       second panel.
# Why: the default overview of a run's clone states and of the per-cell calls that carry them.
# Inputs: a caller result ([call_scn()] / [read_lasco()], tumour mode) or a caller run directory; or a plain table of
#         segments (row, chrom, start, end and copy numbers), e.g. from a tree script that imposes its own row order.
# Outputs: [cn_heatmap_data()] the segments and rows to draw; [plot_cn_heatmap()] a ggplot / patchwork plot.
# See also: plot_cells.R (genome axis helpers, PDF devices, ggrastr check).

HM_NEUTRAL = "#e6e6ea"

# fill colours of the total copy number, keyed by the difference from the baseline: -2 (two or more below), -1, 0, and
# one step per copy above up to max_cn - 2 (the diploid baseline's max_cn copies)
hm_total_colours = function(max_cn = 8) {
  n = max_cn - 2L
  up = grDevices::colorRampPalette(c("#fbcdb4", "#de644e", "#67001f"))(max(n, 2L))
  if (n == 1L) up = up[length(up)]
  stats::setNames(c("#1f5fa8", "#7fb3d9", HM_NEUTRAL, up[seq_len(n)]), as.character(c(-2L, -1L, 0L, seq_len(n))))
}
# legend labels of the total keys: absolute copies at the diploid baseline, the last one "or more"
hm_total_labels = function(max_cn = 8) {
  k = as.integer(names(hm_total_colours(max_cn)))
  lab = as.character(k + 2L)
  lab[length(lab)] = paste(lab[length(lab)], "or more")
  lab
}
# fill colours of the minor allele, keyed by its copies: 0 (LOH), 1 (the diploid baseline), 2 or more
hm_minor_colours = function() c("0" = "#111111", "1" = HM_NEUTRAL, "2" = "#3d9a8b")
hm_minor_labels = function() c("0 (LOH)", "1", "2 or more")
# colour keys of a total copy number and of the minor allele's copies (names of hm_total_colours() and
# hm_minor_colours()), relative to the chromosome's baseline: 2 copies, 1 on haploid chromosomes (ploidy 1), where the
# minor-allele key is the baseline's "1"
hm_total_key = function(total, ploidy, max_cn = 8L) {
  as.character(pmax(pmin(pmin(total, max_cn) - fifelse(ploidy == 1L, 1L, 2L), max_cn - 2L), -2L))
}
hm_minor_key = function(minor, ploidy) fifelse(ploidy == 1L, "1", as.character(pmin(minor, 2L)))
# a key with the suffix "f" (its colour blended toward white) where `faded`, except at the layer's baseline key
# (`neutral`), which stays grey: blended toward white it would read as a pale streak
hm_fade_key = function(key, faded, neutral) paste0(key, fifelse(faded & key != neutral, "f", ""))
# a colour blended toward white (w = 0.6: 60 % of the way)
hm_blend = function(col, w = 0.6) {
  m = grDevices::col2rgb(col)
  grDevices::rgb(t(m + w * (255 - m)), maxColorValue = 255)
}

# qualitative colours of annotation bars; fixed greys for the cell groups that are not clones
hm_bar_colours = function(values) {
  pal = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85",
          "#F0B400", "#6F2DA8", "#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#A6761D")
  fixed = c(unassigned = "grey85", "doublet-like" = "grey55")
  v = setdiff(unique(values), c(names(fixed), NA))
  cols = if (length(v) <= length(pal)) pal[seq_along(v)] else c(pal, grDevices::hcl.colors(length(v) - length(pal), "Dark 3"))
  c(stats::setNames(cols, v), fixed[names(fixed) %in% values])
}

# chromosomes in natural order and their lengths: max end per chromosome of the segments (and of the regions table,
# when given), restricted to the chromosomes of the segments; offsets as genome_layout() writes them
hm_genome = function(segments, regions = NULL) {
  d = as.data.table(segments)[, .(chrom, end = as.numeric(end))]
  if (!is.null(regions) && all(c("chrom", "end") %in% names(regions)))
    d = rbind(d, as.data.table(regions)[chrom %in% d$chrom, .(chrom, end = as.numeric(end))])
  genome_layout(d)
}

# the clones of a tumour result in drawing order (tumour clones by decreasing number of assigned cells, then the normal
# clone) and their sizes. Assigned cells: rows of `assignments` with `assigned` TRUE (all rows without that column) and
# not `doublet_like`; without assignments the clones table's `n_assigned`, else `n_cells`. Normal clone: `normal` TRUE
# in the clones table, else the clone named N0
hm_clone_order = function(res, clones) {
  asg = if (!is.null(res$assignments)) as.data.table(res$assignments) else data.table()
  cl = if (!is.null(res$clones)) as.data.table(res$clones) else data.table(clone = character())
  size = stats::setNames(rep(0, length(clones)), clones)
  if (nrow(asg) && "clone" %in% names(asg)) {
    ok = !is.na(asg$clone) & (if ("assigned" %in% names(asg)) asg$assigned %in% TRUE else TRUE) &
      !(if ("doublet_like" %in% names(asg)) asg$doublet_like %in% TRUE else FALSE)
    tb = table(as.character(asg$clone[ok]))
    k = intersect(names(tb), clones)
    size[k] = as.numeric(tb[k])
  } else if (nrow(cl) && any(c("n_assigned", "n_cells") %in% names(cl))) {
    col = if ("n_assigned" %in% names(cl)) "n_assigned" else "n_cells"
    k = match(clones, as.character(cl$clone))
    size[!is.na(k)] = as.numeric(cl[[col]][k[!is.na(k)]])
  }
  normal = if ("normal" %in% names(cl)) as.character(cl$clone[cl$normal %in% TRUE]) else "N0"
  normal = intersect(normal, clones)
  tum = setdiff(clones, normal)
  tum = tum[order(-size[tum], chrom_rank(tum))]
  ord = c(tum, normal)
  list(order = ord, size = size[ord], normal = normal)
}

#' Data of the copy-number heatmap
#'
#' Collects the segments and rows that [plot_cn_heatmap()] draws, from a tumour-mode result.
#' - `level = "clone"`: one row per clone, its segments from the result's clone segments (`state` nA:nB; `major` the
#'   larger, `minor` the smaller allele count). Rows: the tumour clones by decreasing number of assigned cells (rows of
#'   `assignments` with `assigned` TRUE and not `doublet_like`), then the normal clone (`normal` TRUE in the clones
#'   table, else the clone named N0). `faded` is FALSE throughout.
#' - `level = "cell"`: one row per cell, its segments the reportable per-cell calls (`calls` with `level` "cell",
#'   `reportable` TRUE and `source` confirmed or inherited), each with the state of the clone segment it carries: the
#'   segment of the cell's clone in `assignments` with the call's coordinates, as [cell_tracks()] links them. `faded`
#'   marks the inherited calls (the clone's segment, not confirmed in the cell). A region without a call is neutral.
#'   Cells: those of the result's cells table, without those with `qc` FALSE when the table has that column, with at
#'   least `min_frag` fragments (`n_frag`), and within `cells` when given. Rows are grouped by clone: the assigned
#'   cells of each clone in the order of the clone level, then the cells without an assigned clone ("unassigned"),
#'   then the cells with `doublet_like` TRUE in `assignments` ("doublet-like", when that column exists). Within a
#'   group, cells are ordered by their signed call profile: per call +1 confirmed or +0.5 inherited, negative for a
#'   loss or LOH (total copies at or below the baseline). The distinct profiles of a group are clustered (Ward.D2 on
#'   Euclidean distances, each profile weighted by its number of cells, which is close to but not the same tree as
#'   clustering every cell) and cells with the same profile stay together, by decreasing `n_frag`; groups of fewer
#'   than 3 cells or without calls are ordered by decreasing `n_frag`. Segments are sorted by decreasing length, so that finer
#'   calls are drawn last, on top.
#'
#' The chromosome baseline is 2 copies, or 1 on haploid chromosomes: by default those with `ploidy` 1 in the clone
#' segments; `haploid` (chromosome names) overrides that, and is the only source when the segments have no `ploidy`.
#' `x` can also be a table of segments as [plot_cn_heatmap()] takes it (see there); `level` and the cell filters do not
#' apply to it.
#' @param x a `lasco` result of a tumour-mode run, a caller run directory ([read_lasco()]), or a data.frame of segments
#' @param level "clone" (one row per clone) or "cell" (one row per cell)
#' @param cells cells to keep (cell level; default all)
#' @param min_frag minimal number of fragments of a cell (cell level; the cells table's `n_frag`)
#' @param haploid chromosomes with a baseline of one copy (default: from the segments' `ploidy`)
#' @return object of class `cn_heatmap_data`: a list with `segments` (data.table row, chrom, start, end, major, minor,
#'   ploidy, faded), `rows` (data.table row, group, in drawing order from the top; at clone level also `n_cells`, the
#'   assigned cells), `genome` (chrom, len, offset, mid, shade: a concatenated genome axis), `level` ("clone",
#'   "cell" or "table") and `haploid` (the chromosomes on which all clone or table segments have ploidy 1)
#' @seealso [plot_cn_heatmap()]
#' @export
cn_heatmap_data = function(x, level = c("clone", "cell"), cells = NULL, min_frag = 0, haploid = NULL) {
  level = match.arg(level)
  if (!is.null(haploid) && !is.character(haploid)) stop("cn_heatmap_data: `haploid` must be NULL or chromosome names", call. = FALSE)
  if (is.data.frame(x)) return(hm_from_table(x, haploid))
  if (is.character(x) && length(x) == 1) x = read_lasco(x)
  x = relabel_legacy(x)
  if (!inherits(x, "lasco"))
    stop("cn_heatmap_data: `x` must be a lasco result, a caller run directory or a data.frame of segments", call. = FALSE)
  if (!identical(x$mode, "tumour") || is.null(x$segments) || !nrow(x$segments))
    stop(sprintf("cn_heatmap_data: the heatmap needs a tumour-mode run with clone segments; this result is %s mode%s",
                 x$mode, if (identical(x$mode, "tumour")) " without clone segments" else ""), call. = FALSE)
  if (!(is.numeric(min_frag) && length(min_frag) == 1 && !is.na(min_frag) && min_frag >= 0))
    stop("cn_heatmap_data: `min_frag` must be one number >= 0", call. = FALSE)
  sg = as.data.table(x$segments)
  miss = setdiff(c("clone", "chrom", "start", "end", "state"), names(sg))
  if (length(miss)) stop("cn_heatmap_data: the clone segments lack column(s) ", paste(miss, collapse = ", "), call. = FALSE)
  sg = unique(sg, by = c("clone", "chrom", "start", "end"))
  a = nA_of(sg$state); b = nB_of(sg$state)
  if (anyNA(a) || anyNA(b)) stop("cn_heatmap_data: clone segment states that are not nA:nB, e.g. ", sg$state[is.na(a) | is.na(b)][1], call. = FALSE)
  sg = sg[, .(clone = as.character(clone), chrom, start = as.numeric(start), end = as.numeric(end), major = pmax(a, b),
              minor = pmin(a, b), ploidy = if ("ploidy" %in% names(sg)) as.integer(ploidy) else 2L)]
  if (!is.null(haploid)) sg[, ploidy := fifelse(chrom %in% haploid, 1L, 2L)]
  sg[is.na(ploidy), ploidy := 2L]
  co = hm_clone_order(x, unique(sg$clone))
  genome = hm_genome(sg, x$regions)

  if (level == "clone") {
    segs = sg[, .(row = clone, chrom, start, end, major, minor, ploidy, faded = FALSE)]
    rows = data.table(row = co$order, group = co$order, n_cells = as.integer(co$size))
  } else {
    ct = as.data.table(x$cells)
    if ("qc" %in% names(ct)) ct = ct[!qc %in% FALSE]
    if (min_frag > 0) {
      if (!"n_frag" %in% names(ct)) stop("cn_heatmap_data: `min_frag` needs an `n_frag` column in the result's cells table", call. = FALSE)
      ct = ct[n_frag >= min_frag]
    }
    if (!is.null(cells)) {
      cells = unique(as.character(cells))
      miss = setdiff(cells, as.character(x$cells$cell))
      if (length(miss)) stop(sprintf("cn_heatmap_data: %d cells are not in the result (e.g. %s)", length(miss), miss[1]), call. = FALSE)
      ct = ct[cell %in% cells]
    }
    if (!nrow(ct)) stop("cn_heatmap_data: no cells left (check `cells`, `min_frag`)", call. = FALSE)
    nf = if ("n_frag" %in% names(ct)) as.numeric(ct$n_frag) else rep(NA_real_, nrow(ct))
    td = data.table(cell = as.character(ct$cell), n_frag = nf)
    asg = if (!is.null(x$assignments)) as.data.table(x$assignments) else data.table(cell = character(), clone = character())
    k = match(td$cell, asg$cell)
    td[, clone := as.character(asg$clone[k])]
    td[, assigned := !is.na(clone) & (if ("assigned" %in% names(asg)) asg$assigned[k] %in% TRUE else TRUE)]
    td[, dbl := if ("doublet_like" %in% names(asg)) asg$doublet_like[k] %in% TRUE else FALSE]
    td[, group := fifelse(dbl, "doublet-like", fifelse(assigned & clone %in% co$order, clone, "unassigned"))]
    groups = c(intersect(co$order, td$group), intersect(c("unassigned", "doublet-like"), td$group))

    calls = if (is.null(x$calls)) data.table() else as.data.table(x$calls)
    need = c("cell", "chrom", "start", "end", "level", "source")
    if (nrow(calls) && all(need %in% names(calls))) {
      if (!"reportable" %in% names(calls)) calls[, reportable := TRUE]
      calls = calls[level == "cell" & reportable %in% TRUE & source %in% c("confirmed", "inherited") & cell %in% td$cell,
                    .(cell = as.character(cell), chrom, start = as.numeric(start), end = as.numeric(end), source)]
    } else calls = data.table(cell = character(), chrom = character(), start = numeric(), end = numeric(), source = character())
    # the state of each call: the segment of the cell's clone with the call's coordinates (as cell_tracks() joins them)
    calls[, clone := td$clone[match(cell, td$cell)]]
    calls = sg[calls, on = .(clone, chrom, start, end)]
    nm = calls[is.na(major), .N]
    if (nm) warning(sprintf("cn_heatmap_data: %d per-cell calls without a segment of the cell's clone are left out", nm), call. = FALSE)
    calls = calls[!is.na(major)]
    # a call reported both confirmed and inherited counts as confirmed
    calls = calls[order(source != "confirmed")]
    calls = unique(calls, by = c("cell", "chrom", "start", "end"))

    # order within each group: Ward.D2 of the signed call profile, else by decreasing n_frag
    calls[, w := fifelse(source == "confirmed", 1, 0.5) * fifelse(major + minor > fifelse(ploidy == 1L, 1L, 2L), 1, -1)]
    calls[, key := paste(clone, chrom, start, end)]
    by_frag = function(cs) cs[order(-td$n_frag[match(cs, td$cell)], na.last = TRUE)]
    ord = unlist(lapply(groups, function(gr) {
      cs = td[group == gr, cell]
      if (length(cs) < 3) return(by_frag(cs))
      cg = calls[cell %in% cs]
      if (!nrow(cg)) return(by_frag(cs))
      hm_ward_order(by_frag(cs), cg)
    }), use.names = FALSE)
    rows = data.table(row = ord, group = td$group[match(ord, td$cell)])
    segs = calls[order(-(end - start), match(cell, ord))][, .(row = cell, chrom, start, end, major, minor, ploidy,
                                                              faded = source == "inherited")]
  }
  structure(list(segments = segs[], rows = rows[], genome = genome, level = level, haploid = hm_haploid(sg)),
            class = "cn_heatmap_data")
}
utils::globalVariables(c("major", "minor", "faded", "group", "n_frag", "qc", "assigned", "dbl", "w", "key", "reportable"))

# haploid chromosomes: those on which all segments have ploidy 1. At cell level from the clone segments, so that a
# chromosome without any call still has its baseline
hm_haploid = function(segs) {
  h = as.data.table(segs)[, .(hap = all(ploidy == 1L)), by = chrom]
  h[hap == TRUE, as.character(chrom)]
}
utils::globalVariables("hap")

# the parts of the intervals `a` (gx0, gx1) not covered by the intervals `h`, merged where they touch
hm_minus = function(a, h) {
  x = sort(unique(c(a$gx0, a$gx1, h$gx0, h$gx1)))
  m = (x[-1] + x[-length(x)]) / 2
  inside = function(d) vapply(m, function(v) any(d$gx0 < v & d$gx1 > v), logical(1))
  r = rle(inside(a) & !inside(h))
  e = cumsum(r$lengths)
  data.table(gx0 = x[e - r$lengths + 1], gx1 = x[e + 1])[r$values]
}

# cells in Ward.D2 order of their signed call profiles (`calls`: cell, key, w). Cells with the same profile are
# clustered once (hclust `members`) and kept together, in the order of `cells` (here by decreasing n_frag)
hm_ward_order = function(cells, calls) {
  keys = unique(calls$key)
  m = matrix(0, length(cells), length(keys), dimnames = list(cells, keys))
  agg = calls[, .(w = sum(w)), by = .(cell, key)]
  m[cbind(match(agg$cell, cells), match(agg$key, keys))] = agg$w
  if (all(m == 0)) return(cells)
  prof = apply(m, 1, paste, collapse = ",")
  up = unique(prof)
  if (length(up) < 3) return(cells[order(match(prof, up))])
  um = m[match(up, prof), , drop = FALSE]
  h = stats::hclust(stats::dist(um), method = "ward.D2", members = as.numeric(table(factor(prof, levels = up))))
  cells[order(match(match(prof, up), h$order))]
}

# heatmap data from a plain table of segments
hm_from_table = function(x, haploid = NULL, where = "cn_heatmap_data") {
  d = as.data.table(x)
  if (!nrow(d)) stop(sprintf("%s: the segment table is empty", where), call. = FALSE)
  miss = setdiff(c("row", "chrom", "start", "end"), names(d))
  if (length(miss)) stop(sprintf("%s: the segment table needs columns row, chrom, start, end (missing: %s)", where,
                                 paste(miss, collapse = ", ")), call. = FALSE)
  if (all(c("major", "minor") %in% names(d))) {
    a = d$major; b = d$minor
  } else if (all(c("cn_a", "cn_b") %in% names(d))) {
    a = d$cn_a; b = d$cn_b
  } else if ("state" %in% names(d)) {
    a = suppressWarnings(nA_of(d$state)); b = suppressWarnings(nB_of(d$state))
    if (anyNA(a) | anyNA(b)) stop(sprintf("%s: `state` must be \"a:b\" copy numbers, e.g. \"2:1\" (found \"%s\")", where,
                                          d$state[is.na(a) | is.na(b)][1]), call. = FALSE)
  } else stop(sprintf("%s: the segment table needs copy numbers: columns major + minor, cn_a + cn_b, or state (\"a:b\")", where),
              call. = FALSE)
  if (!is.numeric(a) || !is.numeric(b)) stop(sprintf("%s: copy numbers must be numbers", where), call. = FALSE)
  if (anyNA(a) || anyNA(b)) stop(sprintf("%s: missing copy numbers (NA)", where), call. = FALSE)
  if (any(a < 0 | b < 0)) stop(sprintf("%s: negative copy numbers", where), call. = FALSE)
  if (!is.numeric(d$start) || !is.numeric(d$end) || anyNA(d$start) || anyNA(d$end) || any(d$end <= d$start))
    stop(sprintf("%s: `start` and `end` must be numbers with end > start", where), call. = FALSE)
  ploidy = if ("ploidy" %in% names(d)) as.integer(d$ploidy) else rep(2L, nrow(d))
  if (!is.null(haploid)) ploidy = fifelse(d$chrom %in% haploid, 1L, 2L)
  ploidy[is.na(ploidy)] = 2L
  if (any(!ploidy %in% 1:2)) stop(sprintf("%s: `ploidy` must be 1 or 2", where), call. = FALSE)
  faded = if ("faded" %in% names(d)) as.logical(d$faded) %in% TRUE else rep(FALSE, nrow(d))
  lev = if (is.factor(d$row)) levels(d$row) else unique(as.character(d$row))
  segs = data.table(row = as.character(d$row), chrom = as.character(d$chrom), start = as.numeric(d$start), end = as.numeric(d$end),
                    major = as.integer(round(pmax(a, b))), minor = as.integer(round(pmin(a, b))), ploidy = ploidy, faded = faded)
  segs = segs[!is.na(row)]
  segs = segs[order(-(end - start))]
  grp = if ("group" %in% names(d)) as.character(d$group[match(lev, as.character(d$row))]) else lev
  rows = data.table(row = lev, group = grp)
  structure(list(segments = segs[], rows = rows[], genome = hm_genome(segs), level = "table", has_group = "group" %in% names(d),
                 haploid = hm_haploid(segs)), class = "cn_heatmap_data")
}

#' @export
print.cn_heatmap_data = function(x, ...) {
  cat(sprintf("<cn_heatmap_data> %s level, %d rows, %d segments (%d faded), %d chromosomes\n", x$level, nrow(x$rows),
              nrow(x$segments), sum(x$segments$faded), nrow(x$genome)))
  if (x$level == "cell") {
    g = x$rows[, .N, by = group]
    cat("  groups:", paste(sprintf("%s %d", g$group, g$N), collapse = ", "), "\n")
  }
  invisible(x)
}

#' Plot the copy-number heatmap
#'
#' One row per clone or per cell on a concatenated genome axis.
#' - Fill: the total copy number relative to the chromosome's baseline (2 copies, 1 on haploid chromosomes): baseline
#'   grey, one copy below light blue, two or more below dark blue, above the baseline a light-to-dark red ramp with
#'   one step per copy up to `max_cn` (more copies are drawn as `max_cn`). The legend names the copies at the diploid
#'   baseline.
#' - LOH layer (`loh`): the copies of the minor allele relative to the baseline's (1; on haploid chromosomes there is
#'   none and the layer stays neutral): 0 copies (loss of heterozygosity) black, 2 or more green. `"strip"` draws it in
#'   the lower 30 % of each row, only where the minor allele differs from the baseline; with a line colour
#'   `strip_line`, the strip becomes a band across all diploid chromosomes of every row, whether or not a segment
#'   covers them (neutral grey where the minor allele has one copy or there is no segment), with the total copy number
#'   above it and the line in between; on haploid chromosomes (those of the data's `haploid`) and under segments with
#'   ploidy 1 there is no band and no line, and the total fills the row. `"panel"` draws it as a second heatmap to the
#'   right, with the same rows and genome axis; `"none"` leaves it out; `"auto"` is `"strip"` up to 60 rows
#'   and `"panel"` above (a strip needs about 3 pixels per row).
#' - Calls that are not confirmed (`faded`: the inherited calls at cell level) are drawn 60 % toward white
#'   (`inherited = "faded"`; a call at the baseline of its layer stays grey), like the others (`"full"`), or not at all (`"hide"`).
#'
#' Rows sit at y = n, n - 1, ..., 1 from the top (n rows; the first row of `rows` at y = n) on a continuous y axis with
#' limits `c(0.5, n + 0.5)` and no expansion, so that a panel with the same convention (e.g. a ggtree tree whose tip
#' order matches) aligns with it when patchwork puts it to the left. `row_gap` leaves white space between neighbouring
#' rows: each row is drawn from y - 0.5 + row_gap / 2 to y + 0.5 - row_gap / 2, in the heatmaps and the annotation
#' bars alike. The defaults (`row_gap = 0`, `strip_line = NA`) draw the figure of lasco 0.2.2; `row_gap = 0.15,
#' strip_line = "white"` gives rows separated by white space with a full strip band under a white line. Clone and
#' table rows are labelled on the y axis (`row_labels`, default up to 60 rows). Cell rows carry no labels but an
#' annotation bar on the left coloured by their group (clone), with thin lines at the group boundaries; a table with a
#' `group` column gets the same bar. Chromosome labels drop the "chr" prefix and skip labels that would overlap.
#'
#' A table of segments has columns `row`, `chrom`, `start`, `end` and the copy numbers: `major` + `minor`, `cn_a` +
#' `cn_b` (either order), or `state` ("a:b"); optionally `ploidy` (1 or 2; default 2, or `haploid` passed in `...`),
#' `faded` and `group`. Its rows are drawn in the order of the factor levels of `row`, else in order of first
#' appearance; levels without segments are neutral rows.
#'
#' Needs ggplot2 and patchwork; with `raster = TRUE` and ggrastr installed and working ([plot_cell_tracks()] checks it
#' the same way), the rectangles of the cell level (and of tables with more than 60 rows) are rasterised.
#' @param x a [cn_heatmap_data()] object, or anything [cn_heatmap_data()] takes (a tumour-mode result, a caller run
#'   directory, a table of segments)
#' @param loh the minor-allele layer: "auto", "strip", "panel" or "none"
#' @param inherited drawing of calls that are not confirmed: "faded", "full" or "hide"
#' @param max_cn copies at the top of the colour scale (>= 3)
#' @param chroms chromosomes on the axis, in this order (default: all of the data, chr1..chr22, chrX, chrY)
#' @param annotate optional data.frame with a `row` column and further columns, each drawn as a bar of discrete colours
#'   left of the heatmap
#' @param row_labels label the rows on the y axis (NULL: at clone and table level with up to 60 rows)
#' @param base_size base font size
#' @param raster rasterise the cell-level rectangles (ggrastr)
#' @param row_gap white space between neighbouring rows, as a fraction of the row height (0 to 0.9; default 0: none);
#'   meant for heatmaps with few rows: above 60 rows the chromosome lines and annotation bars are drawn as without a gap
#' @param strip_line colour of a line between the total copy number and the minor-allele strip, which then becomes a
#'   full band on diploid chromosomes (`NA`, the default, or NULL: no line, the strip only where the minor allele
#'   differs from one copy); ignored without the strip
#' @param ... passed to [cn_heatmap_data()] when `x` is not a `cn_heatmap_data` object (e.g. `level = "cell"`,
#'   `min_frag`, `haploid`)
#' @return a ggplot (a single panel) or a patchwork object
#' @seealso [cn_heatmap_data()]
#' @export
plot_cn_heatmap = function(x, loh = c("auto", "strip", "panel", "none"), inherited = c("faded", "full", "hide"), max_cn = 8,
                           chroms = NULL, annotate = NULL, row_labels = NULL, base_size = 11, raster = TRUE, row_gap = 0,
                           strip_line = NA, ...) {
  loh = match.arg(loh)
  inherited = match.arg(inherited)
  need_plot_pkgs("plot_cn_heatmap")
  if (!(is.numeric(max_cn) && length(max_cn) == 1 && !is.na(max_cn) && max_cn >= 3 && max_cn == round(max_cn)))
    stop("plot_cn_heatmap: `max_cn` must be one whole number >= 3", call. = FALSE)
  max_cn = as.integer(max_cn)
  hd = if (inherits(x, "cn_heatmap_data")) x else if (is.data.frame(x)) hm_from_table(x, list(...)$haploid, "plot_cn_heatmap") else
    cn_heatmap_data(x, ...)
  rows = hd$rows
  n = nrow(rows)
  if (!n) stop("plot_cn_heatmap: no rows to draw", call. = FALSE)
  few_rows = n <= 60
  if (loh == "auto") loh = if (few_rows) "strip" else "panel"
  if (!(is.numeric(row_gap) && length(row_gap) == 1 && !is.na(row_gap) && row_gap >= 0 && row_gap <= 0.9))
    stop("plot_cn_heatmap: `row_gap` must be one number from 0 to 0.9", call. = FALSE)
  no_line = is.null(strip_line) || (length(strip_line) == 1 && is.na(strip_line))
  if (!no_line && !(is.character(strip_line) && length(strip_line) == 1 &&
                    !inherits(try(grDevices::col2rgb(strip_line), silent = TRUE), "try-error")))
    stop("plot_cn_heatmap: `strip_line` must be one colour, NA or NULL", call. = FALSE)
  # half the drawn height of a row: rows stay centred on 1..n, so that panels beside them (a tree) still line up
  half = (1 - row_gap) / 2
  cell_like = hd$level == "cell"
  show_group = cell_like || isTRUE(hd$has_group)
  if (is.null(row_labels)) row_labels = !cell_like && n <= 60
  rast = isTRUE(raster) && (cell_like || n > 60) && raster_ok()

  # genome axis: the chromosomes asked for, in that order
  g = copy(hd$genome)
  if (!is.null(chroms)) {
    chroms = unique(as.character(chroms))
    miss = setdiff(chroms, g$chrom)
    if (length(miss)) stop(sprintf("plot_cn_heatmap: chromosome(s) not in the data: %s", paste(miss, collapse = ", ")), call. = FALSE)
    g = g[match(chroms, chrom)]
  } else {
    g = g[chrom %in% paste0("chr", c(1:22, "X", "Y")) | chrom %in% c(1:22, "X", "Y")]
    if (!nrow(g)) g = copy(hd$genome)
  }
  g[, offset := c(0, cumsum(as.numeric(len))[-.N])]
  g[, mid := offset + len / 2]
  glen = sum(as.numeric(g$len))

  s = as.data.table(hd$segments)[chrom %in% g$chrom]
  if (inherited == "hide") s = s[faded %in% FALSE]
  s[, y := n - match(row, rows$row) + 1]
  s = s[!is.na(y)]
  s = to_genome(s, g)
  s = s[order(-(end - start))]
  fade = inherited == "faded"
  s[, tkey := hm_total_key(major + minor, ploidy, max_cn)]
  s[, mkey := hm_minor_key(minor, ploidy)]
  s[, f := fade & faded]
  # a call at the baseline stays the neutral grey when faded (a copy-neutral LOH call in the total layer, a gain with
  # one minor copy in the minor-allele layer): blended toward white it would read as a pale streak
  s[, tfill := paste0("t", hm_fade_key(tkey, f, "0"))]
  s[, mfill := paste0("m", hm_fade_key(mkey, f, "1"))]

  tcols = hm_total_colours(max_cn)
  mcols = hm_minor_colours()
  fills = c(stats::setNames(tcols, paste0("t", names(tcols))), stats::setNames(hm_blend(tcols), paste0("t", names(tcols), "f")),
            stats::setNames(mcols, paste0("m", names(mcols))), stats::setNames(hm_blend(mcols), paste0("m", names(mcols), "f")),
            bg = HM_NEUTRAL, white = "white")
  hap = any(s$ploidy == 1L)
  t_title = if (hap) "Total copy number (one copy less on haploid chromosomes)" else "Total copy number"
  aes = ggplot2::aes
  lay = function(l) if (rast) ggrastr::rasterise(l, dpi = 300) else l
  rects = function(d, fill_col, ymin_off = -half, ymax_off = half)
    d[, .(gx0, gx1, y0 = y + ymin_off, y1 = y + ymax_off, k = get(fill_col))]
  # one layer per heatmap: the neutral background, then the segments in drawing order (and the strip). A single layer
  # rasterises to an opaque image (separate layers rasterise on a transparent background, which leaves dark fringes
  # at the antialiased edges of the rectangles); `show.legend` (fill) draws every key of the scale (ggplot2 >= 3.5
  # draws by default only the keys of the values in the layer). With a row gap the background is a white panel and
  # one neutral rectangle per row, so that the gaps stay white and the layer opaque
  bg = if (row_gap > 0) {
    rbind(data.table(gx0 = 0, gx1 = glen, y0 = 0.5, y1 = n + 0.5, k = "white"),
          data.table(gx0 = 0, gx1 = glen, y0 = seq_len(n) - half, y1 = seq_len(n) + half, k = "bg"))
  } else data.table(gx0 = 0, gx1 = glen, y0 = 0.5, y1 = n + 0.5, k = "bg")
  heat_layer = function(...)
    lay(ggplot2::geom_rect(data = rbind(bg, ...), aes(xmin = gx0, xmax = gx1, ymin = y0, ymax = y1, fill = k), colour = NA,
                           show.legend = c(fill = TRUE)))
  guide_row = function(nk) ggplot2::guide_legend(nrow = if (nk > 10) 2L else 1L, title.position = "top", order = 1)
  bnd = if (show_group && n > 1) {
    gr = rows$group
    i = which(gr[-1] != gr[-n])
    n - i + 0.5
  } else numeric()
  # chromosome boundaries; with a row gap one segment per row, not across the gaps
  # (only up to 60 rows: above, the gaps are below a pixel and per-row vector lines would only inflate a PDF)
  vl = if (row_gap > 0 && few_rows && nrow(g) > 1) {
    CJ(x = g$offset[-1], y = seq_len(n))[, .(x, y0 = y - half, y1 = y + half)]
  }
  deco = list(if (is.null(vl)) ggplot2::geom_vline(xintercept = g$offset[-1], colour = "grey20", linewidth = 0.25) else
                ggplot2::geom_segment(data = vl, aes(x = x, xend = x, y = y0, yend = y1), colour = "grey20", linewidth = 0.25),
              if (length(bnd)) ggplot2::geom_hline(yintercept = bnd, colour = "black", linewidth = 0.3))
  ylab = rev(rows$row)
  yscale = ggplot2::scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0), breaks = if (row_labels) seq_len(n) else NULL,
                                       labels = if (row_labels) ylab else NULL)
  xscale = ggplot2::scale_x_continuous(breaks = g$mid, labels = sub("^chr", "", g$chrom), expand = c(0, 0), limits = c(0, glen),
                                       guide = ggplot2::guide_axis(check.overlap = TRUE))
  th = ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
                   axis.ticks.y = if (row_labels) ggplot2::element_line() else ggplot2::element_blank(),
                   legend.position = "bottom", legend.justification = "left",
                   plot.title = ggplot2::element_text(face = "bold", size = base_size),
                   plot.margin = ggplot2::margin(4, 6, 2, 2))

  # total copy number (with the strip)
  tkeys = names(tcols)
  # the strip, in the lower 30 % of the drawn row. Without a line (the default) as in 0.2.2: the minor allele only
  # where it differs from one copy, over the totals. With a line, a band in every row across all diploid chromosomes,
  # independent of the segments (cell rows have segments only where a cell has a call): neutral, under the
  # minor-allele colours of the diploid segments, whose totals fill the part above it. Haploid chromosomes (all their
  # segments ploidy 1) have no band and no line; a ploidy-1 segment elsewhere fills its row and cuts the line
  strip_top = -half + 0.3 * (1 - row_gap)
  if (loh == "strip" && !no_line) {
    hap_chr = if (!is.null(hd$haploid)) hd$haploid else hm_haploid(hd$segments)
    r = rle(!g$chrom %in% hap_chr)
    e = cumsum(r$lengths)
    runs = data.table(gx0 = g$offset[e - r$lengths + 1], gx1 = g$offset[e] + g$len[e])[r$values]
    yb = rep(seq_len(n), each = nrow(runs))
    band = runs[rep(seq_len(.N), n)][, .(gx0, gx1, y0 = yb - half, y1 = yb + strip_top, k = "bg")]
    totals = rbind(rects(s[ploidy == 2L], "tfill", strip_top, half), rects(s[ploidy == 1L], "tfill"))
    p_tot = ggplot2::ggplot() + heat_layer(band, totals, rects(s[ploidy == 2L], "mfill", -half, strip_top))
    ln = band[, .(gx0, gx1, y = y1)]
    holes = s[ploidy == 1L & !chrom %in% hap_chr, .(gx0, gx1, y = y + strip_top)]
    if (nrow(holes)) {
      cut = unique(holes$y)
      ln = rbind(ln[!y %in% cut], rbindlist(lapply(cut, function(yy)
        hm_minus(ln[y == yy], holes[y == yy])[, y := yy])))
    }
    if (nrow(ln))
      # one vector segment per row: rasterised with the heatmap above 60 rows
      p_tot = p_tot + (if (few_rows) identity else lay)(
        ggplot2::geom_segment(data = ln, aes(x = gx0, xend = gx1, y = y, yend = y), colour = strip_line, linewidth = 0.3,
                              show.legend = FALSE))
  } else {
    strip = if (loh == "strip") rects(s[ploidy == 2L & minor != 1L], "mfill", -half, strip_top)
    p_tot = ggplot2::ggplot() + heat_layer(rects(s, "tfill"), strip)
  }
  if (loh == "strip") {
    # the legend of the strip: an invisible point layer on the colour aesthetic (the heatmap layer draws its keys too,
    # hence their fill)
    dm = data.table(gx = 0, y = 1, mkey = factor(names(mcols), levels = names(mcols)))
    p_tot = p_tot + ggplot2::geom_point(data = dm, aes(gx, y, colour = mkey), alpha = 0, size = 0, shape = 15) +
      ggplot2::scale_colour_manual(values = mcols, labels = hm_minor_labels(), name = "Minor-allele copies (strip)", drop = FALSE,
                                   guide = ggplot2::guide_legend(title.position = "top", order = 2,
                                                                 override.aes = list(alpha = 1, size = 4, fill = unname(mcols))))
  }
  p_tot = p_tot + deco +
    ggplot2::scale_fill_manual(values = fills, limits = names(fills), breaks = paste0("t", tkeys), labels = hm_total_labels(max_cn),
                               name = t_title, guide = guide_row(length(tkeys))) +
    xscale + yscale + ggplot2::labs(x = "Chromosome", y = NULL, title = if (loh == "panel") "Total copy number") + th
  plots = list(p_tot)
  widths = 1

  if (loh == "panel") {
    p_min = ggplot2::ggplot() + heat_layer(rects(s[ploidy == 2L & minor != 1L], "mfill")) + deco +
      ggplot2::scale_fill_manual(values = fills, limits = names(fills), breaks = paste0("m", names(mcols)), labels = hm_minor_labels(),
                                 name = "Minor-allele copies", guide = ggplot2::guide_legend(title.position = "top", order = 2)) +
      xscale + ggplot2::scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0), breaks = NULL) +
      ggplot2::labs(x = "Chromosome", y = NULL, title = "Minor-allele copies") + th
    plots = c(plots, list(p_min))
    widths = c(1, 1)
  }

  # annotation bars: the row groups (cell level, tables with a group), then the columns of `annotate`
  bars = list()
  if (show_group) bars[["group"]] = data.table(row = rows$row, value = rows$group, title = if (cell_like) "clone" else "group")
  if (!is.null(annotate)) {
    an = as.data.table(annotate)
    if (!"row" %in% names(an)) stop("plot_cn_heatmap: `annotate` needs a `row` column", call. = FALSE)
    for (k in setdiff(names(an), "row")) {
      v = as.character(an[[k]])[match(rows$row, as.character(an$row))]
      bars[[paste0("a_", k)]] = data.table(row = rows$row, value = v, title = k)
    }
  }
  if (length(bars)) {
    bp = lapply(seq_along(bars), function(i) {
      b = bars[[i]]
      lev = unique(stats::na.omit(b$value))
      cols = hm_bar_colours(lev)
      ttl = b$title[1]
      # one rectangle per run of rows with the same value; with a row gap (up to 60 rows) one per row, aligned with the
      # heatmap rows
      vk = match(b$value, names(cols), nomatch = 0L)
      per_row = row_gap > 0 && few_rows
      r = if (per_row) list(lengths = rep(1L, n), values = vk) else rle(vk)
      e = cumsum(r$lengths)
      hb = if (per_row) half else 0.5
      b = data.table(y0 = n - e + 1 - hb, y1 = n - (e - r$lengths) + hb,
                     value = factor(names(cols)[fifelse(r$values == 0L, NA_integer_, r$values)], levels = names(cols)))
      ggplot2::ggplot(b) +
        ggplot2::geom_rect(aes(xmin = 0, xmax = 1, ymin = y0, ymax = y1, fill = value), colour = NA, show.legend = c(fill = TRUE)) +
        ggplot2::scale_fill_manual(values = cols, na.value = "grey95", name = ttl, drop = FALSE,
                                   guide = ggplot2::guide_legend(nrow = if (length(cols) > 6) 2L else 1L, byrow = TRUE, title.position = "top",
                                                                 order = 2 + i)) +
        ggplot2::scale_x_continuous(expand = c(0, 0), breaks = 0.5, labels = ttl) +
        ggplot2::scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0), breaks = NULL) +
        ggplot2::labs(x = NULL, y = NULL) +
        ggplot2::theme_void(base_size = base_size) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = base_size * 0.9),
                       legend.position = "bottom", legend.justification = "left",
                       plot.title = ggplot2::element_text(face = "bold", size = base_size),
                       plot.margin = ggplot2::margin(4, 1, 2, 1))
    })
    plots = c(bp, plots)
    widths = c(rep(0.015 * sum(widths), length(bp)), widths)
  }
  cap = if (fade && any(s$f)) "Lighter colours: calls not confirmed (inherited from the clone)"
  if (length(plots) == 1L) return(plots[[1]] + ggplot2::labs(caption = cap))
  p = patchwork::wrap_plots(plots, nrow = 1, widths = widths, guides = "collect") +
    patchwork::plot_annotation(caption = cap) & ggplot2::theme(legend.position = "bottom", legend.justification = "left")
  p
}
utils::globalVariables(c("tkey", "mkey", "tfill", "mfill", "f", "y0", "y1", "k", "value"))
