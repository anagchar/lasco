# plot_cells.R
# What: single-cell genome tracks: per-cell depth log2 ratio and phased B-allele fraction with the fitted copy number
#       (clone segments inherited or confirmed in the cell, or the cell's own events in normal mode), the same tracks of
#       clone pseudobulks, and their plots (depth on the copy-number scale, or the classic log2 figure of lasco 0.2.2).
# Why: the caller's tables say which states a cell carries; the tracks show the data behind them, one cell at a time.
# Inputs: a features object ([cell_features()]: `win`, `votes`, `atoms`, `cells`) and a caller result
#         ([call_scn()] / [read_lasco()]); for the clone tracks the tumour-mode result alone.
# Outputs: [cell_tracks()] / [clone_tracks()] long tables; [plot_cell_tracks()] / [plot_clone_tracks()] a patchwork
#          plot; [plot_cells_pdf()] / [plot_clones_pdf()] a multi-page PDF.
# See also: clones_states.R (clone_profiles(), the same depth scale for clone pseudobulks).

# nominal allele-specific state of a call label (normal mode events) relative to the chromosome's ploidy: diploid
# (loss 1:0, cnloh 2:0, gain 2:1, ...) or haploid (male chrX / chrY: loss / del 0:0, gain 2:0, amp 3:0, as
# state_label() names haploid states); NA for a label without a nominal state
label_states = function() {
  data.table(label = c("neutral", "loss", "cnloh", "gain", "gain_as", "amp", "del"),
             state = c("1:1", "1:0", "2:0", "2:1", "3:0", "3:1", "0:0"),
             state_hap = c("1:0", "0:0", NA, "2:0", "2:0", "3:0", "0:0"))
}
event_state = function(label, ploidy) {
  ls_ = label_states()
  k = match(label, ls_$label)
  fifelse(ploidy == 1L, ls_$state_hap[k], ls_$state[k])
}

# colours of the state labels (ggsci npg); `labels`: also a colour for every other label present (e.g. the tumour
# label "imbalance", or labels of a newer caller), so that no segment falls on the scale's NA colour
state_colours = function(labels = NULL) {
  cols = c(neutral = "grey30", loss = "#4DBBD5", del = "#3C5488", cnloh = "#00A087", gain = "#F39B7F",
           gain_as = "#7E6148", amp = "#DC0000", imbalance = "#E64B35")
  extra = setdiff(unique(stats::na.omit(as.character(labels))), names(cols))
  if (length(extra)) {
    pal = c("#8491B4", "#91D1C2", "#B09C85", "#F0B400", "#6F2DA8")
    cols = c(cols, stats::setNames(rep_len(pal, length(extra)), extra))
  }
  cols
}

# depth normalisation of a features object, from its notes ("depth: <method> ..."); NA when not noted
features_depth_method = function(features) {
  l = grep("^depth: ", features$notes %||% character(), value = TRUE)
  if (length(l)) sub("^depth: ([A-Za-z0-9_]+).*$", "\\1", l[1]) else NA_character_
}

# chromosome offsets on a concatenated genome axis
genome_layout = function(windows) {
  g = as.data.table(windows)[, .(len = max(end)), by = chrom]
  g = g[order(chrom_rank(chrom))]
  g[, offset := c(0, cumsum(as.numeric(len))[-.N])]
  g[, `:=`(mid = offset + len / 2, shade = seq_len(.N) %% 2L == 0L)]
  g[]
}

#' Single-cell depth and B-allele fraction tracks
#'
#' Builds, for a set of cells, the data behind [plot_cell_tracks()]:
#' - `depth`: per cell and window the log2 ratio `log2((x + 0.5) / (e + 0.5))` of the features' 1 Mb windows, of
#'   `agg` windows and of the further window sizes of `bins`, if any (`size` tells them apart; the plots draw one size
#'   per figure, see [plot_cell_tracks()]). As in [clone_profiles()], relative to the reference pool when it has at least `min_ref` cells
#'   and centred on the cell's autosomal median, so the track is on the scale of the clone segments. The
#'   copy-number baseline (`base`, the copy number at log2 0) follows the caller's expected depth. Tumour mode: the
#'   chromosome's ploidy with a reference pool, else 2 whatever the features' depth method (as [caller_tumour()]
#'   scores the cells: without a pool a male chrX sits at log2 -1). Normal mode: the chromosome's ploidy when the
#'   depth is relative to other cells of the sample (a reference pool, or the features' `celltype` / `loo` depth),
#'   else 2 (`model` depth); without a depth method in the features' notes, the ploidy.
#'   When the result's `clones` has a `baseline` column (the clone's ploidy baseline B, with absolute copy-number
#'   states), `base` is scaled by B / 2 for the cell's clone (NA or no column: 2, i.e. unchanged).
#' - `baf`: per cell and window the oriented haplotype-A fraction `nA / (nA + nB)` of the cell's molecule votes, in
#'   `agg` windows and in the windows of every size of `bins` above `agg`, if any (`size`; each size oriented on its
#'   own windows).
#'   Phase blocks are oriented with [orient_blocks()] (ties dropped) by a leave-one-out pseudobulk: of the cell's
#'   clone (`orient = "clone"`, the confirmation's orientation) or of all cells (`"pseudobulk"`); `"none"` keeps
#'   the phased haplotypes as they are (meaningful with chromosome-wide phasing). `"auto"`: `"clone"` in tumour mode,
#'   `"none"` in normal mode with chromosome-wide phasing, else `"pseudobulk"`. With a phase-set cap (`phase_span`:
#'   by default the one the tumour-mode run applied, `feature_info$phase_span` of the result, on the chromosomes it
#'   capped) the phase sets of the votes are first cut into chunks of that length ([cap_phase_span()]) for the
#'   `clone` / `pseudobulk` orientation, as the caller oriented them; `"none"` is not affected.
#' - `fit`: the fitted segments of each cell. Tumour mode: the segments of the cell's clone, with `source`
#'   `confirmed` (a reportable call with `source` confirmed: one of the cell's events in the result's `events`),
#'   `inherited` (a reportable call with `source` inherited: the clone's segment carried to the cell without its own
#'   confirmation), or `clone` (neutral, or a clone segment without a reportable call in the cell). Normal mode: the cell's events (nominal states of their labels: loss 1:0,
#'   cnloh 2:0, gain 2:1, gain_as 3:0, amp 3:1, del 0:0; on a haploid chromosome loss 0:0, gain 2:0, amp 3:0; a gain
#'   event with `config` 3:0, [caller_normal()] with `loh_label = "z"` or the window gain rule, as gain_as; other
#'   gain configurations, e.g. 2:1, 3:1 or 4:1 of a window gain, as an ordinary gain) on a neutral baseline; events without coordinates take those of their `top_region`, else the whole chromosome.
#'   Expected log2 `c * log2(max(cn, 0.2) / base)` (`c` the clone's depth contrast, 1 in normal mode or when the
#'   result has none) and expected major fraction `0.5 + a * (f - 0.5)` (`a` the clone's orientation attenuation,
#'   likewise 1); `contrast` is that `c` and `baseline` the clone's ploidy baseline B (2 without one). Haploid
#'   chromosomes are the chrX / chrY rows with `allelic_ok` FALSE in the result's regions; a result without that column
#'   is treated as diploid throughout.
#' - `meta`: one row per cell (clone, posterior, assigned, n_frag, number of confirmed / inherited segments).
#' - `genome`: chromosome offsets for a concatenated genome axis.
#'
#' Attribute `cn_max`: the upper end of the copy-number axis of [plot_cell_tracks()], the highest called total copy
#' number of the result (its clone segments in tumour mode, the nominal states of its events in normal mode; all of
#' them, not only those of `cells`), at least 4 and at most 8.
#'
#' With the default `bins` the tables are those of earlier versions (depth at 1 Mb and `agg`, BAF at `agg`), plus
#' the `size` column of `baf` and the `contrast` and `baseline` columns of `fit`. `bins = c(1e6, 5e6, 1e7)` (as the
#' command-line script asks for) adds the 10 Mb windows, which [plot_cell_tracks()] draws for shallow cells.
#' @param features features object ([cell_features()]) with `win`, `votes` and `atoms`
#' @param result caller result ([call_scn()] or [read_lasco()])
#' @param cells cells to return (default: the result's cells that are in the features)
#' @param agg size of the aggregated windows (bp; depth points and BAF)
#' @param orient phase-block orientation of the BAF (see Details)
#' @param min_ref minimal reference pool size to reference the depth to the pool
#' @param phase_span phase-set cap of the oriented BAF (bp): NULL = the span the result's run applied, on the
#'   chromosomes it applied it to (none for a result without one), a number overrides it on every chromosome, `Inf` =
#'   no cap
#' @param bins further window sizes of the depth and BAF (bp, each at least 1e6; default none): the plots pick one of
#'   the sizes per cell (see [plot_cell_tracks()]), e.g. `c(1e6, 5e6, 1e7)` for 10 Mb windows of shallow cells
#' @return list of data.tables `depth` (cell, chrom, start, end, size, log2), `baf` (cell, chrom, start, end, nA,
#'   n_hap, baf, se, size), `fit` (cell, clone, chrom, start, end, state, cn, label, source, ploidy, base, log2_exp,
#'   f_exp, contrast, baseline), `meta` and `genome`; attributes `orient`, `mode`, `agg`, `bins` and `cn_max`, and
#'   `phase_span` when the BAF used a cap
#' @export
cell_tracks = function(features, result, cells = NULL, agg = 5e6, orient = c("auto", "clone", "pseudobulk", "none"),
                       min_ref = 30, phase_span = NULL, bins = numeric()) {
  orient = match.arg(orient)
  result = relabel_legacy(result)
  if (!is.null(phase_span) && !(is.numeric(phase_span) && length(phase_span) == 1L && !is.na(phase_span) && phase_span > 0))
    stop("cell_tracks: `phase_span` must be NULL or one number > 0 (bp; Inf = no cap)", call. = FALSE)
  if (is.null(bins)) bins = numeric()
  if (!(is.numeric(bins) && all(is.finite(bins)) && all(bins >= 1e6)))
    stop("cell_tracks: `bins` must be window sizes of at least 1e6 (bp)", call. = FALSE)
  bins = sort(unique(as.numeric(bins)))
  span = phase_span %||% result$feature_info$phase_span$span
  span_chroms = if (is.null(phase_span)) result$feature_info$phase_span$chroms     # "auto": the chromosomes it capped
  win = features$win
  if (is.null(win) || is.null(features$votes) || is.null(features$atoms))
    stop("cell_tracks: `features` needs `win`, `votes` and `atoms` (cell_features(keep_votes = TRUE))")
  win = as_clone_win(win, colnames(win$x))
  fcells = colnames(win$x)
  if (is.null(cells)) cells = intersect(as.character(result$cells$cell), fcells)
  cells = unique(as.character(cells))
  miss = setdiff(cells, fcells)
  if (length(miss)) stop(sprintf("cell_tracks: %d cells are not in the features (e.g. %s)", length(miss), miss[1]))
  mode = result$mode
  regs = as.data.table(result$regions)
  haploid = character()
  if ("allelic_ok" %in% names(regs)) {
    ao = regs[class %in% c("chrom", "arm") & allelic_ok == FALSE, unique(chrom)]
    haploid = intersect(ao, c("chrX", "chrY"))
  }
  # cell -> clone, reference pool, clone parameters
  asg = if (!is.null(result$assignments)) as.data.table(result$assignments) else data.table(cell = character(), clone = character())
  ref = if ("ref_pool" %in% names(asg)) intersect(asg[ref_pool %in% TRUE, cell], fcells) else character()
  use_ref = length(ref) >= min_ref
  cl = if (!is.null(result$clones)) as.data.table(result$clones) else data.table(clone = character())
  for (k in c("c", "a", "baseline")) if (!k %in% names(cl)) cl[, (k) := rep(NA_real_, .N)]
  # copy-number baseline of the depth: the ploidy when the depth is relative to cells of the sample. Tumour mode
  # follows caller_tumour(), whose expected depth is pool-relative only with a pool, whatever the depth method
  dm = features_depth_method(features)
  rel_depth = use_ref || (mode != "tumour" && (if (is.na(dm)) mode == "normal" else dm %in% c("celltype", "loo")))
  if (orient == "auto") {
    chromwide = !is.null(features$phasing) && identical(unname(features$phasing[["detected"]]), "chromosome")
    orient = if (mode == "tumour" && nrow(asg)) "clone" else if (chromwide) "none" else "pseudobulk"
  }

  # ---- depth ----
  depth_size = function(w, size) {
    lr = log2((w$x[, cells, drop = FALSE] + 0.5) / (w$e[, cells, drop = FALSE] + 0.5))
    if (use_ref) {
      rl = log2((rowSums(w$x[, ref, drop = FALSE]) + 0.5) / (rowSums(w$e[, ref, drop = FALSE]) + 0.5))
      lr = lr - rl
    }
    auto = !w$windows$chrom %in% c(haploid, "chrX", "chrY")
    lr = sweep(lr, 2, apply(lr[auto, , drop = FALSE], 2, stats::median, na.rm = TRUE))
    ok = rowSums(w$e[, cells, drop = FALSE]) > 0
    wt = as.data.table(w$windows)[ok]
    data.table(cell = rep(cells, each = nrow(wt)), chrom = rep(wt$chrom, length(cells)), start = rep(wt$start, length(cells)),
               end = rep(wt$end, length(cells)), size = size, log2 = as.vector(lr[ok, , drop = FALSE]))
  }
  # 1 Mb and `agg` windows (the rows of earlier versions, in their order), then the other sizes of `bins`
  depth = rbind(depth_size(win, 1e6), depth_size(win_aggregate(win, agg), agg),
                rbindlist(lapply(setdiff(bins, c(1e6, agg)), function(s) depth_size(win_aggregate(win, s), s))))

  # ---- BAF ----
  # `agg` windows (as earlier versions), then every size of `bins` above it, each oriented on its own windows
  votes = as.data.table(features$votes)
  capped = orient != "none" && !is.null(span) && is.finite(span)
  if (capped) votes = cap_phase_span(votes, features$atoms, span, chroms = span_chroms)
  groups = NULL
  if (orient == "clone") groups = asg$clone[match(fcells, asg$cell)]
  baf_size = function(sz) {
    if (orient == "none") {
      at = as.data.table(features$atoms)[, .(atom, chrom, astart = start)]
      v = at[votes[cell %in% match(cells, fcells), .(cell, atom, nA, nB)], on = "atom", nomatch = NULL]
      v[, start := floor(astart / sz) * sz]
      ob = v[, .(nA = sum(nA), nB = sum(nB)), by = .(cell, chrom, start)]
    } else {
      aw = as.data.table(win_aggregate(win, sz)$windows)[, .(region = window, chrom, start, end = start + sz)]
      ob = as.data.table(orient_blocks(votes, aw, features$atoms, groups = groups, loo = TRUE))
      ob = ob[cell %in% match(cells, fcells)]
      ob = aw[ob, on = "region"][, .(cell, chrom, start, nA, nB)]
    }
    ob[, cell := fcells[cell]]
    ob[, end := start + sz]
    ob[, n_hap := nA + nB]
    ob = ob[n_hap > 0]
    ob[, baf := nA / n_hap]
    ob[, se := sqrt(pmax(baf * (1 - baf), 0.01) / n_hap)]
    ob[, .(cell, chrom, start, end, nA, n_hap, baf, se, size = sz)]
  }
  baf = rbindlist(lapply(c(agg, setdiff(bins[bins > agg], agg)), baf_size))

  # ---- fitted segments ----
  cl_of = asg$clone[match(cells, asg$cell)]
  base_of = function(ploidy) if (rel_depth) as.integer(ploidy) else rep(2L, length(ploidy))
  if (mode == "tumour" && !is.null(result$segments)) {
    seg = as.data.table(result$segments)
    if (!"label" %in% names(seg)) seg[, label := state_label(nA_of(state), nB_of(state), fifelse(chrom %in% haploid, 1L, 2L))]
    if (!"ploidy" %in% names(seg)) seg[, ploidy := fifelse(chrom %in% haploid, 1L, 2L)]
    seg = seg[, .(clone, chrom, start, end, state, label, ploidy)]
    fit = data.table(cell = cells, clone = cl_of)[!is.na(clone)][seg, on = "clone", allow.cartesian = TRUE, nomatch = NULL]
    calls = if (is.null(result$calls)) data.table() else as.data.table(result$calls)
    # caller_tumour() gives every cell its clone's segments: `source` "confirmed" (and `called`) when the cell's own
    # score passes, else "inherited" with `called` FALSE; a row counts when it is reportable (the result's events are
    # the reportable confirmed calls)
    need = c("cell", "chrom", "start", "end", "level", "source")
    calls = if (nrow(calls) && all(need %in% names(calls))) calls[level == "cell" & cell %in% cells] else data.table()
    if (nrow(calls)) {
      if (!"reportable" %in% names(calls)) calls[, reportable := TRUE]
      calls = calls[, .(src = fifelse(any(source == "confirmed" & reportable %in% TRUE), "confirmed",
                                      fifelse(any(source == "inherited" & reportable %in% TRUE), "inherited", NA_character_))),
                    by = .(cell, chrom, start, end)]
      fit[calls, src := i.src, on = .(cell, chrom, start, end)]
    } else fit[, src := NA_character_]
    fit[, source := fifelse(is.na(src), "clone", src)][, src := NULL]
    # cells without a clone: the neutral baseline
    no_cl = cells[is.na(cl_of)]
    if (length(no_cl)) fit = rbind(fit, neutral_baseline(no_cl, win$windows, haploid), fill = TRUE)
  } else {
    fit = neutral_baseline(cells, win$windows, haploid)
    ev = if (!is.null(result$events)) as.data.table(result$events)[level == "cell" & cell %in% cells] else data.table()
    if (nrow(ev)) {
      # events without coordinates (regions of a features-only run): those of the top region, else the chromosome
      ev[, `:=`(start = as.numeric(start), end = as.numeric(end))]
      if ("top_region" %in% names(ev) && all(c("region", "start", "end") %in% names(regs))) {
        k = match(ev$top_region, regs$region)
        ev[is.na(start), start := as.numeric(regs$start[k[is.na(start)]])]
        ev[is.na(end), end := as.numeric(regs$end[k[is.na(end)]])]
      }
      ce = as.data.table(win$windows)[, .(cs = min(start), cend = max(end)), by = chrom]
      ev[ce, `:=`(start = fifelse(is.na(start), as.numeric(i.cs), start), end = fifelse(is.na(end), as.numeric(i.cend), end)),
         on = "chrom"]
      # a gain with configuration 3:0 (an LOH row relabelled by depth, caller_normal(loh_label = "z"), or a window gain
      # with complete LOH, the window gain rule) is drawn as the allele-specific gain it is
      if ("config" %in% names(ev)) ev[state == "gain" & config %in% "3:0", state := "gain_as"]
      ev = ev[, .(cell, clone = NA_character_, chrom, start, end, label = state, ploidy = fifelse(chrom %in% haploid, 1L, 2L),
                  source = "confirmed")]
      ev[, state := event_state(label, ploidy)]
      fit = rbind(fit, ev, fill = TRUE)
    }
  }
  fit[, cn := nA_of(state) + nB_of(state)]
  fit[, f := fifelse(cn > 0, nA_of(state) / cn, 0.5)]
  # clone ploidy baseline B (clones$baseline; NA / absent: 2): the cell's median depth is B copies, so every baseline
  # scales by B / 2 (relative depth: ploidy x B / 2, e.g. a male chrX against a same-sex reference; model depth: B)
  fit[, b_ := as.numeric(cl$baseline[match(clone, cl$clone)])][is.na(b_), b_ := 2]
  fit[, base := base_of(ploidy) * b_ / 2]
  fit[, c_ := as.numeric(cl$c[match(clone, cl$clone)])][is.na(c_), c_ := 1]
  fit[, a_ := as.numeric(cl$a[match(clone, cl$clone)])][is.na(a_), a_ := 1]
  fit[, log2_exp := c_ * log2(pmax(cn, 0.2) / base)]   # 0.2: the floor of the clone-state depth emission
  fit[, f_exp := fifelse(ploidy == 1L, NA_real_, 0.5 + a_ * (f - 0.5))]   # haploid: no heterozygous SNPs
  setnames(fit, c("c_", "b_"), c("contrast", "baseline"))
  fit[, c("a_", "f") := NULL]
  fit = fit[order(match(cell, cells), chrom_rank(chrom), start)]
  setcolorder(fit, c("cell", "clone", "chrom", "start", "end", "state", "cn", "label", "source", "ploidy", "base",
                     "log2_exp", "f_exp", "contrast", "baseline"))

  # ---- meta ----
  ct = as.data.table(result$cells)[match(cells, cell)]
  meta = data.table(cell = cells, clone = cl_of,
                    posterior = if ("posterior" %in% names(asg)) asg$posterior[match(cells, asg$cell)] else NA_real_,
                    assigned = if ("assigned" %in% names(asg)) asg$assigned[match(cells, asg$cell)] else NA,
                    n_frag = if ("n_frag" %in% names(ct)) ct$n_frag else NA_real_,
                    stratum = if ("stratum" %in% names(ct)) ct$stratum else NA_character_)
  nsrc = fit[, .(n_confirmed = sum(source == "confirmed"), n_inherited = sum(source == "inherited")), by = cell]
  meta = nsrc[meta, on = "cell"]
  setcolorder(meta, c("cell", "clone", "posterior", "assigned", "n_frag", "stratum"))
  meta[is.na(n_confirmed), n_confirmed := 0L][is.na(n_inherited), n_inherited := 0L]

  structure(list(depth = depth[], baf = baf[], fit = fit[], meta = meta[], genome = genome_layout(win$windows)),
            orient = orient, mode = mode, phase_span = if (capped) span, agg = agg, bins = bins,
            cn_max = cn_axis_max(result_cn_max(result, haploid)),
            class = c("cell_tracks", "list"))
}
utils::globalVariables(c("src", "i.src", "c_", "a_", "log2_exp", "f_exp", "n_confirmed", "n_inherited", "baf", "se",
                         "shade", "offset", "len", "mid", "gx", "gx0", "gx1", "lt", "size", "cs", "cend", "i.cs", "i.cend", "b_",
                         "contrast"))

# the highest called total copy number of a caller result: of its clone segments (tumour mode), else of the nominal
# states of its events (normal mode; 2 without events); NA when there is nothing to read
result_cn_max = function(result, haploid = character()) {
  if (identical(result$mode, "tumour") && !is.null(result$segments) && nrow(result$segments)) {
    st = as.character(result$segments$state)
    cn = suppressWarnings(nA_of(st) + nB_of(st))
  } else {
    ev = if (!is.null(result$events)) as.data.table(result$events) else data.table()
    cn = 2
    if (nrow(ev) && all(c("state", "chrom") %in% names(ev))) {
      lab = as.character(ev$state)
      if ("config" %in% names(ev)) lab[lab == "gain" & ev$config %in% "3:0"] = "gain_as"
      s = event_state(lab, fifelse(ev$chrom %in% haploid, 1L, 2L))
      cn = c(cn, suppressWarnings(nA_of(s) + nB_of(s)))
    }
  }
  cn = cn[is.finite(cn)]
  if (length(cn)) max(cn) else NA_real_
}

# upper end of the copy-number axis of the track plots: the highest called copy number `x`, at least 4, at most 8 (not
# the run's `max_cn`: a clone with a baseline above 2 can be called above it, and its calls already reflect it)
cn_axis_max = function(x) {
  x = suppressWarnings(max(as.numeric(x), na.rm = TRUE))
  if (!is.finite(x)) x = 4
  max(4, min(x, 8))
}

# one neutral segment per chromosome and cell
neutral_baseline = function(cells, windows, haploid) {
  g = as.data.table(windows)[, .(start = min(start), end = max(end)), by = chrom]
  out = data.table(cell = rep(cells, each = nrow(g)), clone = NA_character_, chrom = rep(g$chrom, length(cells)),
                   start = rep(g$start, length(cells)), end = rep(g$end, length(cells)))
  out[, ploidy := fifelse(chrom %in% haploid, 1L, 2L)]
  out[, `:=`(state = fifelse(ploidy == 1L, "1:0", "1:1"), label = "neutral", source = "clone")]
  out[]
}

#' @export
print.cell_tracks = function(x, ...) {
  cat(sprintf("<cell_tracks> %s mode, %d cells, BAF orientation: %s\n", attr(x, "mode"), nrow(x$meta), attr(x, "orient")))
  invisible(x)
}

#' Clone pseudobulk depth and B-allele fraction tracks
#'
#' The data behind [plot_clone_tracks()], from a tumour-mode result alone (no features needed): the clone profiles
#' ([clone_profiles()], the result's `profiles`, `clone_profiles.tsv.gz` of a run directory) and clone segments.
#' - `depth`: per clone and profile window (1 Mb unless the run used another size) the pooled log2 ratio `log2`.
#' - `baf`: per clone and window the split-half oriented haplotype-A fraction `baf` (the profiles' `f`) and its number
#'   of molecule votes `n_hap`.
#' - `fit`: the clone segments with `cn`, `ploidy` (2 when the segments have none), `base` (the copy number at log2
#'   0: the profile's `base`, the chromosome's ploidy against a reference pool, else 2, times B / 2 for a clone with
#'   ploidy baseline B), expected log2 `c * log2(max(cn, 0.2) / base)` and expected major fraction
#'   `0.5 + a * (nA / (nA + nB) - 0.5)` of the state nA:nB (NA on haploid chromosomes), `contrast` (`c`, 1 when the
#'   clones table has none), `baseline` (B, 2 when it has none) and `source` "clone".
#' - `meta`: one row per clone (n_cells of its pseudobulk, baseline, contrast, attenuation, normal, size).
#' - `genome`: chromosome offsets for a concatenated genome axis.
#'
#' Clones without segments or profiles (doublet clones) are left out. Attribute `cn_max` as in [cell_tracks()].
#' @param result a tumour-mode `lasco` result ([call_scn()], [read_lasco()]) or a caller run directory
#' @param clones clones to keep (default all with segments and profiles)
#' @return list of data.tables `depth` (clone, chrom, start, end, size, log2), `baf` (clone, chrom, start, end, size,
#'   n_hap, baf), `fit` (clone, chrom, start, end, state, cn, label, source, ploidy, base, log2_exp, f_exp, contrast,
#'   baseline), `meta` and `genome`, of class `clone_tracks`; attributes `mode` and `cn_max`
#' @seealso [plot_clone_tracks()], [plot_clones_pdf()], [cell_tracks()]
#' @export
clone_tracks = function(result, clones = NULL) {
  if (is.character(result) && length(result) == 1) result = read_lasco(result)
  result = relabel_legacy(result)
  if (!inherits(result, "lasco")) stop("clone_tracks: `result` must be a lasco result or a caller run directory", call. = FALSE)
  prof = flatten_profiles(result$profiles)
  if (!identical(result$mode, "tumour") || is.null(result$segments) || !nrow(result$segments) || is.null(prof) || !nrow(prof))
    stop(sprintf("clone_tracks: needs a tumour-mode result with clone segments and clone profiles; this result is %s mode%s",
                 result$mode, if (identical(result$mode, "tumour")) " without them" else ""), call. = FALSE)
  prof = as.data.table(prof)
  miss = setdiff(c("clone", "chrom", "start", "end", "log2"), names(prof))
  if (length(miss)) stop("clone_tracks: the clone profiles lack column(s) ", paste(miss, collapse = ", "), call. = FALSE)
  seg = as.data.table(result$segments)
  prof[, clone := as.character(clone)]
  seg[, clone := as.character(clone)]
  keep = intersect(unique(seg$clone), unique(prof$clone))
  if (!is.null(clones)) {
    clones = unique(as.character(clones))
    miss = setdiff(clones, keep)
    if (length(miss)) stop(sprintf("clone_tracks: %d clone(s) without segments or profiles (e.g. %s)", length(miss), miss[1]), call. = FALSE)
    keep = clones
  }
  if (!length(keep)) stop("clone_tracks: no clone has both segments and profiles", call. = FALSE)
  prof = prof[clone %in% keep]
  seg = seg[clone %in% keep]
  if (!"size" %in% names(prof)) prof[, size := 1e6]
  if (!"base" %in% names(prof)) prof[, base := 2]
  if (!"n_cells" %in% names(prof)) prof[, n_cells := NA_integer_]
  for (k in c("f", "n_hap")) if (!k %in% names(prof)) prof[, (k) := NA_real_]
  cl = if (!is.null(result$clones)) as.data.table(result$clones) else data.table(clone = character())
  cl[, clone := as.character(clone)]
  for (k in c("c", "a", "baseline")) if (!k %in% names(cl)) cl[, (k) := rep(NA_real_, .N)]
  par = data.table(clone = keep)
  par[, `:=`(c_ = as.numeric(cl$c[match(clone, cl$clone)]), a_ = as.numeric(cl$a[match(clone, cl$clone)]),
             b_ = as.numeric(cl$baseline[match(clone, cl$clone)]))]
  par[is.na(c_), c_ := 1][is.na(a_), a_ := 1][is.na(b_), b_ := 2]

  depth = prof[, .(clone, chrom, start, end, size, log2)]
  baf = prof[!is.na(f), .(clone, chrom, start, end, size, n_hap, baf = f)]
  # segments: the depth baseline of the profile on the segment's chromosome, scaled by the clone's B / 2
  if (!"ploidy" %in% names(seg)) seg[, ploidy := 2L]
  seg[is.na(ploidy), ploidy := 2L]
  if (!"label" %in% names(seg)) seg[, label := state_label(nA_of(state), nB_of(state), ploidy)]
  fit = seg[, .(clone, chrom, start, end, state, cn = nA_of(state) + nB_of(state), label, source = "clone",
                ploidy = as.integer(ploidy))]
  pb = prof[, .(pbase = as.numeric(base[1])), by = .(clone, chrom)]
  fit[pb, pbase := i.pbase, on = .(clone, chrom)]
  fit[is.na(pbase), pbase := fifelse(ploidy == 1L, 1, 2)]
  fit[par, `:=`(contrast = i.c_, a_ = i.a_, baseline = i.b_), on = "clone"]
  fit[, base := pbase * baseline / 2][, pbase := NULL]
  fit[, log2_exp := contrast * log2(pmax(cn, 0.2) / base)]
  fit[, f_exp := fifelse(ploidy == 1L | cn == 0, NA_real_, 0.5 + a_ * (nA_of(state) / pmax(cn, 1) - 0.5))]
  fit[, a_ := NULL]
  fit = fit[order(match(clone, keep), chrom_rank(chrom), start)]
  setcolorder(fit, c("clone", "chrom", "start", "end", "state", "cn", "label", "source", "ploidy", "base", "log2_exp",
                     "f_exp", "contrast", "baseline"))
  nc = prof[, .(n_cells = n_cells[1], size = size[1]), by = clone]
  meta = data.table(clone = keep, n_cells = nc$n_cells[match(keep, nc$clone)], baseline = par$b_, contrast = par$c_,
                    attenuation = par$a_, normal = if ("normal" %in% names(cl)) cl$normal[match(keep, cl$clone)] %in% TRUE else keep == "N0",
                    size = nc$size[match(keep, nc$clone)])
  g = genome_layout(rbind(prof[, .(chrom, end)], seg[, .(chrom, end = as.numeric(end))]))
  structure(list(depth = depth[], baf = baf[], fit = fit[], meta = meta[], genome = g), mode = "tumour",
            cn_max = cn_axis_max(result_cn_max(result)), class = c("clone_tracks", "list"))
}
utils::globalVariables(c("pbase", "i.pbase", "i.c_", "i.a_", "i.b_", "n_cells", "attenuation"))

#' @export
print.clone_tracks = function(x, ...) {
  cat(sprintf("<clone_tracks> %d clones: %s\n", nrow(x$meta), paste(x$meta$clone, collapse = ", ")))
  invisible(x)
}

# ---- plots -------------------------------------------------------------------------------------------

need_plot_pkgs = function(where = "plot_cell_tracks") {
  for (p in c("ggplot2", "patchwork"))
    if (!requireNamespace(p, quietly = TRUE))
      stop(sprintf("%s: needs the `%s` package (install.packages(\"%s\"))", where, p, p), call. = FALSE)
  if (utils::packageVersion("ggplot2") < "3.4.0")
    stop(sprintf("%s: needs ggplot2 >= 3.4.0 (`linewidth`), found %s", where, utils::packageVersion("ggplot2")), call. = FALSE)
}

theme_tracks = function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(axis.line.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(), legend.position = "right",
                   plot.title = ggplot2::element_text(face = "bold", size = base_size),
                   plot.margin = ggplot2::margin(2, 5, 2, 5))
}

# add genome-axis coordinates
to_genome = function(d, g, cols = c("start", "end")) {
  d = copy(d)
  off = g$offset[match(d$chrom, g$chrom)]
  d[, gx0 := get(cols[1]) + off][, gx1 := get(cols[2]) + off][, gx := (gx0 + gx1) / 2]
  d[!is.na(gx)]
}

chrom_shading = function(g) {
  sh = g[shade == TRUE]
  ggplot2::geom_rect(data = sh, ggplot2::aes(xmin = offset, xmax = offset + len, ymin = -Inf, ymax = Inf),
                     inherit.aes = FALSE, fill = "grey93", colour = NA)
}

chrom_axis = function(g, labels = TRUE) {
  lab = sub("^chr", "", g$chrom)
  ggplot2::scale_x_continuous(breaks = g$mid, labels = if (labels) lab else NULL, expand = c(0, 0),
                              limits = c(0, max(g$offset + g$len)))
}

points_layer = function(..., raster = TRUE) {
  if (raster) ggrastr::rasterise(ggplot2::geom_point(...), dpi = 200) else ggplot2::geom_point(...)
}

# ---- graphics devices ----
# thin wrappers of the base devices (mocked in the tests)
has_cairo = function() isTRUE(capabilities("cairo"))
pdf_cairo = function(...) grDevices::cairo_pdf(...)
pdf_plain = function(...) grDevices::pdf(...)

# call `open` (a device-opening function) and return the number of the device it really opened (NULL: none). A
# warning or an error counts as a failure: a device it left open is closed again
open_device_checked = function(open) {
  before = grDevices::dev.list()
  ok = tryCatch({ open(); TRUE }, warning = function(w) FALSE, error = function(e) FALSE)
  new = setdiff(grDevices::dev.list(), before)
  if (!ok) {
    for (d in new) close_device(d)
    return(NULL)
  }
  if (length(new)) new[length(new)] else NULL
}

# close device `dev` if it is open (never the null device) and make `prev` current again if it is still open
close_device = function(dev, prev = NULL) {
  if (length(dev) == 1 && !is.na(dev) && dev > 1 && dev %in% grDevices::dev.list()) grDevices::dev.off(dev)
  if (length(prev) == 1 && !is.na(prev) && prev > 1 && prev %in% grDevices::dev.list()) grDevices::dev.set(prev)
  invisible()
}

# open a PDF device on `file`: cairo_pdf() when R reports cairo and it really opens a device (on some systems it
# reports the capability but cannot load cairo and opens nothing), else pdf(); the number of the opened device, now
# current. Stops when neither opens a device
open_pdf_device = function(file, width, height) {
  dev = if (has_cairo()) open_device_checked(function() pdf_cairo(file, width = width, height = height, onefile = TRUE))
  if (is.null(dev)) dev = open_device_checked(function() pdf_plain(file, width = width, height = height, onefile = TRUE))
  if (is.null(dev)) stop(sprintf("plot_cells_pdf: could not open a PDF device on %s (neither grDevices::cairo_pdf() nor grDevices::pdf())",
                                 file), call. = FALSE)
  grDevices::dev.set(dev)
  dev
}

# can ggrastr rasterise here? A rasterised layer is drawn once on a throw-away pdf(NULL) device (ggrastr renders with
# a Cairo-based device, which can be missing or fail to load; that shows only when the plot is drawn). Checked once
# per session; FALSE without ggrastr
.lasco_raster = new.env(parent = emptyenv())
raster_probe = function() {
  p = ggplot2::ggplot(data.frame(x = 1:2, y = 1:2), ggplot2::aes(x, y)) + ggrastr::rasterise(ggplot2::geom_point(), dpi = 20)
  prev = grDevices::dev.cur()
  dev = open_device_checked(function() pdf_plain(NULL))
  if (is.null(dev)) stop("no device to draw on")
  on.exit(close_device(dev, prev), add = TRUE)
  grDevices::dev.set(dev)
  print(p)
  TRUE
}
raster_ok = function() {
  if (!requireNamespace("ggrastr", quietly = TRUE)) return(FALSE)
  if (is.null(.lasco_raster$ok)) {
    why = tryCatch({ raster_probe(); NULL }, warning = function(w) conditionMessage(w), error = function(e) conditionMessage(e))
    .lasco_raster$ok = is.null(why)
    if (!is.null(why)) message("raster = TRUE: ggrastr cannot rasterise here (", why, "); the 1 Mb points are drawn unrasterised")
  }
  .lasco_raster$ok
}

#' Plot the tracks of one cell
#'
#' `style = "cn"` (the default): three stacked panels on a concatenated genome axis, the same figure as
#' [plot_clone_tracks()] draws for a clone pseudobulk.
#' - Depth on the copy-number scale: each window's log2 ratio converted to copies, `base * 2^(log2 / c)` with `base`
#'   the copy-number baseline of the fitted segment under the window and `c` the clone's depth contrast (1 in normal
#'   mode), with light lines at every whole copy number. The axis reaches `cn_max` copies (points above are drawn on
#'   its top edge). One window size per figure (`bin`, named in the title): with `bin = "auto"` 1 Mb for a cell with at
#'   least 100,000 fragments, 5 Mb from 20,000, else 10 Mb (5 Mb when the fragment count is unknown; the nearest
#'   size the tracks have when they lack it: tracks of `cell_tracks()` with its default `bins` have 1 Mb and `agg`
#'   windows only, `cell_tracks(bins = c(1e6, 5e6, 1e7))` adds the 10 Mb windows for shallow cells). Points are
#'   larger the fewer windows there are. The fitted copy number
#'   is a thin dark line; segments off the baseline or with LOH longer than 8 Mb carry their nA:nB state above it.
#' - Oriented B-allele fraction in windows of the same size, but not below the tracks' `agg` windows (BAF of single
#'   cells is too sparse at 1 Mb), with thin dark lines at the expected major and minor fractions (none on haploid
#'   chromosomes) and a guide at 0.5.
#' - A strip of the copies of the minor allele (black none, i.e. LOH; grey one; green two or more; nothing on haploid
#'   chromosomes), with the chromosome labels under it.
#'
#' Points are coloured by the total copy number of their segment relative to the chromosome's baseline (2 copies, 1
#' on haploid chromosomes), with the colours of [plot_cn_heatmap()] (a mid grey at the baseline). Segments not
#' confirmed in the cell (inherited from the clone, or a clone segment without a reportable call) are drawn lighter,
#' as the heatmap draws inherited calls. The panels carry no legend: [plot_cells_pdf()] adds one per page.
#'
#' `style = "classic"` draws the figure of lasco 0.2.2 and earlier: the depth log2 ratio (grey: 1 Mb windows; black:
#' `agg` windows) with the expected log2 of the fitted segments; the oriented B-allele fraction (`agg` windows, point
#' size by the number of molecule votes) with the expected major / minor fractions; a ribbon of the fitted nA:nB states
#' (labelled when longer than 20 Mb), with segments confirmed in the cell outlined. Segments are coloured by state
#' label; inherited segments are dashed. `bin` and `cn_max` do not apply to it, `ylim_log2` only to it.
#'
#' Tracks of earlier versions (1 Mb and `agg` windows only, no `contrast`) plot in both styles; the cn style recovers
#' each clone's contrast from the expected log2 of its segments off the baseline. Needs ggplot2 and
#' patchwork (ggrastr, when installed, rasterises the points; when it cannot rasterise here, e.g. without a working
#' Cairo, the points are drawn unrasterised, with one message per session).
#' @param tracks [cell_tracks()] output
#' @param cell cell barcode
#' @param ylim_log2 limits of the log2 track of the classic style (points outside are squished onto the border); the cn
#'   style does not use it and says so with a message when it is given
#' @param min_hap minimal number of molecule votes of a BAF point
#' @param raster rasterise the points (ggrastr)
#' @param base_size base font size
#' @param style "cn" (depth on the copy-number scale) or "classic" (the figure of lasco 0.2.2)
#' @param bin window size of the depth points (bp; one of the tracks' sizes), or "auto" (by the cell's fragment count)
#' @param cn_max upper end of the copy-number axis (NULL: the tracks' `cn_max` attribute, else the highest copy number
#'   of their segments, between 4 and 8)
#' @return a patchwork object
#' @export
plot_cell_tracks = function(tracks, cell, ylim_log2 = c(-2, 2), min_hap = 3, raster = TRUE, base_size = 11,
                            style = c("cn", "classic"), bin = "auto", cn_max = NULL) {
  style = match.arg(style)
  need_plot_pkgs()
  if (style == "cn" && !missing(ylim_log2)) message(YLIM_CN_MSG)
  if (length(cell) != 1) stop("plot_cell_tracks: `cell` must be one cell barcode")
  if (!cell %in% tracks$meta$cell) stop("plot_cell_tracks: cell not in the tracks: ", cell)
  if (style == "classic") return(plot_cell_tracks_classic(classic_tracks(tracks), cell, ylim_log2, min_hap, raster, base_size))
  raster = isTRUE(raster) && raster_ok()
  u = cell_unit(tracks, cell, bin = bin, min_hap = min_hap)
  plot_track_unit(u, tracks$genome, track_cn_max(tracks, cn_max, "plot_cell_tracks"), raster, base_size)
}

YLIM_CN_MSG = "ylim_log2 applies to style = \"classic\" only; the cn style's axis is set by cn_max"

# the rows of the classic figure: 1 Mb and `agg` depth windows, `agg` BAF windows (tracks of earlier versions have no
# other sizes: their `agg` is the depth size that is not 1 Mb)
classic_tracks = function(tracks) {
  agg = tracks_agg(tracks)
  tracks$depth = tracks$depth[size %in% c(1e6, agg)]
  if ("size" %in% names(tracks$baf)) tracks$baf = tracks$baf[size == agg]
  tracks
}
tracks_agg = function(tracks) {
  a = attr(tracks, "agg")
  if (is.numeric(a) && length(a) == 1) return(a)
  s = setdiff(unique(tracks$depth$size), 1e6)
  if (length(s)) min(s) else 1e6
}

# the classic figure (lasco <= 0.2.2)
plot_cell_tracks_classic = function(tracks, cell, ylim_log2 = c(-2, 2), min_hap = 3, raster = TRUE, base_size = 11) {
  raster = isTRUE(raster) && raster_ok()
  cc = cell
  g = tracks$genome
  m = tracks$meta[cell == cc]
  if (!nrow(m)) stop("plot_cell_tracks: cell not in the tracks: ", cc)
  d = to_genome(tracks$depth[cell == cc], g)
  b = to_genome(tracks$baf[cell == cc & n_hap >= min_hap], g)
  f = to_genome(tracks$fit[cell == cc], g)
  f[, lt := fifelse(source == "inherited", "inherited", fifelse(source == "confirmed", "confirmed", "clone"))]
  if (length(cc) != 1) stop("plot_cell_tracks: `cell` must be one cell barcode")
  cols = state_colours(f$label)
  aes = ggplot2::aes
  # identical scales (limits, key widths) in every panel, so that patchwork collects one legend
  lt_lim = intersect(c("clone", "confirmed", "inherited"), unique(f$lt))
  lab_lim = intersect(names(cols), unique(f$label))
  lt_scale = ggplot2::scale_linetype_manual(values = c(clone = "solid", confirmed = "solid", inherited = "22"),
                                            limits = lt_lim, name = "segment")
  col_scale = ggplot2::scale_colour_manual(values = cols, limits = lab_lim, name = "state")
  title = sprintf("%s  |  clone %s%s  |  %s fragments  |  %d confirmed, %d inherited segments", cc,
                  ifelse(is.na(m$clone), "-", m$clone),
                  ifelse(is.na(m$posterior), "", sprintf(" (p %.2f%s)", m$posterior, ifelse(m$assigned %in% FALSE, ", unassigned", ""))),
                  ifelse(is.na(m$n_frag), "?", format(round(m$n_frag), big.mark = ",")), m$n_confirmed, m$n_inherited)

  # depth
  d1 = d[size == 1e6]; d5 = d[size != 1e6]
  sq = function(v) pmin(pmax(v, ylim_log2[1]), ylim_log2[2])
  pd = ggplot2::ggplot() + chrom_shading(g) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    points_layer(data = d1, aes(gx, sq(log2)), colour = "grey60", size = 0.15, alpha = 0.5, raster = raster) +
    ggplot2::geom_point(data = d5, aes(gx, sq(log2)), colour = "black", size = 0.5) +
    ggplot2::geom_segment(data = f, aes(x = gx0, xend = gx1, y = sq(log2_exp), yend = sq(log2_exp), colour = label,
                                        linetype = lt), linewidth = 1) +
    ggplot2::scale_y_continuous(limits = ylim_log2, name = "log2 ratio") +
    col_scale + lt_scale + chrom_axis(g, FALSE) + ggplot2::labs(x = NULL, title = title) + theme_tracks(base_size)

  # BAF
  fb = rbind(f[!is.na(f_exp), .(gx0, gx1, y = f_exp, label, lt)], f[!is.na(f_exp) & f_exp != 0.5, .(gx0, gx1, y = 1 - f_exp, label, lt)])
  pb = ggplot2::ggplot() + chrom_shading(g) +
    ggplot2::geom_hline(yintercept = 0.5, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_point(data = b, aes(gx, baf, size = n_hap), colour = "black", alpha = 0.6, stroke = 0) +
    ggplot2::geom_segment(data = fb, aes(x = gx0, xend = gx1, y = y, yend = y, colour = label, linetype = lt),
                          linewidth = 1) +
    ggplot2::scale_size_area(max_size = 1.6, name = "votes", guide = "none") +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), name = "BAF") +
    col_scale + lt_scale + chrom_axis(g, FALSE) + ggplot2::labs(x = NULL) + theme_tracks(base_size)

  # nA:nB ribbon
  pr =ggplot2::ggplot(f) +
    ggplot2::geom_rect(aes(xmin = gx0, xmax = gx1, ymin = 0, ymax = 1, fill = label),
                       colour = ifelse(f$lt == "confirmed", "black", NA), linewidth = 0.4) +
    ggplot2::geom_text(data = f[label != "neutral" & (gx1 - gx0) > 2e7], aes(x = gx, y = 0.5, label = state),
                       size = base_size / 4, colour = "white") +
    ggplot2::scale_fill_manual(values = cols, limits = lab_lim, name = "state", guide = "none") +
    ggplot2::scale_y_continuous(breaks = NULL, name = "nA:nB", expand = c(0, 0)) +
    chrom_axis(g, TRUE) + ggplot2::labs(x = NULL) + theme_tracks(base_size) +
    ggplot2::theme(axis.line.y = ggplot2::element_blank())
  patchwork::wrap_plots(pd, pb, pr, ncol = 1, heights = c(1.3, 1, 0.25), guides = "collect")
}
utils::globalVariables("y")

# ---- the copy-number style (cells and clones) ----------------------------------------------------------------------

# colours of the copy-number style: the heatmap's total keys (8 copies at the top of the scale whatever the axis) with
# a mid grey at the baseline (the heatmap's light grey vanishes as points on white), the minor-allele keys of the
# heatmap; each also blended toward white (key + "f"), for the segments not confirmed in a cell
TRACK_MAX_CN = 8L
TRACK_NEUTRAL = "#9E9E9E"
track_total_colours = function() {
  tc = hm_total_colours(TRACK_MAX_CN)
  tc["0"] = TRACK_NEUTRAL
  c(tc, stats::setNames(hm_blend(tc, 0.5), paste0(names(tc), "f")))
}
track_minor_colours = function() {
  mc = hm_minor_colours()
  c(mc, stats::setNames(hm_blend(mc), paste0(names(mc), "f")))
}

# a window size in words: 1e6 -> "1 Mb"
fmt_bin = function(x) sprintf("%s Mb", format(x / 1e6, trim = TRUE, drop0trailing = TRUE))

# the size of `sizes` nearest to `want` (on a log scale; a tie goes to the larger)
nearest_size = function(want, sizes) {
  sizes = sort(unique(sizes))
  d = abs(log(sizes / want))
  sizes[max(which(d <= min(d) + 1e-9))]
}

# window size of the depth points: a size of the tracks, or by the cell's fragment count ("auto": 1 Mb from 100,000,
# 5 Mb from 20,000, else 10 Mb; 5 Mb without a count), the nearest size the tracks have
pick_bin = function(bin, n_frag, sizes, where = "plot_cell_tracks") {
  if (identical(bin, "auto")) {
    want = if (length(n_frag) != 1 || is.na(n_frag)) 5e6 else if (n_frag >= 1e5) 1e6 else if (n_frag >= 2e4) 5e6 else 1e7
    return(nearest_size(want, sizes))
  }
  if (!(is.numeric(bin) && length(bin) == 1 && !is.na(bin) && any(abs(sizes - bin) < 1e-6)))
    stop(sprintf("%s: `bin` must be \"auto\" or one of the window sizes of the tracks (%s)", where,
                 paste(format(sort(unique(sizes)), scientific = FALSE, big.mark = ","), collapse = ", ")), call. = FALSE)
  sizes[which.min(abs(sizes - bin))]
}

# upper end of the copy-number axis: given, else the tracks' attribute, else from their segments
track_cn_max = function(tracks, cn_max = NULL, where = "plot_cell_tracks") {
  if (!is.null(cn_max)) {
    if (!(is.numeric(cn_max) && length(cn_max) == 1 && is.finite(cn_max) && cn_max >= 1))
      stop(sprintf("%s: `cn_max` must be NULL or one number >= 1", where), call. = FALSE)
    return(as.numeric(cn_max))
  }
  a = attr(tracks, "cn_max")
  if (is.numeric(a) && length(a) == 1 && is.finite(a)) return(a)
  cn_axis_max(tracks$fit$cn)
}

# the fitted segment under each window (`p`: chrom, start, end): of the segments that hold the window's middle, a call
# (label other than neutral) before a neutral row (normal mode: the cell's events on its whole-chromosome neutral row,
# also when an event spans the whole chromosome), then the shortest; else the nearest segment on its chromosome; `k_` the row of `f` (NA: no
# segment on the chromosome)
seg_under = function(p, f) {
  p = copy(p)[, `:=`(id_ = .I, m_ = (start + end) / 2, k_ = NA_integer_)]
  is_call = if ("label" %in% names(f)) !(f$label %in% "neutral") else rep(FALSE, nrow(f))
  fs = f[, .(chrom, s0 = start, s1 = end, len_ = end - start, call_ = is_call, k_ = .I)]
  if (!nrow(p) || !nrow(fs)) return(p)
  # a window under an event and the neutral row matches both (data.table allows that for non-equi joins anyway)
  hit = fs[p, on = .(chrom, s0 <= m_, s1 > m_), .(id_ = i.id_, k_ = x.k_, len_ = x.len_, call_ = x.call_), nomatch = NULL,
           allow.cartesian = TRUE]
  hit = hit[order(id_, -call_, len_)][!duplicated(id_)]
  p[hit, k_ := i.k_, on = "id_"]
  miss = p[is.na(k_)]
  if (nrow(miss)) {
    nn = fs[miss, on = "chrom", .(id_ = i.id_, k_ = x.k_, d_ = pmax(x.s0 - i.m_, i.m_ - x.s1, 0)), nomatch = NULL,
            allow.cartesian = TRUE]
    nn = nn[order(id_, d_)][!duplicated(id_)]
    p[nn, k_ := i.k_, on = "id_"]
  }
  p
}
utils::globalVariables(c("id_", "m_", "k_", "s0", "s1", "len_", "d_", "call_", "x.call_", "i.id_", "x.k_", "x.len_", "x.s0", "x.s1", "i.m_",
                         "i.k_", "cnv", "col", "tkey", "mkey", "tcol", "mcol", "faded", "yl", "yt", "vj", "minor"))

# the depth contrast of tracks of earlier versions (a fit without `contrast`), per clone from the expected log2 of its
# segments off the baseline, log2_exp = c * log2(max(cn, 0.2) / base): the median of their ratios; 1 for a clone
# without such a segment (every point then sits at the baseline, whatever c) or without `log2_exp`
old_contrast = function(f) {
  if (!all(c("log2_exp", "cn", "base") %in% names(f))) return(rep(1, nrow(f)))
  cl = if ("clone" %in% names(f)) as.character(f$clone) else rep(NA_character_, nrow(f))
  r = f$log2_exp / log2(pmax(f$cn, 0.2) / f$base)
  ok = is.finite(r) & f$cn != f$base
  m = tapply(r[ok], factor(cl[ok], exclude = NULL), stats::median)
  out = as.vector(m)[match(cl, names(m))]
  out[!is.finite(out)] = 1
  out
}

# one figure's data: depth windows (chrom, start, end, log2), BAF windows (chrom, start, end, baf) and the fitted
# segments (chrom, start, end, state, cn, ploidy, base, f_exp, contrast (optional), faded) on the genome axis, the
# points keyed by the segment under them. `mirror`: also the minor fraction's line (cells; clone pseudobulks are
# oriented to the major allele)
track_unit = function(depth, baf, fit, g, mirror, title) {
  f = copy(fit)
  if (!"contrast" %in% names(f)) f[, contrast := old_contrast(f)]
  f[is.na(contrast), contrast := 1]
  f[, minor := pmin(nA_of(state), nB_of(state))]
  f[, tkey := hm_total_key(cn, ploidy, TRACK_MAX_CN)]
  f[, mkey := hm_minor_key(minor, ploidy)]
  f[, tcol := hm_fade_key(tkey, faded, "0")]
  f[, mcol := hm_fade_key(mkey, faded, "1")]
  key = function(p) {
    p = seg_under(p, f)
    p[, col := f$tcol[k_]][is.na(col), col := "0"]
    p
  }
  d = key(depth)
  d[, cnv := fifelse(is.na(k_), 2, f$base[k_]) * 2^(log2 / fifelse(is.na(k_), 1, f$contrast[k_]))]
  # a chromosome's last BAF window ends at start + size, past the chromosome's end: drawn at the middle of its part
  # inside the chromosome
  b = key(copy(baf)[, end := pmin(end, g$len[match(chrom, g$chrom)])])
  f = to_genome(f, g)
  list(depth = to_genome(d, g), baf = to_genome(b, g), fit = f, lines = cut_overlaps(f), mirror = mirror, title = title)
}

# the fitted lines: a segment that overlaps others drawn over it (a call over a neutral row, as in seg_under(), else a
# shorter segment) only where they do not cover it, so that one line is drawn at each position
cut_overlaps = function(f) {
  len = f$gx1 - f$gx0
  cl = if ("label" %in% names(f)) !(f$label %in% "neutral") else rep(FALSE, nrow(f))
  parts = lapply(seq_len(nrow(f)), function(i) {
    over = (cl > cl[i] | (cl == cl[i] & len < len[i])) & f$gx0 < f$gx1[i] & f$gx1 > f$gx0[i]
    h = f[over, .(gx0, gx1)]
    if (!nrow(h)) return(f[i])
    pc = hm_minus(f[i, .(gx0, gx1)], h)
    if (!nrow(pc)) return(NULL)
    r = f[rep(i, nrow(pc))]
    r[, `:=`(gx0 = pc$gx0, gx1 = pc$gx1, gx = (pc$gx0 + pc$gx1) / 2)]
  })
  out = rbindlist(parts)
  if (!nrow(out)) f[0] else out
}

# the figure of a cell
cell_unit = function(tracks, cc, bin = "auto", min_hap = 3) {
  m = tracks$meta[cell == cc]
  bd = pick_bin(bin, m$n_frag, unique(tracks$depth$size))
  agg = tracks_agg(tracks)
  has_bs = "size" %in% names(tracks$baf)
  bsz = if (has_bs) unique(stats::na.omit(tracks$baf$size)) else numeric()
  # no BAF window at all (e.g. no allele votes): the size the BAF would have, for the title
  bb = if (length(bsz)) nearest_size(max(bd, agg), bsz) else max(bd, agg)
  d = tracks$depth[cell == cc & size == bd, .(chrom, start, end, log2)]
  b = tracks$baf[cell == cc & n_hap >= min_hap]
  if (has_bs) b = b[size == bb]
  f = tracks$fit[cell == cc]
  f = f[, faded := source != "confirmed"]
  title = sprintf("%s  |  clone %s%s  |  %s fragments  |  %d confirmed, %d inherited segments  |  %s bins%s", cc,
                  ifelse(is.na(m$clone), "-", m$clone),
                  ifelse(is.na(m$posterior), "", sprintf(" (p %.2f%s)", m$posterior, ifelse(m$assigned %in% FALSE, ", unassigned", ""))),
                  ifelse(is.na(m$n_frag), "?", format(round(m$n_frag), big.mark = ",")), m$n_confirmed, m$n_inherited,
                  fmt_bin(bd), if (bb != bd) sprintf(" (BAF %s)", fmt_bin(bb)) else "")
  track_unit(d, b[, .(chrom, start, end, baf)], f, tracks$genome, mirror = TRUE, title)
}

# point size by the number of depth points of a figure
track_point_size = function(n) if (n > 1500) 1.1 else if (n > 400) 1.9 else 2.5

# the three panels of a figure (`u`: track_unit()) on genome `g`, the copy-number axis up to `cn_max`
plot_track_unit = function(u, g, cn_max, raster, base_size = 11) {
  aes = ggplot2::aes
  top = cn_max + 0.6
  s = track_point_size(nrow(u$depth))
  pal = track_total_colours()
  th = theme_tracks(base_size) + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(2, 6, 1, 6))
  vl = if (nrow(g) > 1) ggplot2::geom_vline(xintercept = g$offset[-1], colour = "grey85", linewidth = 0.25)
  f = u$fit
  ln = u$lines
  ln[, yl := pmin(cn, top)]
  d = u$depth[, .(gx, y = pmin(cnv, top), col)]
  lab = ln[(tkey != "0" | (ploidy == 2L & minor == 0L)) & (gx1 - gx0) > 8e6]
  # above the line, or under it near the top of the axis (where the squished points are)
  lab[, `:=`(yt = fifelse(yl > top - 1.2, yl - 0.15, yl + 0.15), vj = fifelse(yl > top - 1.2, 1, 0))]

  p1 = ggplot2::ggplot() + ggplot2::geom_hline(yintercept = 0:floor(top), colour = "grey92", linewidth = 0.25) + vl +
    points_layer(data = d, aes(gx, y, colour = col), size = s, stroke = 0, alpha = 0.8, raster = raster) +
    ggplot2::geom_segment(data = ln, aes(x = gx0, xend = gx1, y = yl, yend = yl), colour = "grey10", linewidth = 0.5) +
    ggplot2::geom_text(data = lab, aes(gx, yt, label = state, vjust = vj), size = base_size / 4.2, colour = "grey10",
                       check_overlap = TRUE) +
    ggplot2::scale_colour_manual(values = pal, guide = "none") + chrom_axis(g, FALSE) +
    ggplot2::scale_y_continuous(limits = c(0, top), breaks = seq(0, cn_max, by = if (cn_max > 5) 2 else 1),
                                expand = ggplot2::expansion(add = 0.15), name = "copy number") +
    ggplot2::labs(x = NULL, title = u$title) + th

  fe = ln[!is.na(f_exp)]
  fl = if (u$mirror) rbind(fe[, .(gx0, gx1, y = f_exp)], fe[f_exp != 0.5, .(gx0, gx1, y = 1 - f_exp)]) else fe[, .(gx0, gx1, y = f_exp)]
  p2 = ggplot2::ggplot() + vl + ggplot2::geom_hline(yintercept = 0.5, colour = "grey75", linewidth = 0.3) +
    points_layer(data = u$baf, aes(gx, baf, colour = col), size = s, stroke = 0, alpha = 0.8, raster = raster) +
    ggplot2::geom_segment(data = fl, aes(x = gx0, xend = gx1, y = y, yend = y), colour = "grey10", linewidth = 0.5) +
    ggplot2::scale_colour_manual(values = pal, guide = "none") + chrom_axis(g, FALSE) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), name = "BAF") + ggplot2::labs(x = NULL) + th

  st = f[ploidy == 2L][order(-(gx1 - gx0))]
  p3 = ggplot2::ggplot(st) +
    ggplot2::geom_rect(aes(xmin = gx0, xmax = gx1, ymin = 0, ymax = 1, fill = mcol), colour = NA) +
    ggplot2::scale_fill_manual(values = track_minor_colours(), guide = "none") +
    ggplot2::scale_x_continuous(breaks = g$mid, labels = sub("^chr", "", g$chrom), expand = c(0, 0),
                                limits = c(0, max(g$offset + g$len)), guide = ggplot2::guide_axis(check.overlap = TRUE)) +
    ggplot2::scale_y_continuous(breaks = NULL, expand = c(0, 0), limits = c(0, 1), name = "minor") + ggplot2::labs(x = NULL) + th +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                   axis.title.y = ggplot2::element_text(size = base_size * 0.75, angle = 0, vjust = 0.5))
  patchwork::wrap_plots(p1, p2, p3, ncol = 1, heights = c(1.25, 1, 0.12))
}

# the legend of a page of the copy-number style: total copy number, minor-allele copies, and what lighter colours mean
track_legend = function(haploid = TRUE, faded = TRUE, base_size = 11) {
  aes = ggplot2::aes
  tc = hm_total_colours(TRACK_MAX_CN)
  tc["0"] = TRACK_NEUTRAL
  mc = hm_minor_colours()
  dt = data.table(x = 0, y = 0, k = factor(names(tc), levels = names(tc)))
  dm = data.table(x = 0, y = 0, m = factor(names(mc), levels = names(mc)))
  ggplot2::ggplot() +
    ggplot2::geom_point(data = dt, aes(x, y, colour = k), alpha = 0, size = 0) +
    ggplot2::geom_point(data = dm, aes(x, y, fill = m), alpha = 0, size = 0, shape = 22, colour = "transparent") +
    ggplot2::scale_colour_manual(values = tc, labels = hm_total_labels(TRACK_MAX_CN), drop = FALSE,
                                 name = if (haploid) "Total copy number (one copy less on haploid chromosomes)" else "Total copy number",
                                 guide = ggplot2::guide_legend(nrow = 1, title.position = "top", order = 1,
                                                               override.aes = list(alpha = 1, size = 3))) +
    ggplot2::scale_fill_manual(values = mc, labels = hm_minor_labels(), drop = FALSE, name = "Minor-allele copies (strip)",
                               guide = ggplot2::guide_legend(nrow = 1, title.position = "top", order = 2,
                                                             override.aes = list(alpha = 1, size = 4))) +
    ggplot2::labs(caption = if (faded) "Lighter colours: segments not confirmed in the cell (inherited from the clone)") +
    ggplot2::theme_void(base_size = base_size) +
    ggplot2::theme(legend.position = "top", legend.justification = "left", legend.box = "horizontal",
                   plot.caption = ggplot2::element_text(hjust = 0, size = base_size * 0.85))
}
utils::globalVariables(c("k", "m"))

# a page of figures with the legend directly under the last one; on a partial last page the free space (the height of
# the missing figures) goes below the legend, so the figures keep their size
track_page = function(ps, per_page, legend) {
  rest = per_page - length(ps)
  plots = c(ps, list(legend))
  heights = c(rep(1, length(ps)), 0.06)
  if (rest > 0) {
    plots = c(plots, list(patchwork::plot_spacer()))
    heights = c(heights, rest)
  }
  patchwork::wrap_plots(plots, ncol = 1, heights = heights)
}

#' Plot the tracks of one clone pseudobulk
#'
#' The figure of [plot_cell_tracks()] (`style = "cn"`) for a clone of a tumour-mode run: the clone profile's depth on
#' the copy-number scale (`base * 2^(log2 / c)` with the clone's contrast `c`; the windows of the profiles, 1 Mb by
#' default), the split-half oriented B-allele fraction of the windows with at least `min_hap` molecule votes, a single
#' line at the expected major fraction of each segment (the pseudobulk BAF is oriented to the major allele, so it is not
#' mirrored), the called copy number as a thin dark line and the minor-allele strip. The title names the clone, the
#' cells of its pseudobulk, its baseline, contrast and window size.
#' @param tracks [clone_tracks()] output
#' @param clone clone id
#' @param min_hap minimal number of molecule votes of a BAF point
#' @param cn_max upper end of the copy-number axis (NULL: the tracks' `cn_max` attribute)
#' @param raster rasterise the points (ggrastr)
#' @param base_size base font size
#' @return a patchwork object
#' @seealso [clone_tracks()], [plot_clones_pdf()]
#' @export
plot_clone_tracks = function(tracks, clone, min_hap = 50, cn_max = NULL, raster = TRUE, base_size = 11) {
  need_plot_pkgs("plot_clone_tracks")
  if (!inherits(tracks, "clone_tracks")) stop("plot_clone_tracks: `tracks` must be clone_tracks() output", call. = FALSE)
  if (length(clone) != 1) stop("plot_clone_tracks: `clone` must be one clone id", call. = FALSE)
  k = as.character(clone)
  m = tracks$meta[clone == k]
  if (!nrow(m)) stop("plot_clone_tracks: clone not in the tracks: ", k, call. = FALSE)
  raster = isTRUE(raster) && raster_ok()
  d = tracks$depth[clone == k, .(chrom, start, end, log2)]
  b = tracks$baf[clone == k & n_hap >= min_hap, .(chrom, start, end, baf)]
  f = tracks$fit[clone == k][, faded := FALSE]
  title = sprintf("Clone %s pseudobulk  |  %s cells  |  baseline %g  |  contrast %g  |  %s bins", k,
                  ifelse(is.na(m$n_cells), "?", format(m$n_cells, big.mark = ",")), m$baseline, m$contrast, fmt_bin(m$size))
  u = track_unit(d, b, f, tracks$genome, mirror = FALSE, title)
  plot_track_unit(u, tracks$genome, track_cn_max(tracks, cn_max, "plot_clone_tracks"), raster, base_size)
}

#' Write the tracks of every clone to a PDF
#'
#' One page per clone ([plot_clone_tracks()]) with the colour legend under it, on the devices of [plot_cells_pdf()].
#' @param tracks [clone_tracks()] output
#' @param file PDF path
#' @param clones clones (default all clones of the tracks)
#' @param width,height page size (inches)
#' @param ... passed to [plot_clone_tracks()]
#' @return `file`, invisibly
#' @seealso [clone_tracks()]
#' @export
plot_clones_pdf = function(tracks, file, clones = tracks$meta$clone, width = 14, height = 5, ...) {
  need_plot_pkgs("plot_clones_pdf")
  if (!inherits(tracks, "clone_tracks")) stop("plot_clones_pdf: `tracks` must be clone_tracks() output", call. = FALSE)
  clones = unique(as.character(clones))
  if (!length(clones)) stop("plot_clones_pdf: no clones to plot", call. = FALSE)
  miss = setdiff(clones, tracks$meta$clone)
  if (length(miss)) stop(sprintf("plot_clones_pdf: %d clones are not in the tracks (e.g. %s)", length(miss), miss[1]), call. = FALSE)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  prev = grDevices::dev.cur()
  dev = open_pdf_device(file, width, height)
  on.exit(close_device(dev, prev), add = TRUE)
  lg = track_legend(haploid = any(tracks$fit$ploidy == 1L), faded = FALSE)
  for (k in clones) {
    p = plot_clone_tracks(tracks, k, ...)
    grDevices::dev.set(dev)
    print(track_page(list(p), 1L, lg))
  }
  invisible(file)
}

#' Write the tracks of many cells to a multi-page PDF
#'
#' `per_page` cells per page ([plot_cell_tracks()]), with `grDevices::cairo_pdf(onefile = TRUE)`, or
#' `grDevices::pdf()` when R has no cairo or `cairo_pdf()` opens no device (a warning or an error counts as that). The
#' cells are checked before the file is opened; only `file` (and its directory) is written. Only the device opened
#' here is closed, also when plotting fails, and the device that was current before is made current again.
#' In the copy-number style (`style = "cn"`, the default of [plot_cell_tracks()]) every page ends with one legend
#' for its cells: the total copy-number colours and the minor-allele strip (and, in tumour mode, what the lighter
#' colours mean); the classic style draws its pages as lasco 0.2.2 did.
#' @param tracks [cell_tracks()] output
#' @param file PDF path
#' @param cells cells (default: all cells of the tracks)
#' @param per_page cells per page
#' @param width,height page size (inches)
#' @param ... passed to [plot_cell_tracks()] (e.g. `style`, `bin`, `min_hap`)
#' @return `file`, invisibly
#' @export
plot_cells_pdf = function(tracks, file, cells = tracks$meta$cell, per_page = 4, width = 14, height = 4 * per_page, ...) {
  need_plot_pkgs("plot_cells_pdf")
  cells = unique(as.character(cells))
  if (!length(cells)) stop("plot_cells_pdf: no cells to plot")
  miss = setdiff(cells, tracks$meta$cell)
  if (length(miss)) stop(sprintf("plot_cells_pdf: %d cells are not in the tracks (e.g. %s)", length(miss), miss[1]))
  if (length(per_page) != 1 || !is.finite(per_page) || per_page < 1) stop("plot_cells_pdf: `per_page` must be a number >= 1")
  per_page = as.integer(per_page)
  dots = list(...)
  style = match.arg(dots$style %||% "cn", c("cn", "classic"))
  # ylim_log2 does not apply to the cn style: said once here, not for every cell
  if (style == "cn" && "ylim_log2" %in% names(dots)) {
    message(YLIM_CN_MSG)
    dots$ylim_log2 = NULL
  }
  lg = if (style == "cn") track_legend(haploid = any(tracks$fit$ploidy == 1L), faded = identical(attr(tracks, "mode"), "tumour"))
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  prev = grDevices::dev.cur()
  dev = open_pdf_device(file, width, height)
  on.exit(close_device(dev, prev), add = TRUE)
  pages = split(cells, ceiling(seq_along(cells) / per_page))
  for (pg in pages) {
    ps = lapply(pg, function(c_) do.call(plot_cell_tracks, c(list(tracks, c_), dots)))
    page = if (is.null(lg)) {
      if (length(ps) < per_page) ps = c(ps, rep(list(patchwork::plot_spacer()), per_page - length(ps)))
      patchwork::wrap_plots(ps, ncol = 1)
    } else track_page(ps, per_page, lg)
    grDevices::dev.set(dev)            # the page goes to this file, whatever plotting did to the current device
    print(page)
  }
  invisible(file)
}
