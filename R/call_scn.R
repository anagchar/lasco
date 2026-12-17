# call_scn.R
# What: the pipeline of the copy-number caller: the top-level call_scn() (features ->
#       optional chromatin embedding -> normal-tissue caller, or tumour-mode clone caller), the caller
#       parameters from inst/config/caller.yaml (caller_params), the output writer / reader
#       (write_lasco, read_lasco), a headline summary (lasco_summary) and the null false-call
#       accounting on the null cells (null_false_calls; event q-values and expected false events: event_fdr.R).
# Why: the feature step (features.R), the scorer (caller.R) and the tumour mode (clones_*.R) are separate building
#      blocks; a user runs one
#      function (or inst/scripts/call_scn.R) on an extraction directory and gets one result object and one
#      output directory with flat tables, a parameter file and run notes.
# Inputs: an extraction directory (read_sample_depth() layout) or a precomputed `scn_features` (cell_features()),
#         optional cell metadata, null cells, multiplets, events.
# Outputs: `lasco` objects; <out>/{cells,calls,events,pooled_calls,thresholds,null_fit,false_calls,expected_false,...}.tsv,
#          result.rds, params.yaml, NOTES.md.

utils::globalVariables(c("called", "reportable", "level", "cell", "n_calls", "n_events", "prob", "qc_pass",
                         "state_comb", "call_s_comb", "is_null", "class", "stratum", "chrom", "n_null", "n_called",
                         "per_1000", "kind", "value", "ref_pool", "null_cell", "section", "item", "n"))

# ---- parameters -------------------------------------------------------------------------------------

#' Caller parameters from the caller config
#'
#' [caller_defaults()] updated from a YAML file (default `inst/config/caller.yaml` of the package: one key per
#' default, named vectors as maps) and then from `overrides`. Values are coerced to the type of the default
#' (numeric, logical, character; names kept for named vectors; `phase_span` takes `"auto"`, `"off"` (also a yaml
#' `off` / `false`) or a number, also as a string such as "100000"). Empty strings and nulls keep the default
#' (e.g. `tabix: ""` = the `tabix` on the PATH); an empty list (`[]`) is an empty vector (e.g. `allelic_exclude: []`). Unknown keys in the file are ignored with a
#' warning; unknown keys in `overrides` are added as-is.
#'
#' Two optional blocks hold the arguments of the two callers: `tumour:` (tumour-mode options, any
#' [clone_defaults()] key) and `normal:` (arguments of [caller_normal()] other than the inputs [call_scn()] sets,
#' e.g. `n_draws`, `pool_loo`). When a block is present the result carries it as `$tumour` / `$normal`, filled
#' up to the full defaults ([clone_defaults()], the defaults of [caller_normal()]); [call_scn()] passes it to the
#' caller of its mode (its `caller_args` take precedence) and records the values used in the result's `params`,
#' so the `params.yaml` of [write_lasco()] reads back with this function.
#' @param file YAML file (NULL = the package's `caller.yaml`; a file that is given and does not exist is an error)
#' @param overrides named list of values that replace the file's / default values
#' @return named list (the keys of [caller_defaults()], plus `tumour` / `normal` when the file has those blocks)
#' @export
caller_params = function(file = NULL, overrides = list()) {
  p = caller_defaults()
  if (!is.null(file)) {
    if (!is.character(file) || length(file) != 1 || is.na(file))
      stop("caller_params: `file` must be one path (or NULL for the package's caller.yaml)", call. = FALSE)
    if (!file.exists(file)) stop("caller_params: caller config not found: \"", file, "\"", call. = FALSE)
  }
  if (is.null(file)) file = system.file("config", "caller.yaml", package = "lasco")
  if (length(file) == 1 && nzchar(file) && file.exists(file)) {
    y = read_config(file)
    if (!is.null(y$caller) && is.list(y$caller)) y = y$caller
    blocks = c("tumour", "normal")
    unknown = setdiff(names(y), c(names(p), blocks))
    if (length(unknown)) warning("caller_params: unknown key(s) in ", file, ": ", paste(unknown, collapse = ", "), call. = FALSE)
    for (k in intersect(names(y), names(p))) {
      v = coerce_key(k, y[[k]], p[[k]])
      if (!is.null(v)) p[[k]] = v
    }
    for (b in intersect(blocks, names(y)))
      p[[b]] = block_params(y[[b]], if (b == "tumour") clone_defaults() else normal_arg_defaults(), b, file)
  }
  for (k in names(overrides))
    p[k] = list(if (k %in% names(caller_defaults())) coerce_key(k, overrides[[k]], caller_defaults()[[k]]) %||% p[[k]] else overrides[[k]])
  p
}

# defaults of the caller_normal() arguments that call_scn() does not set itself (the `normal:` block)
normal_arg_defaults = function() {
  f = formals(caller_normal)
  keep = setdiff(names(f), c("feat", "params", "cell_meta", "multiplets", "regions", "embedding", "null_cells", "phasing"))
  out = lapply(keep, function(k) eval(f[[k]]))
  names(out) = keep
  out$depth_model = out$depth_model[1]
  out
}

# a `tumour:` / `normal:` block: the defaults updated from the yaml values (coerced to the defaults' types; a logical
# default also takes a string, e.g. split_pass "disagree"); unknown keys are dropped with a warning
block_params = function(y, def, block, file = "") {
  if (is.null(y) || !is.list(y)) return(def)
  unknown = setdiff(names(y), names(def))
  if (length(unknown)) warning("caller_params: unknown key(s) in the ", block, " block of ", file, ": ", paste(unknown, collapse = ", "), call. = FALSE)
  for (k in intersect(names(y), names(def))) {
    d = def[[k]]
    v = if (is.null(d) || is.list(d)) y[[k]] else coerce_param(y[[k]], d)
    if (is.logical(d) && length(v) && all(is.na(v))) {
      s = unlist(y[[k]], use.names = FALSE)
      if (is.character(s) && !all(s %in% c("", "null", "NULL", "~"))) v = s
    }
    if (!is.null(v)) def[k] = list(v)
  }
  def
}

# split call_scn's params into the caller parameters and the argument blocks of the two callers
split_params = function(params) {
  list(params = params[setdiff(names(params), c("tumour", "normal"))], tumour = params$tumour, normal = params$normal)
}

# coerce a config value to the type (and names) of the default; NULL / "" / "null" / "~" keep the default; an empty
# list (`key: []`) is an empty vector of the default's type (e.g. allelic_exclude: [] = no excluded chromosome)
coerce_param = function(v, def) {
  if (is.null(v)) return(NULL)
  if (length(v) == 0) {
    out = if (is.logical(def)) logical() else if (is.numeric(def)) numeric() else character()
    if (!is.null(names(def))) names(out) = character()
    return(out)
  }
  nm = names(v)
  if (is.list(v)) { nm = names(v); v = unlist(v, use.names = FALSE) }
  if (is.character(v) && length(v) == 1 && v %in% c("", "null", "NULL", "~")) return(NULL)
  out = if (is.logical(def)) as.logical(v) else if (is.numeric(def)) as.numeric(v) else as.character(v)
  if (!is.null(nm)) names(out) = gsub("^[\"']|[\"']$", "", nm) else if (!is.null(names(def)) && length(out) == length(def)) names(out) = names(def)
  out
}

# a caller parameter from a yaml file or `overrides`: coerce_param(), except phase_span (a string or a number)
coerce_key = function(k, v, def) if (identical(k, "phase_span")) coerce_phase_span(v) else coerce_param(v, def)

# phase_span from a yaml file, `overrides` or the command line: NULL / "" / "null" / "~" keep the default; "auto" / "off"
# (any case, trimmed; a yaml `off` or `false`, which the yaml package reads as FALSE, is "off"); a number or a numeric
# string ("100000", "1e5", "Inf") a number. Anything else is returned as given, so that check_params() stops on it
# naming the value
coerce_phase_span = function(v) {
  if (is.null(v)) return(NULL)
  if (is.list(v)) {
    if (!length(v)) return(numeric())                      # `[]`: not a value of phase_span (check_params() stops)
    v = unlist(v, use.names = FALSE)
  }
  if (length(v) != 1L) return(v)
  if (identical(v, FALSE)) return("off")
  if (is.numeric(v)) return(as.numeric(v))
  if (!is.character(v)) return(v)
  s = tolower(trimws(v))
  if (s %in% c("", "null", "~")) return(NULL)
  if (s %in% c("auto", "off")) return(s)
  n = suppressWarnings(as.numeric(s))
  if (is.na(n)) v else n
}

# minimal YAML writer for a parameter list (scalars, vectors as inline lists, named vectors as block maps)
yaml_lines = function(x, indent = 0) {
  pad = strrep(" ", indent)
  q = function(v) {
    if (is.logical(v)) return(ifelse(is.na(v), "null", ifelse(v, "true", "false")))
    if (is.numeric(v)) return(ifelse(is.na(v), "null", format(v, scientific = FALSE, trim = TRUE, digits = 15)))
    # YAML double-quoted scalars: escape backslashes first, then quotes and control characters
    e = gsub("\\", "\\\\", as.character(v), fixed = TRUE)
    e = gsub("\"", "\\\"", e, fixed = TRUE)
    e = gsub("\n", "\\n", e, fixed = TRUE); e = gsub("\t", "\\t", e, fixed = TRUE); e = gsub("\r", "\\r", e, fixed = TRUE)
    sprintf("\"%s\"", e)
  }
  out = character()
  for (k in names(x)) {
    v = x[[k]]
    if (is.null(v)) { out = c(out, sprintf("%s%s: null", pad, k)); next }
    if (is.list(v)) { out = c(out, sprintf("%s%s:", pad, k), yaml_lines(v, indent + 2)); next }
    if (!is.null(names(v)) && length(v) > 0) {
      out = c(out, sprintf("%s%s:", pad, k), sprintf("%s  %s: %s", pad, names(v), q(v)))
    } else if (length(v) == 1) {
      out = c(out, sprintf("%s%s: %s", pad, k, q(v)))
    } else out = c(out, sprintf("%s%s: [%s]", pad, k, paste(q(v), collapse = ", ")))
  }
  out
}

# The phase-set cap of a call_scn() run (caller parameter phase_span, caller_defaults()): NULL for no cap (normal mode;
# NULL, "off" or Inf; features without votes or atoms; "auto" without a chromosome-scale chromosome, so that such a run
# is exactly the run without a cap), else list(span, chroms (NULL = all chromosomes), requested, all). "auto": span
# phase_span_auto() on the chromosomes whose own regime is "chromosome" (phasing_by_chrom(): at most 2 phase sets hold
# 90 % of their votes) in features$phasing_chrom, computed from the votes for features of an earlier version without it;
# `all`: these are all the chromosomes with votes
resolve_phase_span = function(phase_span, mode, features) {
  if (mode != "tumour" || is.null(phase_span) || identical(phase_span, "off")) return(NULL)
  if (is.null(features$votes) || is.null(features$atoms)) return(NULL)
  if (is.numeric(phase_span))
    return(if (is.finite(phase_span)) list(span = phase_span, chroms = NULL, requested = phase_span, all = TRUE))
  pbc = as.data.table(features$phasing_chrom %||% phasing_by_chrom(features$votes, features$atoms))
  ch = as.character(pbc[regime == "chromosome", chrom])
  if (!length(ch)) return(NULL)
  list(span = phase_span_auto(), chroms = ch, requested = "auto", all = setequal(ch, pbc$chrom))
}

# ---- inputs -------------------------------------------------------------------------------------------

# a table from a path or a data.frame (NULL stays NULL)
as_input_table = function(x, what) {
  if (is.null(x)) return(NULL)
  if (is.character(x) && length(x) == 1 && file.exists(x)) x = fread(x)
  if (!is.data.frame(x)) stop(sprintf("call_scn: `%s` must be a table or a path to one", what))
  x = as.data.table(x)
  if (!"cell" %in% names(x)) setnames(x, 1, "cell")
  x[, cell := as.character(cell)]
  x[]
}

# a cell vector from a vector, a file (one cell per line or a `cell` column) or a table
as_cell_vector = function(x) {
  if (is.null(x)) return(NULL)
  if (is.data.frame(x)) return(as.character(if ("cell" %in% names(x)) x$cell else x[[1]]))
  if (is.character(x) && length(x) == 1 && file.exists(x)) {
    d = read_cell_file(x)
    return(as.character(if ("cell" %in% names(d)) d$cell else d[[1]]))
  }
  as.character(x)
}

# a one-column file of cells has no header unless its first line is "cell" (fread's header = "auto" takes the first
# barcode of a headerless one-column file as the column name); used by every reader of cell files
read_cell_file = function(path) {
  d = fread(path, header = "auto")
  if (ncol(d) == 1 && names(d)[1] != "cell") d = fread(path, header = FALSE)
  d
}

# barcodes as the extractor writes them: a trailing "-1" (10x GEM well suffix) removed (NULL stays NULL)
strip_barcode = function(x) if (is.null(x)) NULL else sub("-1$", "", as.character(x))

#' Multiplet table of the caller
#'
#' Normalises the forms a multiplet flag comes in to a table `cell, prob`: a character vector (or a file with
#' one cell per line) of flagged cells (prob 1); a table with `prob` (kept); with a logical `multiplet` column
#' (prob 1 / 0); with a logical `clean_singlet` column (e.g. a multiplet scorer's table: prob 0 for clean
#' singlets, 1 otherwise); any other table (prob 1 for every listed cell).
#' @param x NULL, a vector, a path or a table
#' @return data.table cell, prob (NULL for NULL input)
#' @export
multiplet_table = function(x) {
  if (is.null(x)) return(NULL)
  if (is.character(x) && !(length(x) == 1 && file.exists(x))) return(data.table(cell = x, prob = 1))
  if (is.character(x)) {
    d = read_cell_file(x)
    if (ncol(d) == 1) return(data.table(cell = as.character(d[[1]]), prob = 1))
    x = d
  }
  d = as.data.table(x)
  if (!"cell" %in% names(d)) setnames(d, 1, "cell")
  p = if ("prob" %in% names(d)) as.numeric(d$prob) else if ("multiplet" %in% names(d)) as.numeric(as.logical(d$multiplet)) else
    if ("clean_singlet" %in% names(d)) 1 - as.numeric(as.logical(d$clean_singlet)) else rep(1, nrow(d))
  p[is.na(p)] = 0
  data.table(cell = as.character(d$cell), prob = p)
}

# cells of a multiplet table ([multiplet_table()]) kept out of a null fit: prob > 0.5 (normal mode's null cells and pools,
# the tumour input null of call_scn() / caller_tumour()); NULL without multiplets
null_multiplets = function(mult) if (is.null(mult)) NULL else mult[prob > 0.5, cell]

#' Chromatin embedding of the cells of a sample
#'
#' [chromatin_embedding()] (high-pass filtered log ratios to the all-cell leave-one-out reference, top principal
#' components) of the given cells on the used bins of an extraction directory, with the cell ids as row
#' names, ready for [knn_pools()]. Built from depth only (no copy-number features), as kNN pools require.
#' @param dir extraction directory (the bins file `bins_<tag>.h5ad`, by default `bins_100kb.h5ad`)
#' @param cells cells to embed (default all)
#' @param use logical bin filter over all bins of the sample (default [bin_filter()] on chr1-22 + chrX)
#' @param n_pc components
#' @param hp_window high-pass window (bins; an even value is raised by one). Not given: 2.1 Mb in bins of the sample
#'   (odd, at least 3), i.e. 21 at 100 kb bins
#' @param seed RNG seed of the truncated SVD (irlba's random start)
#' @return cells x components matrix
#' @export
scn_embedding = function(dir, cells = NULL, use = NULL, n_pc = 20, hp_window = 21, seed = 1) {
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  scn = read_sample_depth(dir)
  if (missing(hp_window)) hp_window = hp_window_bins(scn$bins)
  if (!is.null(cells)) {
    miss = setdiff(cells, scn$cells$cell)
    if (length(miss)) stop(sprintf("scn_embedding: %d cells not in %s", length(miss), dir))
    scn = subset_scn(scn, cells = cells)
  }
  if (is.null(use)) use = bin_filter(scn$bins, scn$counts) & scn$bins$chrom %in% c(AUTOSOMES_CALLER, "chrX")
  if (length(use) != nrow(scn$bins)) stop("scn_embedding: `use` must have one value per bin")
  X = dense(scn$counts[use, , drop = FALSE])
  s = colSums(X)
  set.seed(seed)                                   # irlba starts from a random vector: seed it for reproducible kNN pools
  emb = chromatin_embedding(X, s, scn$bins[use], hp_window = hp_window, n_pc = n_pc)
  rownames(emb) = scn$cells$cell
  emb
}

# The default high-pass window of scn_embedding() in bins: 2.1 Mb over the median bin width, odd, at least 3 (21 at
# 100 kb bins, the window the embedding was designed with)
hp_window_bins = function(bins) {
  w = max(3, round(2.1e6 / stats::median(bins$end - bins$start)))
  if (w %% 2 == 0) w = w + 1
  w
}

#' 1 Mb window depth of a precomputed features object
#'
#' Rebuilds the `win` component of an `scn_features` object saved without it (e.g. to save disk space):
#' the same cells and bin filter (`features$use`), [normalise_depth()] with `method` (`model` for tumours, `celltype` with the
#' features' cell types and the per-cell GC estimator of the features' parameters, `features$params$gc_method`), then
#' [window_matrices()]. Needed by the tumour mode (clone pseudobulks).
#' @param dir extraction directory
#' @param features `scn_features` (cells, use)
#' @param method depth normalisation ("model" tumour, "celltype" normal)
#' @param size window size (bp)
#' @param min_cells_type celltype: minimal reference cells of a type
#' @return list `x`, `e`, `windows` ([window_matrices()])
#' @export
feature_windows = function(dir, features, method = "model", size = 1e6, min_cells_type = 20) {
  scn = read_sample_depth(dir)
  cells = features$cells$cell
  miss = setdiff(cells, scn$cells$cell)
  if (length(miss)) stop(sprintf("feature_windows: %d cells not in %s", length(miss), dir))
  scn = subset_scn(scn, cells = cells)
  use = features$use %||% (bin_filter(scn$bins, scn$counts) & scn$bins$chrom %in% c(AUTOSOMES_CALLER, "chrX"))
  if (!is.null(features$use_y)) use = use & !features$use_y      # chrY bins of the one-copy model (normal mode only)
  norm = normalise_depth(scn, method = method, use = use, cell_type = features$cells$cell_type, min_cells_type = min_cells_type,
                         gc_method = features$params$gc_method)
  window_matrices(scn, norm, size)
}

# code revision of a run: LASCO_REVISION (env), the commit an install_github / pak install records (RemoteSha), or
# `git rev-parse` only when the working directory is a lasco source checkout (a run from the repository
# root), so a run never records the revision of an unrelated repository
git_rev = function() {
  env = Sys.getenv("LASCO_REVISION")
  if (nzchar(env)) return(env)
  sha = tryCatch(utils::packageDescription("lasco")$RemoteSha, error = function(e) NULL)
  if (is.character(sha) && length(sha) == 1 && nzchar(sha)) return(substr(sha, 1, 7))
  src = file.exists("DESCRIPTION") &&
    isTRUE(tryCatch(read.dcf("DESCRIPTION", fields = "Package")[1, 1] == "lasco", error = function(e) FALSE))
  if (src) {
    r = tryCatch(suppressWarnings(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE, stderr = FALSE)),
                 error = function(e) character())
    if (length(r) == 1 && nzchar(r) && is.null(attr(r, "status"))) return(r)
  }
  if (file.exists("REVISION")) return(paste0(readLines("REVISION", n = 1), " (snapshot)"))
  NA_character_
}

# ---- null false calls -----------------------------------------------------------------------------

#' Realised false calls on the null rows of a scored table
#'
#' Rates per class x depth stratum (and per class over all strata) of `call_s_comb` on the null rows
#' (`is_null`, else `null_cell & null_region & eligible`), and the per-null-cell false arm events (called
#' autosomal arm null rows per null cell), overall and per called state.
#' @param scores scored table with `call_s_comb` ([caller_normal()]'s `scores`)
#' @param calls optional calls table: the state of a null row is then the `state` of its cell-level call row where it
#'   has one (the labels of [caller_normal()] with `loh_label = "z"`, the default, or the window gain rule), else its
#'   best-scoring state `state_comb`
#' @details With the window gain rule ([caller_normal()] `gain_rule = "auto"`, the default, on features with gain window
#'   columns, or `"window"`; the scores' `window_gain`
#'   column) the rates also give `n_window_gain` and `window_gain_per_1000`, the null rows that pass the rule
#'   ([resolve_window_gain()], either tier): its realised false rate per class x stratum and per 1,000 null rows
#'   (`n_called` and `per_1000` stay those of the combined score), and `n_window_gain2`, those of them that pass the
#'   second tier (chromosome gains of the combined score with window support; from the `resolved` text of their call
#'   rows, so NA without `calls`); a null row passing it counts as a call in `events`, under the label
#'   of its call row when `calls` are given (gain, or the label a larger LOH row of the cell gave it with
#'   `loh_label = "z"`, [inherit_loh_label()]), else as a gain. The null
#'   cells are selected on the score rule ([select_null_cells()]), so a cell with a real gain that the scores do not
#'   call can be a null cell; its window gains then count here, and the rate is an upper bound.
#' @return list(rates = data.table class, stratum, n_null, n_called, per_1000 (+ n_window_gain, n_window_gain2,
#'   window_gain_per_1000);
#'   events = data.table state, n_cells, arm_calls_per_cell, frac_cells)
#' @export
null_false_calls = function(scores, calls = NULL) {
  d = as.data.table(scores)
  if (!"call_s_comb" %in% names(d)) stop("null_false_calls: no call_s_comb column (apply_thresholds first)")
  isn = null_flag(d)
  wcol = "window_gain" %in% names(d)
  x = d[isn, .(cell, class, stratum, chrom = if ("chrom" %in% names(d)) chrom else region_chrom(region, class),
               st = state_comb, k = !is.na(call_s_comb) & call_s_comb)]
  x[, has_call_ := FALSE]
  t2 = if (is.null(calls)) NA else FALSE
  if (!is.null(calls)) {
    cc = as.data.table(calls)
    if ("level" %in% names(cc)) cc = cc[level == "cell"]
    kc = match(paste(d$cell[isn], d$region[isn], sep = "\r"), paste(cc$cell, cc$region, sep = "\r"))
    set(x, i = which(!is.na(kc)), j = "st", value = as.character(cc$state[kc[!is.na(kc)]]))
    set(x, i = which(!is.na(kc)), j = "has_call_", value = TRUE)
    # second-tier window gains (resolve_window_gain(): `resolved` of the call row)
    if ("resolved" %in% names(cc)) t2 = !is.na(kc) & grepl(WINDOW_TIER2_RE, cc$resolved[kc]) %in% TRUE
  }
  if (wcol) {
    # window gain rule: a null row passing it is a gain call (a row of the realised null rate of the rule)
    x[, wgn_ := d$window_gain[isn] %in% TRUE]
    # (its label: that of its call row when `calls` are given, which a window gain nested in a larger LOH row of the
    # cell can take from that row (inherit_loh_label()); else gain)
    x[wgn_ == TRUE, k := TRUE]
    x[wgn_ == TRUE & !has_call_, st := "gain"]
    x[, k0_ := !is.na(d$call_s_comb[isn]) & d$call_s_comb[isn]]
    x[, wg2_ := wgn_ & t2]
    r1 = x[, .(n_null = .N, n_called = sum(k0_), n_window_gain = sum(wgn_), n_window_gain2 = sum(wg2_)), by = .(class, stratum)]
    r2 = x[, .(stratum = "all", n_null = .N, n_called = sum(k0_), n_window_gain = sum(wgn_), n_window_gain2 = sum(wg2_)), by = class]
  } else {
    r1 = x[, .(n_null = .N, n_called = sum(k)), by = .(class, stratum)]
    r2 = x[, .(stratum = "all", n_null = .N, n_called = sum(k)), by = class]
  }
  rates = rbind(r1, r2)
  rates[, per_1000 := 1000 * n_called / n_null]
  if (wcol) {
    rates[, window_gain_per_1000 := 1000 * n_window_gain / n_null]
    if (is.null(calls)) rates[, n_window_gain2 := NA_integer_]
    setcolorder(rates, c("class", "stratum", "n_null", "n_called", "per_1000"))
  }
  rates = rates[order(match(class, region_classes()), stratum != "all", stratum)]
  arm = x[class == "arm" & chrom %in% AUTOSOMES_CALLER]
  ev = rbindlist(lapply(c("any", "loss", "gain", "cnloh"), function(s) {
    a = arm[, .(k = sum(k & (s == "any" | st == s))), by = cell]
    data.table(state = s, n_cells = nrow(a), arm_calls_per_cell = if (nrow(a)) mean(a$k) else NA_real_,
               frac_cells = if (nrow(a)) mean(a$k > 0) else NA_real_)
  }))
  list(rates = rates[], events = ev)
}
utils::globalVariables(c("st", "k", "region", "wgn_", "k0_", "n_window_gain", "window_gain_per_1000", "has_call_", "wg2_",
                         "n_window_gain2"))

# ---- top level ----------------------------------------------------------------------------------------

#' Single-cell copy-number calls of a sample
#'
#' Normal tissue (`mode = "normal"`): [cell_features()] with `celltype` (cell-type matched) depth and the oriented allele
#' channel -> optional chromatin embedding ([scn_embedding()]) for kNN pools -> [caller_normal()] (null cells,
#' Student-t / beta-binomial nulls, fold-cross-validated budget thresholds, per-cell calls, pooled calls,
#' events). Tumour (`mode = "tumour"`): [cell_features()] with `model` depth, automatic phasing and the pseudobulk
#' groups `groups`, event chromosomes excluded from the null -> input depth t null and allelic rho on the null rows of
#' the flagged null cells, else of the cells without a call on the null rows ([tumour_null_fit()]) -> [caller_tumour()]
#' (clones, clone segments, cell assignment, per-cell inherited / confirmed calls).
#'
#' Tumour mode caps the phase sets (`params$phase_span`, [caller_defaults()]): by default (`"auto"`) the phase sets of the
#' chromosomes whose own phasing regime is chromosome-scale ([phasing_by_chrom()] of the features, computed from the
#' votes for features of an earlier version without it) are cut into 1e5 bp chunks ([cap_phase_span()]); block-phased
#' chromosomes keep their phase sets, and a run on block-phased input is exactly the run without a cap (no run note).
#' A number caps every chromosome at that span; `"off"`, NULL or `Inf` switch the cap off. With a cap, the phasing
#' regime, the allele features of the long table (oriented as [cell_features()] orients such votes: leave-one-out by
#' the pseudobulk of the run's `groups` when the capped votes are block-phased, so a hybrid phase is re-oriented per
#' clone; the windowed allele term only where [cell_features()] would compute it) and every later step (input null,
#' clone discovery, merge / split tests, clone profiles and states, assignment, per-cell confirmation) use the capped
#' phase sets. This applies to computed and precomputed `features` alike (with precomputed features, `groups` is used
#' for this re-orientation, and the orientation is the one the features record, or `auto` when that is what `auto`
#' gives for their regime); the features object given is not changed and the capped votes are not stored. The cap is
#' for a chromosome-scale (hybrid) phase in tumour mode, whose population phase has switch errors that make clone
#' discovery collapse; see `vignette("lasco-phasing")`. The run notes give the span, the chromosomes (with
#' `"auto"`) and the regime before and after the cap; normal mode ignores `phase_span` (an explicit number with a run
#' note).
#' @param dir extraction directory (the bins file `bins_<tag>.h5ad`, by default `bins_100kb.h5ad`; fragments.tsv.gz +
#'   .tbi, cells_qc.tsv)
#' @param mode "normal" or "tumour"
#' @param cell_meta NULL, a table or a TSV path with `cell` and optional `qc_pass, cell_type, flat, fold, group,
#'   stratum, n_frag` (passed to [cell_features()]: without `cells` only its cells that pass [cell_qc()] are called,
#'   and with a `qc_pass` column only those that also have `qc_pass` TRUE; `flat` becomes the features' `null_cell`)
#' @param cells NULL (QC-pass cells) or the cells to call (vector or file; no cell QC). The barcodes of `cells`,
#'   `cell_meta`, `null_cells`, `multiplets` and named `groups` lose a trailing `-1` (as the extractor writes them);
#'   the run notes give how many of them match the data's cells, and a warning says when none does
#' @param sex "female" / "male" (case-insensitive, or "F" / "M"; any other value stops; required for real data; NULL
#'   uses a `sex` column of `cells_qc.tsv` if there is one, as in simulated data; its non-missing values must agree)
#' @param events named events: a table `region, chrom, start, end` (0-based half-open), [cli_events()] output or a
#'   named vector of region strings (`20q_gain = "chr20:28000000-"`; unnamed ones are named after the region, see
#'   [region_set()]); scored as `event` regions; in tumour mode their chromosomes are excluded from the null rows
#' @param null_cells NULL / "auto" (the features' `null_cell` when informative, else selected), "features",
#'   "select" ([select_null_cells()]), or the null cells themselves (vector or file). Tumour mode: given null cells
#'   (like `flat` cells of `cell_meta`) are the cells whose null rows fit the input depth t null and allelic rho when the
#'   features carry no `null_fit`; they are not the reference pool (the caller finds and cleans the normal clone
#'   itself). Without flagged null cells, or with "select", the input null is fitted on the cells without a call on
#'   the null rows that [tumour_null_fit()] selects (on all cells when no stable set of such cells exists, e.g. a
#'   sample without normal cells). The run warns when no cell is flagged, and also when the selected cells are more
#'   than two thirds of the cells: a stable selection does not show that they are copy-number neutral (a tumour whose
#'   cells share clonal events on the null rows passes it too); the run notes say which null was used. Flagged
#'   copy-number-normal cells give the better null
#' @param multiplets NULL or multiplet flags ([multiplet_table()] forms); normal mode: cells with prob > 0.5
#'   are never null cells and never pooled; tumour mode: cells with prob > 0.5 are left out of the input null fit
#'   ([tumour_null_fit()]), and `caller_tumour()` sets aside the cells above its `multiplet_prob` option (default 0.9)
#'   from clone discovery and the clone pseudobulks (a higher cut: a cell set aside there no longer shapes the clone
#'   states, while the null fit only needs enough clean cells) and uses every cell's prob as its doublet prior. The
#'   `multiplet` column of the cells table flags the cells each mode set aside (tumour mode: above `multiplet_prob`)
#' @param control_regions tumour mode: control regions for the null (regions table)
#' @param groups tumour mode: pseudobulk groups of the block orientation (a column of `cell_meta`, a vector named
#'   by cell, or one label per cell); ignored with a warning in normal mode
#' @param params [caller_params()] / [caller_defaults()]; its optional `normal` / `tumour` blocks
#'   ([caller_params()]) are the default arguments of [caller_normal()] / `caller_tumour()` (`opts`); a partial list is completed
#'   with the defaults (keys it lacks take their default)
#' @param features NULL (computed) or a precomputed `scn_features` (object or .rds path) to skip the feature step; the
#'   arguments of the feature step (`sex`, `events`, `...`; in tumour mode also `cells`, `groups`, `cell_meta`; in normal
#'   mode `cell_meta` columns other than `cell_type`) are then not used, with a warning
#' @param embedding TRUE (compute [scn_embedding()] from `dir`; skipped with a warning when that fails), FALSE,
#'   or a cells x components matrix with cell row names
#' @param verbose log progress (also of `caller_tumour()`)
#' @param keep_scores keep the per cell x region scores in the result (normal mode; large)
#' @param null_check normal mode: also run the selection-free check of the per-cell null ([null_selection_check()];
#'   about doubles the scoring time), stored as `null_check` and written as `null_selection_check.tsv`
#' @param caller_args extra arguments for [caller_normal()] / `caller_tumour()` (e.g. `n_draws`, `opts`); they take
#'   precedence over `params$normal` / `params$tumour` (tumour: `opts` merged key by key). Normal mode: the features
#'   built here carry the gain window columns of `params$win_f_gain` (default 2/3, 3/4, 0.8) whenever the windowed
#'   allele term is computed (chromosome-scale phasing), and the default `gain_rule = "auto"` then applies the window
#'   gain rule (with its second tier for chromosome gains of the combined score, `gain_window_min2`); on block
#'   phasing (also with the columns computed there by a forced `win_allelic`), or with precomputed features without
#'   these columns (an earlier version, or `win_f_gain: []`), it falls back to the score rule with a run note. With `gain_rule = "window"` and an empty
#'   `params$win_f_gain` the gain fractions are set to `c(2/3, 0.75, 0.8)` (run note). The allelic mask keeps the
#'   features' own gain columns (none when they have none). Tumour mode does not compute the gain columns. The
#'   parameters of earlier versions: `params$win_f_gain = numeric()` and `loh_label = "score"`, `gain_rule = "score"`
#'   (yaml: `win_f_gain: []`; `loh_label: "score"`, `gain_rule: "score"` in the `normal:` block)
#' @param phasing phasing / block orientation of the allele features ([cell_features()]: "auto", "chromosome",
#'   "block", "loo" or "mirrored"; both modes; ignored with precomputed `features`). Normal mode with `loo` on
#'   block phasing (read-backed blocks without a population phase) gives a warning and a run note: it aligns allelic
#'   bias shared by all cells (false per-cell events) and cannot show allelic events carried by few cells, so
#'   chromosome-scale phasing is recommended (`lasco hybrid-phase`; `vignette("lasco-phasing")` for its
#'   limits). `chromosome` on block phasing (overall, or on a chromosome with votes) and, in normal
#'   mode, `mirrored` (a diagnostic orientation) also give a warning and a run note; so does tumour mode on
#'   chromosome-scale phasing (read-based blocks, oriented per clone, are preferable there)
#' @param ... extra arguments for [cell_features()] (e.g. `centromeres`, `classes`, `qc`)
#' @return `lasco` with `features` (the long table), `feature_info` (path, file (size and modification time of a features
#'   .rds, as in the `features_file:` run note), cells, phasing, phasing_chrom (the
#'   per-chromosome phasing regimes, [phasing_by_chrom()]), notes; tumour mode with a phase-set cap: `phase_span`, a
#'   list of the span, the value asked for (`requested`: `"auto"` or the number), the capped chromosomes (`chroms`; NULL
#'   = all) and the regime and orientation before and after the cap, which [cell_tracks()] reads), `scores`
#'   (normal, `keep_scores`), `thresholds`, `calls`, `events`, `pools`, `null_fit`, `false_calls` (normal:
#'   [null_false_calls()]), normal mode: `p`, `q`, `null_borrowed` on the per-cell calls and `null_cell`, `p`, `q`,
#'   `null_borrowed` on the events ([event_fdr()]; `q` is descriptive: not a false discovery rate, not a filter),
#'   `expected_false` (expected false calls / events per class x state, [event_fdr()]), `null_check` ([null_selection_check()], with `null_check = TRUE`), `embedding`, clone
#'   components (tumour), `params` (the caller parameters plus the
#'   arguments used: `normal` = every [caller_normal()] argument of the run, `tumour` = the full tumour options) and
#'   `notes` (run time, host, inputs, git revision)
#' @export
call_scn = function(dir, mode = c("normal", "tumour"), cell_meta = NULL, cells = NULL, sex = NULL, events = NULL,
                    null_cells = NULL, multiplets = NULL, control_regions = NULL, groups = NULL,
                    params = caller_defaults(), features = NULL, embedding = TRUE, verbose = TRUE,
                    keep_scores = TRUE, null_check = FALSE, caller_args = list(), phasing = "auto", ...) {
  rng = rng_save(); on.exit(rng_restore(rng), add = TRUE)
  mode = match.arg(mode)
  phasing = match.arg(phasing, c("auto", "chromosome", "block", "loo", "mirrored"))
  phasing_req = if (is.null(features)) phasing else NA_character_   # ignored with precomputed features
  sex = check_sex(sex, "call_scn")
  # event strings checked before the feature step, which reads the depth first and parses them only then
  if (is.character(events) || is.list(events) && !is.data.frame(events))
    tryCatch(parse_region(unlist(events)), error = function(e) stop("call_scn: `events`: ", conditionMessage(e), call. = FALSE))
  # caller argument blocks of the parameters (caller_params `normal:` / `tumour:`); caller_args take precedence
  sp = split_params(params)
  params = fill_params(sp$params)                       # a partial list means the defaults for the rest
  check_params(params, "call_scn")
  # tumour mode: the phase sets capped before the allele features are oriented (params$phase_span: "auto" = 1e5 bp on the
  # chromosomes with chromosome-scale phasing, a number = every chromosome, "off" / NULL / Inf = no cap), resolved by
  # resolve_phase_span() once the features are known; normal mode ignores it (an explicit number with a run note)
  span_req = params$phase_span
  cap = NULL
  gain_f_note = NULL
  if (mode == "normal") {
    caller_args = utils::modifyList(sp$normal %||% list(), as.list(caller_args))
    # the window gain rule needs the gain window columns: one switch is enough (the features are built with them)
    if (identical(caller_args$gain_rule, "window") && !length(params$win_f_gain)) {
      params$win_f_gain = c(2 / 3, 0.75, 0.8)
      gain_f_note = paste("gain_rule \"window\": win_f_gain set to 2/3, 3/4, 0.8 (the gain window columns of the rule;",
                          "precomputed features need them already)")
    }
  } else {
    topts = utils::modifyList(as.list(sp$tumour %||% list()), as.list(caller_args$opts %||% list()))
    if (length(topts)) caller_args$opts = topts
  }
  hap_note = NULL
  if (mode == "tumour" && isTRUE(params$haploid_model)) {
    # the one-copy model is a normal-mode option; tumour mode has its own ploidy handling (clone states)
    warning("call_scn: params$haploid_model is a normal-mode option; ignored in tumour mode", call. = FALSE)
    params$haploid_model = FALSE
    hap_note = "haploid_model: ignored in tumour mode (set to FALSE)"
  }
  if (mode == "tumour" && isTRUE(null_check)) warning("call_scn: `null_check` is used in normal mode only; ignored", call. = FALSE)
  if (mode == "normal" && !is.null(groups)) {
    warning("call_scn: `groups` (pseudobulk orientation groups) is used in tumour mode only; ignored", call. = FALSE)
    groups = NULL
  }
  t0 = Sys.time()
  mins = function() as.numeric(difftime(Sys.time(), t0, units = "mins"))
  say = function(...) if (verbose) cli_log("[call_scn] ", ...)
  # barcodes of every input with a trailing "-1" removed, as the extractor writes them (strip_barcode())
  cm = as_input_table(cell_meta, "cell_meta")
  if (!is.null(cm)) cm[, cell := strip_barcode(cell)]
  cells = strip_barcode(as_cell_vector(cells))
  mult = multiplet_table(multiplets)
  if (!is.null(mult)) mult[, cell := strip_barcode(cell)]
  nc_mode = "auto"; nc_cells = NULL
  if (!is.null(null_cells)) {
    if (is.character(null_cells) && length(null_cells) == 1 && null_cells %in% c("auto", "features", "select")) nc_mode = null_cells
    else { nc_cells = strip_barcode(as_cell_vector(null_cells)); nc_mode = "features" }
  }
  if (!is.null(groups) && !is.null(names(groups))) names(groups) = strip_barcode(names(groups))
  # the null cells flagged in cell_meta (its `flat` column becomes the features' null_cell): matched in the run notes
  flat_cells = if (!is.null(cm) && "flat" %in% names(cm)) cm[as.logical(flat) %in% TRUE, cell] else NULL
  if (mode == "tumour" && !is.null(nc_cells) && !is.null(cm)) cm[, flat := cell %in% nc_cells]
  # pseudobulk groups as a vector named by cell (cell_features only knows its own meta columns)
  grp = groups
  if (!is.null(grp) && is.character(grp) && length(grp) == 1 && is.null(names(grp))) {
    if (is.null(cm) || !grp %in% names(cm)) stop("call_scn: `groups` names a column that `cell_meta` does not have: ", grp)
    grp = setNames(as.character(cm[[grp]]), cm$cell)
  }
  inputs = c(sprintf("dir: %s", dir), sprintf("mode: %s", mode),
             sprintf("cell_meta: %s", if (is.character(cell_meta)) cell_meta else if (is.null(cm)) "none" else sprintf("table (%d cells)", nrow(cm))),
             sprintf("cells: %s", if (is.null(cells)) "QC pass" else length(cells)),
             sprintf("sex: %s", sex %||% "from cells"), sprintf("null_cells: %s", if (is.null(nc_cells)) nc_mode else sprintf("given (%d)", length(nc_cells))),
             sprintf("multiplets: %s", if (is.null(mult)) "none" else sprintf("%d flagged of %d", sum(mult$prob > 0.5), nrow(mult))))

  # 1. features
  feat_path = NULL; feat_file = NULL
  feat_computed = is.null(features)
  if (is.character(features)) {
    feat_path = normalizePath(features, mustWork = FALSE); say("reading features ", features)
    # size and modification time (UTC, seconds) identify the file the run read: plot_cells.R reuses it only when they match
    fi = file.info(features)
    feat_file = sprintf("%.0f bytes, modified %s", fi$size, format(fi$mtime, "%F %T", tz = "UTC"))
    features = readRDS(features)
  }
  if (is.null(features)) {
    say("cell_features (", if (mode == "normal") "celltype" else "model", " depth)")
    if (mode == "normal") {
      features = cell_features(dir, cells = cells, cell_meta = cm, method = "celltype", sex = sex, events = events, params = params,
                               phasing = phasing, verbose = verbose, ...)
    } else {
      # chromosomes of the events (null_exclude): from the region strings, so open ends ("chr20:28000000-") and bare
      # chromosomes need no chromosome sizes here (cell_features builds the event table with them)
      nex = if (is.null(events)) character() else
        if (is.data.frame(events)) unique(as.character(events$chrom)) else unique(sub(":.*$", "", unlist(events)))
      # the gain window columns (params$win_f_gain) are a normal-mode input: not computed for the tumour caller
      pt = params; pt$win_f_gain = numeric()
      features = cell_features(dir, cells = cells, cell_meta = cm, method = "model", sex = sex, events = events, null_exclude = nex,
                               phasing = phasing, groups = grp, params = pt, verbose = verbose, ...)
    }
    t_feat = mins()
  } else {
    if (!is.list(features) || is.null(features$long)) stop("call_scn: `features` must be an scn_features object (cell_features()) or its .rds")
    if (phasing != "auto") warning("call_scn: `phasing` is ignored with precomputed `features`", call. = FALSE)
    t_feat = 0
    # the depth normalisation (and its per-cell GC estimator) is fixed when the features are built
    gm_f = gc_trend_method(features$params$gc_method); gm_p = gc_trend_method(params$gc_method)
    if (mode == "tumour" && gm_f != gm_p)
      warning(sprintf("call_scn: the features were built with gc_method \"%s\"; gc_method \"%s\" needs features recomputed by cell_features()",
                      gm_f, gm_p), call. = FALSE)
    # the one-copy model (normal mode) is partly a feature option (chrY bins, `ploidy`): features built with it scored
    # without it put two-copy states on one-copy rows, features built without it have no one-copy rows to score
    if (mode == "normal") {
      f_hap = "ploidy" %in% names(features$long) && any(features$long$ploidy %in% 1)
      f_male = "allelic_ok" %in% names(features$regions) && any(features$regions$allelic_ok %in% FALSE)
      if (f_hap && !isTRUE(params$haploid_model))
        warning(paste("call_scn: the features were built with haploid_model (one-copy rows, `ploidy` 1); without it their male",
                      "chrX / chrY rows are scored with the two-copy states: set params$haploid_model or recompute the features"),
                call. = FALSE)
      if (!f_hap && f_male && isTRUE(params$haploid_model))
        warning(paste("call_scn: the features were built without haploid_model (no `ploidy` column, no chrY bins); the one-copy",
                      "model needs features recomputed by cell_features() with it"), call. = FALSE)
    }
    cap = resolve_phase_span(span_req, mode, features)   # before the check below: a cap re-orients with `groups`
    # arguments of the feature step that precomputed features make unused
    dots = names(Filter(Negate(is.null), list(...)))
    cm_unused = if (is.null(cm)) character() else setdiff(names(cm), c("cell", if (mode == "normal") "cell_type"))
    unused = c(if (!is.null(sex)) "sex", if (!is.null(events)) "events", if (length(dots)) paste0(dots, " (...)"),
               if (mode == "tumour" && !is.null(cells)) "cells", if (mode == "tumour" && !is.null(groups) && is.null(cap)) "groups",
               if (length(cm_unused)) sprintf("cell_meta column(s) %s", paste(cm_unused, collapse = ", ")))
    if (length(unused))
      warning("call_scn: with precomputed `features` these inputs of the feature step are not used: ", paste(unused, collapse = "; "),
              call. = FALSE)
    if (!is.null(cells) && mode == "normal") features = subset_features(features, cells)
  }
  # the centromere table the features were built on (cell_features(); absent for the hg38 default and older features)
  cen_f = if (is.list(features)) features[["centromeres"]]
  if (is.character(cen_f) && length(cen_f) == 1 && !is.na(cen_f)) inputs = c(inputs, sprintf("centromeres: %s", cen_f))
  if (feat_computed) cap = resolve_phase_span(span_req, mode, features)
  span_note = NULL; span_info = NULL
  if (mode == "normal" && is.numeric(span_req) && length(span_req) == 1L && is.finite(span_req)) {
    span_note = sprintf("phase_span %s: used in tumour mode only; ignored in normal mode", format(span_req, scientific = FALSE))
    say(span_note)
  }
  if (!is.null(cap)) {
    span = cap$span
    # the allele features as the feature step builds them from votes whose phase sets are at most `span` long: the
    # regime re-detected, the orientation the run asked for (precomputed features: the one recorded, "auto" when it is
    # what auto gives for the recorded regime), the run's groups. The features object is a local copy: nothing capped
    # is stored where normal mode could read it
    ph0 = if (phasing_ok(features$phasing)) features$phasing else c(detected = NA_character_, orientation = NA_character_)
    req = phasing
    if (!feat_computed) {
      o = features_orientation(features)
      auto_o = if (identical(unname(ph0[["detected"]]), "chromosome")) "chromosome" else "loo"
      req = if (is.na(o) || identical(o, auto_o)) "auto" else o
    }
    # (computed features: the parameters of the tumour feature step above, without the gain window columns)
    features = cap_features(features, span, phasing = req, groups = feature_groups(grp, features$cells$cell),
                            params = if (feat_computed) utils::modifyList(params, list(win_f_gain = numeric())) else NULL,
                            exclude_atoms = if (feat_computed) list(...)$exclude_atoms else NULL, chroms = cap$chroms)
    span_info = list(span = span, requested = cap$requested, chroms = cap$chroms, detected_before = unname(ph0[["detected"]]),
                     orientation_before = unname(ph0[["orientation"]]),
                     detected = unname(features$phasing[["detected"]]), orientation = unname(features$phasing[["orientation"]]),
                     orient = as.character(features$long$orient[features$long$orient != "none"][1]))
    span_note = sprintf(paste("%s phase sets capped at %s bp (tumour mode)%s; phasing detected %s before the cap, %s after;",
                              "allele features re-aggregated with orientation %s (%s)%s"),
                        if (identical(cap$requested, "auto")) "phase_span \"auto\" (automatic):" else "phase_span:",
                        format(span, scientific = FALSE),
                        if (is.null(cap$chroms)) "" else sprintf(" on %s (chromosome-scale phasing)",
                                                                 if (cap$all) "all chromosomes with votes" else paste(cap$chroms, collapse = ", ")),
                        span_info$detected_before, span_info$detected, span_info$orientation,
                        span_info$orient, if (is.null(features$win_allelic)) "" else ", with the windowed allele term")
    say(span_note)
  }
  long = features$long
  if (!is.null(nc_cells)) { long = copy(long); long[, null_cell := cell %in% nc_cells] }
  say(sprintf("features: %d cells x %d regions (%.1f min)", nrow(features$cells), nrow(features$regions), mins()))
  # given barcodes matched against the data (the features' cells): counts in the run notes, a warning when none match
  fcells = as.character(features$cells$cell)
  matched = function(what, x, warn = TRUE) {
    x = unique(x)
    m = sum(x %in% fcells)
    if (warn && length(x) && m == 0)
      warning(sprintf("call_scn: none of the %d %s barcodes (e.g. %s) is a cell of the data (e.g. %s)", length(x), what,
                      x[1], if (length(fcells)) fcells[1] else "none"), call. = FALSE)
    sprintf("%s: %d given, %d matched in the data", what, length(x), m)
  }
  inputs = c(inputs, if (!is.null(cells)) matched("cells", cells), if (!is.null(nc_cells)) matched("null_cells", nc_cells),
             if (!is.null(mult)) matched("multiplets", mult$cell),
             if (!is.null(mult) && any(mult$prob > 0.5)) matched("flagged multiplets (prob > 0.5)", mult[prob > 0.5, cell], warn = FALSE),
             # flat cells are the null cells only when the features are computed here and no null_cells are given
             if (feat_computed && is.null(nc_cells) && !is.null(flat_cells)) matched("cell_meta flat", flat_cells))
  ftab = features$cells
  phase_note = c(phasing_run_note(features$phasing, mode, features$phasing_chrom),
                 phasing_orientation_notes(features$phasing, features$phasing_chrom, mode, phasing_req))
  for (pn in phase_note) warning("call_scn: ", pn, call. = FALSE)
  # chromosomes whose phasing regime differs from the run's (a note of cell_features() that the run notes repeat)
  mixed_note = if (phasing_ok(features$phasing))
    phasing_mixed_note(features$phasing_chrom, features$phasing[["detected"]], features$phasing[["orientation"]])

  if (mode == "normal") {
    if (!is.null(control_regions)) warning("call_scn: `control_regions` is used in tumour mode only", call. = FALSE)
    # 2. chromatin embedding for kNN pools
    emb = NULL
    if (isTRUE(embedding)) {
      t_e = Sys.time()
      # the chrY bins of the one-copy model stay out of the embedding (the kNN pools of the autosomes are unchanged)
      emb_use = features$use
      if (!is.null(emb_use) && !is.null(features$use_y)) emb_use = emb_use & !features$use_y
      emb = tryCatch(scn_embedding(dir, ftab$cell, emb_use, seed = params$seed), error = function(e) {
        warning("call_scn: no chromatin embedding (", conditionMessage(e), "); kNN pools skipped", call. = FALSE)
        NULL
      })
      if (!is.null(emb)) say(sprintf("embedding: %d cells x %d components (%.1f min)", nrow(emb), ncol(emb), as.numeric(difftime(Sys.time(), t_e, units = "mins"))))
    } else if (!isFALSE(embedding) && !is.null(embedding)) {
      # a data.frame's automatic row names (and a data.table's) are row numbers, not cells
      if (is.data.frame(embedding) && .row_names_info(embedding) < 0)
        stop("call_scn: an `embedding` data.frame needs the cell ids as row names (a data.table has none: pass a matrix)")
      emb = as.matrix(embedding)
      if (is.null(rownames(emb))) stop("call_scn: `embedding` needs cell ids as row names")
      if (!is.numeric(emb)) stop("call_scn: `embedding` must be numeric (cells x components)")
      rownames(emb) = strip_barcode(rownames(emb))      # as every other barcode input
      if (anyDuplicated(rownames(emb))) stop("call_scn: duplicated cell ids in the row names of `embedding` (a trailing -1 removed)")
      inputs = c(inputs, matched("embedding", rownames(emb)))
    }
    # 3. normal-tissue caller
    mcells = if (is.null(mult)) NULL else mult[prob > 0.5, cell]
    ctm = if (!is.null(cm) && "cell_type" %in% names(cm)) cm[, .(cell, cell_type = as.character(cell_type))] else NULL
    # 2b. optional allelic tile mask: null cells of a first selection pass -> overdispersed 5 Mb tiles (mask_allelic)
    #     and / or tiles with a shared allelic bias (mask_f0) -> allele features re-aggregated without their votes
    #     (depth untouched); caller_normal then runs as usual
    once = warn_once()       # a warning of the data repeated by the passes of the run (mask, caller, null check): once
    amask = NULL; mask_note = NULL
    rules = c(if (isTRUE(params$mask_allelic)) "rho", if (isTRUE(params$mask_f0)) "f0")
    # the bias rule needs a haplotype fraction that is 0.5 without bias: under mirrored orientation the per-block
    # major fraction sits above 0.5 by an amount set by the votes per block (coverage), so the rule is skipped
    f0_note = NULL
    if ("f0" %in% rules && identical(features_orientation(features), "mirrored")) {
      rules = setdiff(rules, "f0")
      f0_note = "allelic mask: bias rule (mask_f0) not applied: under mirrored orientation the null haplotype fraction measures coverage, not shared bias"
      warning("call_scn: ", f0_note, call. = FALSE)
      say(f0_note)
    }
    if (length(rules)) {
      t_m = Sys.time()
      if (is.null(features$votes) || is.null(features$atoms)) {
        warning(sprintf("call_scn: %s needs features$votes and features$atoms; no mask applied",
                        paste(c("rho" = "mask_allelic", "f0" = "mask_f0")[rules], collapse = " / ")), call. = FALSE)
      } else {
        st0 = caller_states(normal_state_set(params, features$phasing, votes = any(long$n_hap > 0, na.rm = TRUE))$set, params)
        sel0 = withCallingHandlers(select_null_cells(long[eligible %in% TRUE], states = st0, params = params, exclude = mcells),
                                   warning = once)
        isn0 = long$cell %in% sel0$null_cells & long$null_region %in% TRUE & long$eligible %in% TRUE & long$chrom %in% AUTOSOMES_CALLER
        amask = allelic_noisy_tiles(long, null = isn0, params = params, rules = rules)
        nm = sum(amask$masked)
        if (nm) {
          ex = atoms_in_tiles(features$atoms, amask)
          # (the re-aggregated features keep their own gain window columns, none for features built without them, so
          # that the mask never decides the gain rule of gain_rule "auto")
          features = update_allelic_features(features, ex, params = params)
          long = features$long
          if (!is.null(nc_cells)) { long = copy(long); long[, null_cell := cell %in% nc_cells] }
        }
        rule_txt = if (identical(rules, "rho")) sprintf("%s MADs of log rho", format(params$mask_rho_mad)) else
          paste(c(if ("rho" %in% rules) sprintf("overdispersion rule (%s MADs of log rho): %d", format(params$mask_rho_mad), sum(amask$masked_rho)),
                  sprintf("bias rule (|f0 - 0.5| > %s and %s MADs): %d", format(params$mask_f0_min), format(params$mask_f0_mad), sum(amask$masked_f0))),
                collapse = "; ")
        mask_note = sprintf("allelic mask: %d of %d assessed 5 Mb tiles masked (%s; %s) from %d first-pass null cells; %.1f min",
                            nm, sum(amask$assessed), rule_txt, if (nm) paste(amask[masked == TRUE, tile], collapse = ", ") else "none",
                            length(sel0$null_cells), as.numeric(difftime(Sys.time(), t_m, units = "mins")))
        say(mask_note)
      }
    }
    say("caller_normal (null cells: ", nc_mode, ")")
    res = withCallingHandlers(
      do.call(caller_normal, c(list(feat = long, params = params, cell_meta = ctm, multiplets = mcells, regions = features$regions,
                                    embedding = emb, null_cells = nc_mode, phasing = features$phasing), caller_args)),
      warning = once)
    if (!is.null(amask)) {
      res$null_fit$allelic_mask = amask
      res$notes = c(res$notes, mask_note)
    }
    if (!is.null(f0_note)) res$notes = c(res$notes, f0_note)
    if (!is.null(features$win_allelic)) {
      res$null_fit$win_allelic = features$win_allelic[c("rho", "f_grid")]
      res$notes = c(res$notes, features$win_allelic$note)
    }
    # with the LOH labels (loh_label = "z") or the window gain rule (as applied: null_fit$gain_rule) the false events per
    # state follow the calls' labels
    fc = null_false_calls(res$scores, if (!is.null(res$null_fit$loh_label) || identical(res$null_fit$gain_rule$rule, "window")) res$calls)
    res$false_calls = fc$rates
    res$false_events = fc$events
    # false-event accounting (output only): the gain gate and null options of the run
    na_run = normal_arg_defaults()
    for (k in names(caller_args)) na_run[k] = list(caller_args[[k]])
    if (isTRUE(null_check)) {
      t_c = Sys.time()
      say("null selection check (null cells selected on odd / even autosomes, exceedances on the other half)")
      res$null_check = withCallingHandlers(
        null_selection_check(long, params = params, multiplets = mcells, regions = features$regions,
                             depth_model = na_run$depth_model[1], select_args = na_run$select_args %||% list(),
                             null_chroms = na_run$null_chroms, false_calls = res$false_calls, phasing = features$phasing),
        warning = once)
      nca = res$null_check[stratum == "all"]
      res$notes = c(res$notes, sprintf(paste("null selection check: %s per 1,000 on rows not used for selection (in-sample %s);",
                                             "upper bound of the null rate: real events on those rows count too; %.1f min"),
                                       paste(sprintf("%s %.2f", nca$class, nca$per_1000), collapse = ", "),
                                       paste(sprintf("%.2f", nca$insample_per_1000), collapse = ", "),
                                       as.numeric(difftime(Sys.time(), t_c, units = "mins"))))
    }
    fdr = event_fdr(res, resolve_gains = na_run$resolve_gains, gain_min_dl = na_run$gain_min_dl, gain_gate = na_run$gain_gate,
                    gain_gate_q = na_run$gain_gate_q)
    res$calls = fdr$calls
    res$events = fdr$events
    res$expected_false = fdr$expected_false
    res$fdr_info = c(fdr$info, list(groups = fdr$groups))
    if (!keep_scores) res["scores"] = list(NULL)
    res$embedding = emb
  } else {
    if (is.null(features$votes)) stop("call_scn: tumour mode needs the molecule votes (features$votes); compute the features without `features` or save them with their votes")
    if (is.null(features$win)) {
      say("rebuilding 1 Mb window depth (model) for the clone pseudobulks")
      features$win = feature_windows(dir, features, "model")
    }
    null_note = NULL
    own_nf = !is.null(features$null_fit)   # recorded before the fit below fills features$null_fit
    if (!own_nf) {
      # depth t null and allelic rho on the null rows of the flagged null cells; without any (or with
      # null_cells = "select"), of the cells without a call on the null rows (all cells when no stable set exists)
      nf = tumour_null_fit(long, params = params, exclude = null_multiplets(mult),
                           select = nc_mode == "select")
      if (!is.null(nf)) {
        features$null_fit = list(tpar = nf$tpar, rho = nf$rho)
        null_note = nf$note
        say(null_note)
        flagged = any(long$null_cell %in% TRUE)
        if (!flagged || nf$source == "all" || !is.null(nf$caution))
          warning(sprintf("call_scn: tumour mode %s: the input null (depth t, allelic rho) is fitted on %s%s; %s",
                          if (flagged) "with null_cells = \"select\"" else "without flagged null cells",
                          if (nf$source == "selected") sprintf("the %d cells without a call on the null rows", length(nf$null_cells)) else
                            "all cells, tumour cells included (no stable set of cells without a call on the null rows)",
                          if (is.null(nf$caution)) "" else paste0("; ", nf$caution),
                          if (flagged) "the flagged null cells (without null_cells = \"select\") give a better null" else
                            "copy-number-normal cells flagged as `flat` in `cell_meta` (or given as `null_cells`) give a better null"),
                  call. = FALSE)
      }
    } else {
      null_note = "tumour input null (depth t, allelic rho): the features' own null fit (features$null_fit)"
      if (!is.null(nc_cells) || nc_mode == "select")
        warning("call_scn: the features carry their own null fit (features$null_fit); the given null_cells are not used in tumour mode",
                call. = FALSE)
    }
    args = list(feat = features, params = params, multiplets = mult, control_regions = control_regions)
    if (is.null(caller_args$verbose)) args$verbose = verbose
    say("caller_tumour")
    res = do.call(caller_tumour, c(args, caller_args))
    res$notes = c(null_note, res$notes)
    res$embedding = NULL
  }
  res$notes = c(res$notes, span_note, mixed_note, phase_note, gain_f_note)

  # cells table: QC, stratum, fold, null cell, number of reportable cell calls, clone columns
  ct = as.data.table(res$cells)
  ct[, cell := as.character(cell)]
  if (!is.null(ftab)) {
    for (cn in c("qc_pass", "n_frag", "stratum", "fold", "cell_type")) if (cn %in% names(ftab) && !cn %in% names(ct))
      set(ct, j = cn, value = ftab[[cn]][match(ct$cell, ftab$cell)])
    if (!"null_cell" %in% names(ct)) ct[, null_cell := cell %in% unique(long[null_cell %in% TRUE, cell])]
  }
  setnames(ct, "qc_pass", "qc", skip_absent = TRUE)
  if (!is.null(res$calls)) {
    cc = as.data.table(res$calls)[level == "cell" & called %in% TRUE & reportable %in% TRUE, .(n_calls = .N), by = cell]
    ct[, n_calls := cc$n_calls[match(cell, cc$cell)]]
  } else ct[, n_calls := NA_integer_]
  ct[is.na(n_calls), n_calls := 0L]
  if (!is.null(res$events) && nrow(res$events)) {
    ee = as.data.table(res$events)[level == "cell", .(n_events = .N), by = cell]
    ct[, n_events := ee$n_events[match(cell, ee$cell)]]
    ct[is.na(n_events), n_events := 0L]
  } else ct[, n_events := 0L]
  if (!is.null(res$assignments)) {
    asg = as.data.table(res$assignments)
    for (cn in intersect(c("clone", "posterior", "doublet_like", "ref_pool", "assigned"), names(asg))) if (!cn %in% names(ct))
      set(ct, j = cn, value = asg[[cn]][match(ct$cell, as.character(asg$cell))])
  }
  if (!is.null(mult) && !"multiplet" %in% names(ct)) {
    # the flag the caller used: normal mode sets it itself (cells with prob > 0.5); tumour mode excludes the cells
    # above its `multiplet_prob` option (its assignments' `multiplet`)
    mthr = if (mode == "tumour") res$params$tumour$multiplet_prob %||% clone_defaults()$multiplet_prob else 0.5
    ct[, multiplet := cell %in% mult[prob > mthr, cell]]
  }
  lead = intersect(c("cell", "qc", "stratum", "fold", "null_cell", "n_calls", "n_events", "clone", "posterior", "doublet_like", "ref_pool"), names(ct))
  setcolorder(ct, lead)
  res$cells = ct

  res$features = long
  res$feature_info = list(path = feat_path, file = feat_file, cells = ftab, phasing = features$phasing, phasing_chrom = features$phasing_chrom,
                          notes = features$notes, use = features$use)
  if (!is.null(span_info)) res$feature_info$phase_span = span_info     # the applied cap (cell_tracks() reads it)
  # parameters of the run: the caller's own record (tumour: + the full `tumour` options) over the input parameters,
  # plus every caller_normal() argument (defaults filled in) in normal mode
  rp = res$params %||% list()
  pr = params
  for (k in names(rp)) pr[k] = list(rp[[k]])
  if (mode == "normal") {
    na = normal_arg_defaults()
    for (k in names(caller_args)) na[k] = list(caller_args[[k]])
    pr$normal = na
  }
  res$params = pr
  host = Sys.info()[["nodename"]]
  res$notes = c(res$notes,
                sprintf("call_scn %s: %.1f min (features %.1f min) on %s, %s", mode, mins(), t_feat, host, format(Sys.time(), "%F %T")),
                sprintf("lasco %s from %s; git %s", as.character(utils::packageVersion("lasco")),
                        tryCatch(find.package("lasco"), error = function(e) "?"), git_rev()),
                if (!is.null(feat_path)) sprintf("features: %s", feat_path) else "features: computed",
                if (!is.null(feat_file)) sprintf("features_file: %s", feat_file),
                inputs, hap_note)
  res$run = list(mode = mode, minutes = mins(), host = host, time = Sys.time(), git = git_rev(), inputs = inputs)
  say(sprintf("done (%.1f min)", mins()))
  res
}
utils::globalVariables(c("flat", "cell_type", "multiplet"))

# the run note (and warning text) of a phasing regime that does not fit the mode. Normal mode on block phasing: allele
# features oriented by the other cells' pseudobulk (`loo`) on unoriented read-backed blocks. Tumour mode on
# chromosome-scale phasing: population-merged phase sets, which the clone orientation cannot re-orient (not with an
# empty per-chromosome table `phasing_chrom`, i.e. no votes). NULL otherwise (other regimes or orientations, or
# features without a phasing record)
phasing_run_note = function(phasing, mode, phasing_chrom = NULL) {
  if (!phasing_ok(phasing)) return(NULL)
  if (mode == "tumour") {
    if (phasing[["detected"]] != "chromosome" || (!is.null(phasing_chrom) && !nrow(phasing_chrom))) return(NULL)
    return(paste("tumour mode on chromosome-scale phasing: the phase sets are merged per chromosome (e.g. by a population",
                 "phase), and population-merged phase sets cannot be re-oriented per clone; read-based phase blocks, which",
                 "are oriented by the pseudobulk of each clone, are preferable for tumour mode: see",
                 "vignette(\"lasco-inputs\")."))
  }
  if (mode != "normal") return(NULL)
  if (!(phasing[["detected"]] == "block" && phasing[["orientation"]] %in% c("loo", "block"))) return(NULL)
  paste("normal mode on block phasing: the allele features were oriented by the pseudobulk of the other cells (loo),",
        "which is blind to allelic events carried by few cells and aligns allelic bias shared by all cells, giving",
        "false per-cell events. Chromosome-scale (hybrid) phasing is recommended: it avoids that bias, while per-cell",
        "recall of losses and CN-LOH on it depends on the switch errors of the population phase; see",
        "vignette(\"lasco-inputs\") and `lasco hybrid-phase`.")
}

# the run notes (and warning texts) of orientations that do not fit the phasing: `chromosome` orientation (plain sums
# over each phase set) on unoriented read-backed blocks, i.e. detected `block`, or `chromosome` requested while some
# chromosome with votes is in blocks (`auto` on such data only gets the mixed-regime note); `mirrored` in normal mode.
# character(0) when none apply
phasing_orientation_notes = function(phasing, phasing_chrom, mode, requested = NA_character_) {
  if (!phasing_ok(phasing)) return(character())
  det = phasing[["detected"]]
  ori = phasing[["orientation"]]
  out = character()
  if (ori == "chromosome") {
    pc = if (is.null(phasing_chrom)) NULL else as.data.table(phasing_chrom)
    blk = if (!is.null(pc) && nrow(pc)) pc[regime == "block" & n_votes > 0, chrom] else character()
    if (det == "block" || (identical(requested, "chromosome") && length(blk)))
      out = c(out, sprintf(paste("phasing = \"chromosome\" on block phasing (%s): the unoriented read-backed blocks are",
                                 "summed as they are, so the allele channel of %s carries no signal; use phasing = \"auto\"",
                                 "or chromosome-scale phasing (`lasco hybrid-phase`)."),
                           if (length(blk)) paste(blk, collapse = ", ") else "all chromosomes",
                           if (length(blk) == 1) "this chromosome" else "these chromosomes"))
  }
  if (mode == "normal" && ori == "mirrored")
    out = c(out, paste("normal mode with phasing = \"mirrored\": the block-wise majority orientation is a diagnostic",
                       "(every cell looks allelically imbalanced) and is not calibrated for calling; use phasing = \"auto\"."))
  out
}

# a phasing record with `detected` and `orientation`
phasing_ok = function(phasing) !is.null(phasing) && all(c("detected", "orientation") %in% names(phasing))

# ---- output ------------------------------------------------------------------------------------------------

# null fit as one table: t rows (class, stratum, t_m, t_s, t_df, n) + a rho row
# orientation of the allele features: features$phasing["orientation"] (cell_features()), else "mirrored" when every
# allelic_ok row of the long table is unoriented ("none"), else NA
features_orientation = function(features) {
  ph = features$phasing
  if (!is.null(ph) && "orientation" %in% names(ph)) return(unname(as.character(ph[["orientation"]])))
  l = features$long
  if (!is.null(l) && all(c("orient", "allelic_ok") %in% names(l))) {
    o = unique(l$orient[l$allelic_ok %in% TRUE])
    if (identical(o, "none")) return("mirrored")
  }
  NA_character_
}

null_fit_table = function(nf) {
  if (is.null(nf)) return(data.table(kind = character()))
  t = if (!is.null(nf$tpar)) copy(as.data.table(nf$tpar))[, kind := "depth_t"] else NULL
  r = if (!is.null(nf$rho) && length(nf$rho) == 1) data.table(kind = "allelic_rho", rho = as.numeric(nf$rho)) else
    if (is.data.frame(nf$rho)) copy(as.data.table(nf$rho))[, kind := "allelic_rho"] else NULL
  extra = if (!is.null(nf$ref_thr) && length(nf$ref_thr) == 1 && is.numeric(nf$ref_thr)) data.table(kind = "reference_thr", thr = nf$ref_thr) else NULL
  # tumour mode: the confirmation null of the per-cell calls: the depth t is always the input fit (depth_t_confirm rows
  # repeat depth_t), the rho is refitted on the reference pool with opts$ref_null = "rho", else the input rho
  tc = if (!is.null(nf$tpar_confirm)) copy(as.data.table(nf$tpar_confirm))[, kind := "depth_t_confirm"] else NULL
  rc = if (!is.null(nf$rho_confirm) && length(nf$rho_confirm) == 1) data.table(kind = "allelic_rho_confirm", rho = as.numeric(nf$rho_confirm)) else NULL
  # normal mode: overdispersion of the windowed allele term (window_allelic_features())
  rw = if (is.list(nf$win_allelic) && length(nf$win_allelic$rho) == 1) data.table(kind = "allelic_rho_window", rho = as.numeric(nf$win_allelic$rho)) else NULL
  out = rbindlist(list(t, r, extra, tc, rc, rw), fill = TRUE)
  if (nrow(out)) setcolorder(out, "kind")
  out[]
}

flatten_profiles = function(p) {
  if (is.null(p)) return(NULL)
  if (is.data.frame(p)) return(as.data.table(p))
  if (is.list(p)) {
    parts = Filter(is.data.frame, p)
    if (length(parts)) return(rbindlist(lapply(names(parts), function(k) copy(as.data.table(parts[[k]]))[, part := k]), fill = TRUE))
  }
  NULL
}
utils::globalVariables("part")

#' Write a caller result to a directory
#'
#' Flat tables: `cells.tsv` (cell, qc, stratum, fold, null_cell, n_calls, n_events, clone / posterior /
#' doublet_like / ref_pool when present), `calls.tsv` (cell- and clone-level calls: called rows in normal mode,
#' all inherited / confirmed rows in tumour mode), `pooled_calls.tsv` (called pool rows), `events.tsv`,
#' `thresholds.tsv`, `null_fit.tsv` (depth t rows + rho; normal mode with the windowed allele term also
#' `allelic_rho_window`; tumour mode also `reference_thr`, the threshold of [clean_reference()], and the confirmation
#' null: `depth_t_confirm` rows, always the input depth t, and `allelic_rho_confirm`, refitted on the reference pool
#' with `ref_null = "rho"` and at least `min_ref` pool cells, else the input rho), `false_calls.tsv` +
#' `false_events.tsv` + `expected_false.tsv`
#' (normal mode; [event_fdr()]), `null_selection_check.tsv` (normal mode with `call_scn(null_check = TRUE)`),
#' tumour mode: `clones.tsv`, `assignments.tsv`, `clone_segments.tsv`, `clone_profiles.tsv.gz`,
#' `reference_pool.txt`; `regions.tsv`; `result.rds` (the object without scores and features), `params.yaml` (normal
#' mode with `gain_rule: "auto"`: a comment on that line names the rule it resolved to, `null_fit$resolved_gain_rule`),
#' `summary.tsv` ([lasco_summary()]) and `NOTES.md`. Optional: `scores.tsv.gz`, `features.tsv.gz`,
#' `session_info.txt`.
#' The new files are first written into a temporary directory inside `out`; when all of them are written, the files
#' of a previous result in `out` (the names above) are removed and the new ones moved in, so a failure part-way leaves
#' the previous result as it was and a re-run never leaves stale tables behind (e.g. `clones.tsv` of a tumour run,
#' `scores.tsv.gz` of a run with `write_scores`); other files in `out` are left alone. An object without scores (or
#' features), e.g. one read back with [read_lasco()], leaves an existing `scores.tsv.gz` (`features.tsv.gz`) in
#' place: it cannot write them again.
#' With `session_info = TRUE` also `session_info.txt`: the package version and revision and [utils::sessionInfo()]
#' (R version, platform, attached and loaded package versions); the command-line script writes it.
#' @param obj `lasco` from [call_scn()]
#' @param out output directory (created)
#' @param write_scores also write the per cell x region scores
#' @param write_features also write the features long table
#' @param session_info also write `session_info.txt`
#' @return named character vector of the written paths, invisibly
#' @export
write_lasco = function(obj, out, write_scores = FALSE, write_features = FALSE, session_info = FALSE) {
  obj = relabel_legacy(obj)
  if (!inherits(obj, "lasco")) stop("write_lasco: not a lasco object")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  # every file is written into `tmp` (same file system) and moved into `out` at the end; `files` holds the final paths
  tmp = file.path(out, sprintf(".write_lasco.tmp-%d", Sys.getpid()))
  unlink(tmp, recursive = TRUE)
  if (!dir.create(tmp)) stop("write_lasco: cannot create a temporary directory in ", out, call. = FALSE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  files = character()
  tp = function(name) file.path(tmp, name)
  w = function(d, name) {
    if (is.null(d)) d = data.table()
    fwrite(as.data.table(d), tp(name), sep = "\t")
    files[[name]] <<- file.path(out, name)
  }
  calls = if (is.null(obj$calls)) NULL else as.data.table(obj$calls)
  w(obj$cells, "cells.tsv")
  if (!is.null(calls)) {
    cl = calls[level != "pool"]
    if (obj$mode == "normal") cl = cl[called %in% TRUE]
    w(cl, "calls.tsv")
    w(calls[level == "pool" & called %in% TRUE], "pooled_calls.tsv")
  } else { w(NULL, "calls.tsv"); w(NULL, "pooled_calls.tsv") }
  w(obj$events, "events.tsv")
  w(obj$thresholds, "thresholds.tsv")
  w(null_fit_table(obj$null_fit), "null_fit.tsv")
  w(obj$regions, "regions.tsv")
  if (obj$mode == "normal") {
    w(obj$false_calls, "false_calls.tsv")
    w(obj$false_events, "false_events.tsv")
    w(obj$expected_false, "expected_false.tsv")
    if (!is.null(obj$null_check)) w(obj$null_check, "null_selection_check.tsv")
  }
  if (obj$mode == "tumour" || !is.null(obj$clones)) {
    w(obj$clones, "clones.tsv")
    w(obj$assignments, "assignments.tsv")
    w(obj$segments, "clone_segments.tsv")
    pr = flatten_profiles(obj$profiles)
    fwrite(if (is.null(pr)) data.table() else pr, tp("clone_profiles.tsv.gz"), sep = "\t", compress = "gzip")
    files[["clone_profiles.tsv.gz"]] = file.path(out, "clone_profiles.tsv.gz")
    asg = as.data.table(obj$assignments %||% data.table())
    ref = if ("ref_pool" %in% names(asg)) asg[ref_pool %in% TRUE, as.character(cell)] else character()
    writeLines(ref, tp("reference_pool.txt"))
    files[["reference_pool.txt"]] = file.path(out, "reference_pool.txt")
  }
  if (write_scores && !is.null(obj$scores)) {
    fwrite(obj$scores, tp("scores.tsv.gz"), sep = "\t", compress = "gzip"); files[["scores.tsv.gz"]] = file.path(out, "scores.tsv.gz")
  }
  if (write_features && !is.null(obj$features)) {
    fwrite(obj$features, tp("features.tsv.gz"), sep = "\t", compress = "gzip"); files[["features.tsv.gz"]] = file.path(out, "features.tsv.gz")
  }
  sm = lasco_summary(obj)
  w(sm, "summary.tsv")
  writeLines(c("# lasco caller parameters", params_yaml_lines(obj)), tp("params.yaml"))
  files[["params.yaml"]] = file.path(out, "params.yaml")
  if (isTRUE(session_info)) {
    writeLines(session_info_lines(), tp("session_info.txt"))
    files[["session_info.txt"]] = file.path(out, "session_info.txt")
  }
  slim = obj
  slim["scores"] = list(NULL)
  slim["features"] = list(NULL)
  slim$files = c(files, result.rds = file.path(out, "result.rds"), NOTES.md = file.path(out, "NOTES.md"))
  saveRDS(slim, tp("result.rds"))
  files[["result.rds"]] = file.path(out, "result.rds")
  md_tab = function(d) {
    d = as.data.table(d)
    fmt = function(v) if (is.numeric(v)) ifelse(is.na(v), "", formatC(v, digits = 4, format = "g")) else ifelse(is.na(v), "", as.character(v))
    c(paste0("| ", paste(names(d), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(d))),
      if (nrow(d)) paste0("| ", do.call(paste, c(lapply(d, fmt), sep = " | ")), " |"))
  }
  notes = c(sprintf("# lasco result (%s mode)", obj$mode), "",
            sprintf("Written %s on %s.", format(Sys.time(), "%F %T"), Sys.info()[["nodename"]]), "",
            "## Run notes", "", paste0("- ", obj$notes), "",
            "## Summary", "", md_tab(sm), "",
            "## Files", "", paste0("- `", names(files), "`"), "- `NOTES.md` (this file)", "",
            "`result.rds` holds the full object without `scores` and `features` (read it with `read_lasco()`).",
            "`calls.tsv` holds the cell- and clone-level calls (normal mode: called rows only; the rows that were",
            "scored but not called are in `result.rds`); `pooled_calls.tsv` the called pool rows.")
  writeLines(notes, tp("NOTES.md"))
  files[["NOTES.md"]] = file.path(out, "NOTES.md")
  # all written: clear the files of a previous result that this writer owns (never anything else), then move the new
  # ones in. The scores / features files stay when the object carries none (result.rds is stored without them): they
  # could not be rewritten
  keep = c(if (is.null(obj$scores)) "scores.tsv.gz", if (is.null(obj$features)) "features.tsv.gz")
  old = file.path(out, setdiff(lasco_output_files(), keep))
  old = old[file.exists(old) & !dir.exists(old)]
  if (length(old)) unlink(old)
  for (nm in names(files)) {
    if (!file.rename(tp(nm), files[[nm]])) stop("write_lasco: could not move ", nm, " into ", out, call. = FALSE)
  }
  invisible(files)
}

# params.yaml of write_lasco(): the parameters of the run; with gain_rule "auto" the rule it resolved to is a comment
# on the gain_rule line of the normal: block (the file reads back with the requested value, "auto"). A NULL phase_span
# (no cap) is written "off": a yaml null would read back as the default, "auto"
params_yaml_lines = function(obj) {
  y = yaml_lines(obj$params)
  if ("phase_span" %in% names(obj$params) && is.null(obj$params$phase_span)) y[y == "phase_span: null"] = "phase_span: \"off\""
  gr = obj$null_fit$resolved_gain_rule
  i = which(y == "  gain_rule: \"auto\"")
  if (!is.null(gr) && length(i) == 1 && identical(obj$params$normal$gain_rule, "auto"))
    y[i] = sprintf("%s  # resolved: \"%s\" (%s)", y[i], gr$rule, gsub("[\"#]", "", gr$reason))
  y
}

# session_info.txt of write_lasco(): package version and revision, then utils::sessionInfo() as printed (R version,
# platform, attached and loaded packages with their versions)
session_info_lines = function() {
  ver = tryCatch(as.character(utils::packageVersion("lasco")), error = function(e) NA_character_)
  c(sprintf("lasco %s (revision %s)", ver, git_rev()), sprintf("written %s", format(Sys.time(), "%F %T %Z")), "",
    utils::capture.output(print(utils::sessionInfo())))
}

# every file write_lasco() can write, and cdna_support.tsv (call_scn.R --cdna writes it after write_lasco():
# it belongs to the segments it was computed on, so a rewrite of the result clears it)
lasco_output_files = function() {
  c("cells.tsv", "calls.tsv", "pooled_calls.tsv", "events.tsv", "thresholds.tsv", "null_fit.tsv", "regions.tsv",
    "false_calls.tsv", "false_events.tsv", "expected_false.tsv", "null_selection_check.tsv", "clones.tsv", "assignments.tsv",
    "clone_segments.tsv", "clone_profiles.tsv.gz", "reference_pool.txt", "scores.tsv.gz", "features.tsv.gz", "summary.tsv",
    "params.yaml", "session_info.txt", "result.rds", "NOTES.md", "cdna_support.tsv")
}

# results written under an earlier package name carry its class: "scphasedcn" (releases 0.1.0 and 0.1.1) or
# "scncall" (the working name of the builds before 0.1.0). The rename has no aliases, so nothing dispatches on those
# classes any more: relabel them to "lasco" so that old result.rds files read, write and print as lasco objects
legacy_classes = c("scphasedcn", "scncall")
relabel_legacy = function(x) {
  if (!inherits(x, "lasco") && inherits(x, legacy_classes)) class(x)[class(x) %in% legacy_classes] = "lasco"
  x
}

# readRDS() leaves data.tables without their self-reference, so `:=` inside a function would act on a copy: restore it
restore_selfref = function(x) {
  if (!is.list(x)) return(x)
  for (a in setdiff(names(attributes(x)), c("names", "row.names", "class", ".internal.selfref")))
    if (is.list(attr(x, a))) attr(x, a) = restore_selfref(attr(x, a))
  if (is.data.table(x)) return(setalloccol(x))
  if (!is.data.frame(x)) for (i in seq_along(x)) if (is.list(x[[i]])) x[[i]] = restore_selfref(x[[i]])
  x
}

#' Read a caller result written by [write_lasco()]
#'
#' A `result.rds` written by scphasedcn <= 0.1.1 (the earlier name of the package) reads back as a `lasco` object.
#' @param out output directory (or the path of its `result.rds`)
#' @return `lasco`
#' @export
read_lasco = function(out) {
  p = if (dir.exists(out)) file.path(out, "result.rds") else out
  if (!file.exists(p)) stop("read_lasco: no result.rds in ", out)
  x = relabel_legacy(readRDS(p))
  if (!inherits(x, "lasco")) stop("read_lasco: ", p, " is not a lasco object")
  restore_selfref(x)
}

#' Headline numbers of a caller result
#'
#' @param obj `lasco`
#' @return data.table section, item, value, n (denominator or count), note. Sections: `cells` (cells, null
#'   cells, multiplets, cells with a reportable call / event), `calls` (called cell / pool / clone rows per
#'   level, class and state; `n` = reportable among them), `false_calls` (null false calls per 1,000 per class
#'   over all strata; `n` = null rows; with the window gain rule also `<class>|window_gain_per_1000`, the null rows
#'   passing it), `false_events` (false autosomal arm calls per null cell, any state and
#'   per state), `events` (reportable events per cell and per null cell, pooled calls; normal mode with
#'   [event_fdr()] output: `cell_events_in_null_cells`, `expected_false_cell_events` (per chromosome group when there
#'   is more than one) and `expected_false_cell_event_fraction` (lower bounds, see [event_fdr()]),
#'   `cell_events_q_below_0.05` (a descriptive count at a row-level q: not a false discovery rate and not a filter,
#'   see [event_fdr()]),
#'   `empirical_p_floor`; `calls` then also has `expected_false_reportable_cell_calls`),
#'   `null_check` (selection-free exceedances per 1,000 per class, an upper bound of the null rate: real events
#'   count too, [null_selection_check()]), `clones` (clones,
#'   assigned cells, reference pool).
#' @export
lasco_summary = function(obj) {
  out = list()
  add = function(section, item, value, n = NA_real_, note = NA_character_)
    out[[length(out) + 1]] <<- data.table(section = section, item = item, value = as.numeric(value), n = as.numeric(n), note = as.character(note))
  ct = as.data.table(obj$cells)
  nc = nrow(ct)
  add("cells", "cells", nc)
  if ("null_cell" %in% names(ct)) add("cells", "null_cells", sum(ct$null_cell %in% TRUE), nc)
  if ("multiplet" %in% names(ct)) add("cells", "multiplets", sum(ct$multiplet %in% TRUE), nc)
  if ("n_calls" %in% names(ct)) add("cells", "cells_with_reportable_call", sum(ct$n_calls > 0, na.rm = TRUE), nc)
  if ("n_events" %in% names(ct)) add("cells", "cells_with_event", sum(ct$n_events > 0, na.rm = TRUE), nc)
  calls = if (is.null(obj$calls)) data.table() else as.data.table(obj$calls)
  if (nrow(calls)) {
    s = calls[called %in% TRUE, .(called = .N, reportable = sum(reportable %in% TRUE)), by = .(level, class, state)]
    s = s[order(level, match(class, region_classes()), state)]
    for (i in seq_len(nrow(s))) add("calls", paste(s$level[i], s$class[i], s$state[i], sep = "|"), s$called[i], s$reportable[i], "value = called rows, n = reportable")
  }
  if (!is.null(obj$false_calls) && nrow(obj$false_calls)) {
    f = as.data.table(obj$false_calls)[stratum == "all"]
    for (i in seq_len(nrow(f))) add("false_calls", paste0(f$class[i], "|per_1000"), f$per_1000[i], f$n_null[i], "null rows, CV thresholds")
    fs = as.data.table(obj$false_calls)[stratum != "all"]
    if (nrow(fs)) add("false_calls", "class_x_stratum_range_per_1000", min(fs$per_1000), nrow(fs), sprintf("max %.3f", max(fs$per_1000)))
    if ("window_gain_per_1000" %in% names(f))
      for (i in which(f$class %in% WINDOW_GAIN_CLASSES))
        add("false_calls", paste0(f$class[i], "|window_gain_per_1000"), f$window_gain_per_1000[i], f$n_null[i],
            "null rows passing the window gain rule")
  }
  if (!is.null(obj$false_events) && nrow(obj$false_events)) {
    fe = as.data.table(obj$false_events)
    for (i in seq_len(nrow(fe))) add("false_events", paste0("arm_calls_per_null_cell|", fe$state[i]), fe$arm_calls_per_cell[i], fe$n_cells[i])
  }
  ev = if (is.null(obj$events)) data.table() else as.data.table(obj$events)
  if (nc > 0) {
    ce = if (nrow(ev)) ev[level == "cell"] else data.table(cell = character())
    add("events", "reportable_cell_events_per_cell", nrow(ce) / nc, nrow(ce))
    if ("null_cell" %in% names(ct) && any(ct$null_cell %in% TRUE)) {
      nn = ct[null_cell %in% TRUE, cell]
      add("events", "reportable_cell_events_per_null_cell", sum(ce$cell %in% nn) / length(nn), length(nn))
      if (!is.null(obj$expected_false))
        add("events", "cell_events_in_null_cells", sum(ce$cell %in% nn), length(nn), "n = null cells (selected on autosomes; chrX unscreened)")
    }
  }
  if (!is.null(obj$expected_false) && nrow(obj$expected_false)) {
    ef = as.data.table(obj$expected_false)
    nce = if (nrow(ev)) nrow(ev[level == "cell"]) else 0
    tot = sum(ef$expected_false_events)
    add("events", "expected_false_cell_events", tot, nce,
        sprintf("lower bound (null rate of the selected null cells x rows; chrX borrows the autosomal rate); n = cell events; per class x state: expected_false.tsv"))
    add("events", "expected_false_cell_event_fraction", if (nce > 0) min(1, tot / nce) else NA_real_, nce, "expected false / cell events (lower bound)")
    if (length(unique(ef$chrom_group)) > 1) for (g in sort(unique(ef$chrom_group)))
      add("events", paste0("expected_false_cell_events|", g), sum(ef[chrom_group == g, expected_false_events]),
          sum(ef[chrom_group == g, n_events]), if (g == "A") "autosomes; n = cell events" else paste(g, "(borrowed autosomal null rate); n = cell events"))
    add("calls", "expected_false_reportable_cell_calls", sum(ef$expected_false_calls), sum(ef$n_called),
        "lower bound; n = reportable called cell rows")
  }
  if (!is.null(obj$fdr_info)) {
    fi = obj$fdr_info
    add("events", sprintf("cell_events_q_below_%g", fi$alpha), fi$n_q_below, fi$n_cell_events,
        sprintf(paste("cell events whose top region has a row-level BH q below %g (over %d tested per-cell rows, tail %s);",
                      "descriptive only: not a false discovery rate and not a filter (rows, not events; relative to the",
                      "selected null cells; see event_fdr())"), fi$alpha, as.integer(fi$m), fi$tail))
    add("events", "empirical_p_floor", fi$p_floor_max, fi$m,
        sprintf("largest 1 / (n_null + 1) of the null groups; n = tests m; with tail none a lone event's q cannot fall below ~ m x p_floor = %.3g",
                fi$m * fi$p_floor_max))
  }
  if (!is.null(obj$null_check) && nrow(obj$null_check)) {
    nk = as.data.table(obj$null_check)[stratum == "all"]
    for (i in seq_len(nrow(nk))) add("null_check", paste0(nk$class[i], "|per_1000"), nk$per_1000[i], nk$n_rows[i],
                                     sprintf(paste("selection-free; upper bound of the null rate (real events count too);",
                                                   "95%% CI %.2f-%.2f; in-sample %.2f; nominal %g"), nk$lo_per_1000[i],
                                             nk$hi_per_1000[i], nk$insample_per_1000[i], nk$nominal_per_1000[i]))
  }
  if (nrow(calls)) {
    pc = calls[level == "pool"]
    if (nrow(pc)) {
      kind_of = ifelse(startsWith(pc$cell, "knn|"), "knn", "type")
      add("events", "pooled_calls", sum(pc$called %in% TRUE), nrow(pc), "called pool rows / pool rows")
      for (k in sort(unique(kind_of))) add("events", paste0("pooled_calls|", k), sum(pc$called[kind_of == k] %in% TRUE),
                                         sum(kind_of == k), if (k == "knn") "kNN pools (one per cell)" else "random pools within cell type")
    }
  }
  if (!is.null(obj$clones)) {
    cl = as.data.table(obj$clones)
    add("clones", "clones", if ("clone" %in% names(cl)) uniqueN(cl$clone) else nrow(cl))
    if ("assigned" %in% names(ct)) add("clones", "assigned_cells", sum(ct$assigned %in% TRUE), nc)
    if ("ref_pool" %in% names(ct)) add("clones", "reference_pool", sum(ct$ref_pool %in% TRUE), nc)
  }
  rbindlist(out)
}
utils::globalVariables(c("assigned", "state"))
