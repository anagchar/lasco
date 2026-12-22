#!/usr/bin/env Rscript
# plot_cells.R
# What: command-line front end of the single-cell track plots: lasco::cell_tracks() on a caller run and its
#       features, then plot_cells_pdf() for every cell (one PDF per clone in tumour mode, per stratum in normal mode,
#       in chunks of --chunk cells), in the copy-number style (--style cn, the default: depth on the copy-number scale,
#       one window size per cell, --bin) or the classic figure of lasco 0.2.2 (--style classic).
# Why: one command per caller run, to look at the data behind each cell's calls.
# Usage: Rscript plot_cells.R --run <caller output dir> [--features <rds>] [--out <dir>] [options]
#        Without --features a run made on a features .rds reads it again (the `features:` line of the run's NOTES.md)
#        when its size and modification time are those of the `features_file:` line, it is usable and none of --dir,
#        --sex, --centromeres is given. Otherwise the feature step is recomputed (cell_features()) on the run's
#        extraction directory (--dir, default the `dir:` line of NOTES.md), cells, sex and centromere table (NOTES.md)
#        and params.yaml.
#        Tumour mode: also the copy-number heatmaps of the run's clones and cells (lasco::plot_cn_heatmap(), all cells
#        of the run whatever --cells), with --heatmap as their minor-allele layer; --heatmap off leaves them out; and
#        the tracks of every clone pseudobulk (lasco::clone_tracks(), plot_clones_pdf()), unless --clone-profiles off.
#        RLIB (env) puts a package library first on the library path.
#        The script's path: system.file("scripts", "plot_cells.R", package = "lasco").
# Inputs: the caller run (result.rds, NOTES.md, params.yaml); a features .rds or the extraction directory.
# Outputs: <out>/<group>[_<k>].pdf, <out>/cells.tsv (cell -> file, page), optionally <out>/tracks.rds; in tumour mode
#          <out>/cn_heatmap_clones.pdf and <out>/cn_heatmap_cells.pdf (unless --heatmap off) and <out>/clone_profiles.pdf
#          (unless --clone-profiles off).

defaults = list(run = "", tracks = "", features = "", dir = "", sex = "", centromeres = "", out = "", cells = "", per_page = 4,
                chunk = 500, agg = 5e6, orient = "auto", cores = 8, save_tracks = FALSE, min_hap = 3, heatmap = "auto",
                style = "cn", bin = "auto", clone_profiles = "on")
usage = paste(
  "Single-cell depth / BAF track plots (lasco::cell_tracks, plot_cells_pdf) of one caller run.",
  "Needs the R packages ggplot2 and patchwork (ggrastr, when installed, rasterises the points).",
  "",
  "  --run <dir>          caller output directory (result.rds)",
  "  --tracks <rds>       tracks.rds of an earlier run of this script (--save-tracks): re-plot without features",
  "  --features <rds>     the run's scn_features .rds (default: the features .rds of a run made on one, the `features:`",
  "                       line of <run>/NOTES.md, when its size and modification time are those recorded in the",
  "                       `features_file:` line and it is usable; else recompute the feature step)",
  "  --dir <path>         extraction directory for the recompute (default: the `dir:` line of <run>/NOTES.md)",
  "  --sex female|male    sample sex for the recompute (default: the `sex:` line of <run>/NOTES.md)",
  "  --centromeres <tsv>  centromere table for the recompute (default: the `centromeres:` line of <run>/NOTES.md, else",
  "                       the hg38 table shipped with the package; precomputed features built before lasco recorded",
  "                       their table leave no line: give --centromeres when they were built on another table)",
  "                       --dir, --sex and --centromeres ask for the recompute: the run's features file is not read",
  "  --out <dir>          output directory (default <run>/cell_plots)",
  "  --cells <file|list>  cells to plot, a file (one per line) or a ';' list (default all cells of the run)",
  "  --per-page <n>       cells per page",
  "  --chunk <n>          cells per PDF",
  "  --agg <bp>           aggregated window size (classic depth points; the smallest BAF window)",
  "  --style <x>          cn | classic: depth on the copy-number scale, one window size per cell, minor-allele strip",
  "                       and one legend per page (cn), or the figure of lasco 0.2.2 (classic)",
  "  --bin <x>            auto | <bp>: window size of the depth points of the cn style (auto: 1 Mb from 100,000",
  "                       fragments, 5 Mb from 20,000, else 10 Mb); a number must be a window size of the tracks:",
  "                       1e6, 5e6, 1e7 or --agg (with --tracks: a size of those tracks)",
  "  --orient <x>         auto | clone | pseudobulk | none (BAF phase-block orientation)",
  "  --min-hap <n>        minimal molecule votes of a BAF point",
  "  --cores <n>          data.table threads",
  "  --save-tracks        also write tracks.rds",
  "  --heatmap <x>        auto | strip | panel | none | off: tumour mode also writes cn_heatmap_clones.pdf and",
  "                       cn_heatmap_cells.pdf (lasco::plot_cn_heatmap() of all cells of the run) with this minor-allele",
  "                       layer (`loh`); off: no heatmaps. Normal mode writes none",
  "  --clone-profiles <x> on | off: tumour mode also writes clone_profiles.pdf, the tracks of every clone pseudobulk",
  "                       (lasco::clone_tracks(), plot_clones_pdf(); from the run alone); off: not",
  "  --version            print the package version and exit",
  "Options take their value as --key value or --key=value; a misspelt, repeated or incomplete option stops.",
  sep = "\n")
if (any(commandArgs(trailingOnly = TRUE) %in% c("-h", "--help"))) {
  cat(usage, "\n\noptions (defaults):\n", sep = "")
  for (k in names(defaults)) cat(sprintf("  --%s (default: %s)\n", gsub("_", "-", k), paste(format(defaults[[k]]), collapse = ",")))
  quit(save = "no", status = 0)
}

local({ l = Sys.getenv("RLIB"); if (nzchar(l)) .libPaths(c(l, .libPaths())) })
if ("--version" %in% commandArgs(trailingOnly = TRUE)) {
  cat(sprintf("lasco %s\n", utils::packageVersion("lasco")))
  quit(save = "no", status = 0)
}
suppressPackageStartupMessages({ library(lasco); library(data.table) })
fail = function(...) { message("plot_cells.R: ", ..., "\nUsage: plot_cells.R --run <caller output dir> [options]; see --help"); quit(save = "no", status = 1) }
# strict parsing: a flag without its value, a non-number for a number, a repeated or unknown flag stop here
a = tryCatch(cli_args(defaults = defaults, usage = usage, strict = TRUE), error = function(e) fail(conditionMessage(e)))
if (!is.character(a$run) || !nzchar(a$run)) fail("--run is required")
if (!a$orient %in% c("auto", "clone", "pseudobulk", "none")) fail("--orient must be auto, clone, pseudobulk or none")
if (!is.character(a$heatmap) || !a$heatmap %in% c("auto", "strip", "panel", "none", "off"))
  fail("--heatmap must be auto, strip, panel, none or off")
if (!is.character(a$style) || !a$style %in% c("cn", "classic")) fail("--style must be cn or classic")
if (!is.character(a$clone_profiles) || !a$clone_profiles %in% c("on", "off")) fail("--clone-profiles must be on or off")
bin = if (is.character(a$bin) && identical(a$bin, "auto")) "auto" else suppressWarnings(as.numeric(a$bin))
if (!identical(bin, "auto") && !(length(bin) == 1 && is.finite(bin) && bin > 0)) fail("--bin must be auto or a window size (bp)")
for (k in c("per_page", "chunk", "agg", "cores", "min_hap")) {
  v = a[[k]]
  ok = is.numeric(v) && length(v) == 1 && is.finite(v) && (if (k == "min_hap") v >= 0 else v > 0)
  if (!ok) fail(sprintf("--%s must be a %s number", gsub("_", "-", k), if (k == "min_hap") "non-negative" else "positive"))
}
if (!is.logical(a$save_tracks) || is.na(a$save_tracks)) fail("--save-tracks takes no value (or TRUE / FALSE)")
for (k in c("tracks", "features", "dir", "sex", "centromeres", "out", "cells"))
  if (!is.character(a[[k]])) fail(sprintf("--%s needs a value", k))
# the window sizes the script asks cell_tracks() for, besides 1 Mb and --agg
track_bins = c(1e6, 5e6, 1e7)
# --bin without --tracks: the tracks will have 1 Mb, --agg and `track_bins`; with --tracks, the sizes of those tracks
# are checked once they are read
if (a$style == "cn" && !identical(bin, "auto") && !nzchar(a$tracks)) {
  sizes = sort(unique(c(1e6, a$agg, track_bins)))
  if (!any(abs(sizes - bin) < 1e-6))
    fail(sprintf("--bin %s is not a window size of the tracks (%s)", format(bin, scientific = FALSE),
                 paste(format(sizes, scientific = FALSE, trim = TRUE), collapse = ", ")))
}
if (nzchar(a$tracks) && !file.exists(a$tracks)) fail("--tracks file not found: ", a$tracks)
if (nzchar(a$features) && !file.exists(a$features)) fail("--features file not found: ", a$features)
if (nzchar(a$centromeres) && !file.exists(a$centromeres)) fail("--centromeres file not found: ", a$centromeres)
read_rds = function(path, flag) tryCatch(readRDS(path), error = function(e) fail(sprintf("--%s is not an .rds file: %s", flag, path)))
setDTthreads(as.integer(a$cores))
res = tryCatch(read_lasco(a$run), error = function(e) fail(conditionMessage(e)))
out = if (nzchar(a$out)) a$out else file.path(a$run, "cell_plots")
notes = if (file.exists(file.path(a$run, "NOTES.md"))) readLines(file.path(a$run, "NOTES.md")) else character()
note_val = function(key) { l = grep(sprintf("^- %s: ", key), notes, value = TRUE); if (length(l)) sub(sprintf("^- %s: ", key), "", l[1]) else "" }
for (p in c("ggplot2", "patchwork")) if (!requireNamespace(p, quietly = TRUE)) fail("needs the R package ", p)

dir.create(out, showWarnings = FALSE, recursive = TRUE)
# tumour mode: copy-number heatmaps of the run's clones and of all its cells. They need the result alone, so they are
# written before the feature step: a run whose extraction directory is gone still gets them. A failure is logged and
# does not stop the track plots
if (res$mode == "tumour" && a$heatmap != "off") {
  write_heatmap = function(level, file, width, height) {
    t0 = Sys.time()
    hd = cn_heatmap_data(res, level = level)
    loh = if (a$heatmap == "auto") (if (nrow(hd$rows) <= 60) "strip" else "panel") else a$heatmap   # as plot_cn_heatmap()
    p = plot_cn_heatmap(hd, loh = loh)
    prev = grDevices::dev.cur()
    dev = lasco:::open_pdf_device(file.path(out, file), width = width(nrow(hd$rows)), height = height(nrow(hd$rows)))
    on.exit(lasco:::close_device(dev, prev), add = TRUE)
    print(p)
    cli_log(sprintf("%s: %d %s, %d segments, minor-allele layer %s, %.1f min", file, nrow(hd$rows),
                    if (level == "clone") "clones" else "cells", nrow(hd$segments), loh,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  for (h in list(list("clone", "cn_heatmap_clones.pdf", function(n) 14, function(n) 2.2 + 0.35 * min(n, 60)),
                 list("cell", "cn_heatmap_cells.pdf", function(n) 16, function(n) 10))) {
    r = tryCatch(write_heatmap(h[[1]], h[[2]], h[[3]], h[[4]]), error = function(e) e)
    if (inherits(r, "error")) {
      unlink(file.path(out, h[[2]]))
      cli_log(sprintf("%s not written: %s", h[[2]], conditionMessage(r)))
    }
  }
}

# tumour mode: the tracks of every clone pseudobulk, from the result alone (before the feature step, as the heatmaps);
# a failure is logged and does not stop the cell plots
if (res$mode == "tumour" && a$clone_profiles == "on") {
  r = tryCatch({
    t0 = Sys.time()
    ctr = clone_tracks(res)
    plot_clones_pdf(ctr, file.path(out, "clone_profiles.pdf"))
    cli_log(sprintf("clone_profiles.pdf: %d clones, %.1f min", nrow(ctr$meta), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }, error = function(e) e)
  if (inherits(r, "error")) {
    unlink(file.path(out, "clone_profiles.pdf"))
    cli_log(sprintf("clone_profiles.pdf not written: %s", conditionMessage(r)))
  }
}

if (nzchar(a$tracks)) {
  cli_log("reading tracks ", a$tracks)
  feat = NULL
} else if (nzchar(a$features)) {
  cli_log("reading features ", a$features)
  feat = read_rds(a$features, "features")
  if (!inherits(feat, "scn_features")) fail("--features is not an scn_features .rds: ", a$features)
} else {
  # a run made on a features .rds: the file it read (the `features:` line), when it is unchanged (the `features_file:`
  # line: size and modification time as call_scn() writes them), unless a recompute is asked for
  rec = note_val("features")
  rec_path = nzchar(rec) && !identical(rec, "computed")
  stamp = note_val("features_file")
  found = if (rec_path && file.exists(rec)) with(file.info(rec), sprintf("%.0f bytes, modified %s", size, format(mtime, "%F %T", tz = "UTC"))) else ""
  feat = NULL
  if (rec_path && (nzchar(a$dir) || nzchar(a$sex) || nzchar(a$centromeres))) {
    cli_log("--dir, --sex or --centromeres given: recomputing the feature step, not reading the run's features ", rec)
  } else if (rec_path && !nzchar(stamp)) {
    cli_log("NOTES.md has no `features_file:` line (a run written before lasco recorded it) to check the run's features ", rec,
            " against: recomputing the feature step")
  } else if (rec_path && !file.exists(rec)) {
    cli_log("the run's features ", rec, " (the `features:` line of NOTES.md) are gone: recomputing the feature step")
  } else if (rec_path && !identical(found, stamp)) {
    cli_log("the run's features ", rec, " changed since the run (recorded: ", stamp, "; found: ", found, "): recomputing the feature step")
  } else if (rec_path) {
    cli_log("reading the run's features ", rec, " (the `features:` line of NOTES.md)")
    f = tryCatch(readRDS(rec), error = function(e) e)
    why = if (inherits(f, "error")) "not an .rds file" else if (!inherits(f, "scn_features")) "not an scn_features object" else
      if (is.null(f[["win"]]) || is.null(f[["votes"]]) || is.null(f[["atoms"]])) "no `win`, `votes` or `atoms`, which cell_tracks() needs" else
      if (!any(as.character(res$cells$cell) %in% colnames(f[["win"]]$x))) "none of the run's cells"
    if (is.null(why)) feat = f else cli_log("the run's features ", rec, " are not usable (", why, "): recomputing the feature step")
    rm(f)
  }
}
if (is.null(feat) && !nzchar(a$tracks)) {
  dir = if (nzchar(a$dir)) a$dir else note_val("dir")
  sex = if (nzchar(a$sex)) a$sex else note_val("sex")
  if (identical(sex, "from cells")) sex = ""   # the run took the sex from the cells table: cell_features() does too
  if (!nzchar(dir) || !dir.exists(dir)) fail("no extraction directory: give --dir (NOTES.md has none, or it is gone: ", dir, ")")
  cen = a$centromeres
  if (!nzchar(cen)) {
    cen = note_val("centromeres")
    if (identical(cen, "table")) fail("the run was given a centromere table in R (NOTES.md: `centromeres: table`): give --centromeres <tsv>")
    if (nzchar(cen) && !file.exists(cen)) fail("the run's centromere table is gone (NOTES.md: `centromeres: ", cen, "`): give --centromeres <tsv>")
    if (!nzchar(cen) && rec_path)
      cli_log("the centromere table of the run's precomputed features is not recorded (no `centromeres:` line in NOTES.md): ",
              "recomputing on hg38; give --centromeres <tsv> if the features were built on another table")
  }
  pf = file.path(a$run, "params.yaml")
  params = lasco:::split_params(caller_params(if (file.exists(pf)) pf else NULL))$params
  ct = as.data.table(res$cells)
  cm = ct[, intersect(c("cell", "cell_type", "group", "flat", "fold", "stratum", "n_frag"), names(ct)), with = FALSE]
  method = if (res$mode == "normal") "celltype" else "model"
  if (method == "celltype" && (!"cell_type" %in% names(cm) || all(is.na(cm$cell_type)))) cm[, cell_type := "all"]
  cli_log(sprintf("cell_features (%s depth) on %s: %d cells, sex %s, centromeres %s", method, dir, nrow(ct), sex,
                  if (nzchar(cen)) cen else "hg38 (package)"))
  feat = cell_features(dir, cells = ct$cell, cell_meta = cm, method = method, sex = if (nzchar(sex)) sex else NULL,
                       centromeres = if (nzchar(cen)) cen else NULL, params = params, verbose = TRUE)
}

cells = if (nzchar(a$cells)) {
  if (file.exists(a$cells)) readLines(a$cells) else strsplit(a$cells, ";", fixed = TRUE)[[1]]
} else NULL
if (is.null(feat)) {
  tr = read_rds(a$tracks, "tracks")
  if (!inherits(tr, "cell_tracks")) fail("--tracks is not a cell_tracks .rds: ", a$tracks)
  fcells = tr$meta$cell
} else fcells = colnames(feat$win$x)
if (is.null(cells)) cells = intersect(as.character(res$cells$cell), fcells)
drop = setdiff(cells, fcells)
if (length(drop)) { cli_log(sprintf("%d cells are not in the features / tracks; skipped", length(drop))); cells = setdiff(cells, drop) }
if (!length(cells)) fail("no cells to plot")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

if (!is.null(feat)) {
  cli_log(sprintf("cell_tracks: %d cells", length(cells)))
  tr = cell_tracks(feat, res, cells = cells, agg = a$agg, orient = a$orient, bins = track_bins)
  rm(feat); invisible(gc())
}
tr$meta = tr$meta[cell %in% cells]
cli_log(sprintf("tracks: %d depth, %d BAF, %d segment rows; orientation %s", nrow(tr$depth), nrow(tr$baf), nrow(tr$fit),
                attr(tr, "orient")))
if (isTRUE(a$save_tracks) && !nzchar(a$tracks)) saveRDS(tr, file.path(out, "tracks.rds"))
if (a$style == "cn" && !identical(bin, "auto") && !any(abs(unique(tr$depth$size) - bin) < 1e-6))
  fail(sprintf("--bin %s is not a window size of the tracks (%s)", format(bin, scientific = FALSE),
               paste(format(sort(unique(tr$depth$size)), scientific = FALSE, trim = TRUE), collapse = ", ")))

# groups: clone (tumour) or stratum (normal); cells by decreasing fragment count
m = copy(tr$meta)
m[, grp := if (res$mode == "tumour") fifelse(is.na(clone), "noclone", as.character(clone)) else
  fifelse(is.na(stratum), "all", as.character(stratum))]
m[, grp := gsub("[^A-Za-z0-9_.-]", "_", sub("^>=", "ge", sub("^<", "lt", grp)))]   # strata "<20k" -> lt20k, ">=50k" -> ge50k
m = m[order(grp, -n_frag)]
m[, k := (seq_len(.N) - 1L) %/% a$chunk + 1L, by = grp]
m[, n_k := max(k), by = grp]
m[, file := fifelse(n_k > 1, sprintf("%s_%02d.pdf", grp, k), sprintf("%s.pdf", grp))]
m[, page := (seq_len(.N) - 1L) %/% a$per_page + 1L, by = file]
for (f in unique(m$file)) {
  t0 = Sys.time()
  cc = m[file == f, cell]
  plot_cells_pdf(tr, file.path(out, f), cells = cc, per_page = a$per_page, min_hap = a$min_hap, style = a$style, bin = bin)
  cli_log(sprintf("%s: %d cells, %.1f MB, %.1f min", f, length(cc), file.size(file.path(out, f)) / 2^20,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
fwrite(m[, .(cell, clone, stratum, n_frag, n_confirmed, n_inherited, file, page)], file.path(out, "cells.tsv"), sep = "\t")
cli_log("done: ", out)
