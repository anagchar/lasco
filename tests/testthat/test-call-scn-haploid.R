# test-call-scn-haploid.R: the one-copy model of the male sex chromosomes in call_scn() (params$haploid_model) on
# sim_norm_m written in the extraction layout, with the female sim_norm_f and the tumour sim_tum2 as controls; and
# plot_cells.R on a call_scn.R --features run (the recorded features read back when unchanged, else recomputed with the
# recorded centromere table). Shared definitions and the cached run of sim_norm_f: helper-call-scn.R; normal mode and
# the rest of the command line: test-call-scn-normal.R.

# ---- one-copy model of the male sex chromosomes (params$haploid_model) ---------------------------------------------

# tumour mode on sim_tum2 (male, no chrY) with the given parameters (the one-copy model is ignored there)
tum_result = function(params = caller_defaults()) {
  s = sim_tum2
  cm = data.table(cell = s$scn$cells$cell, group = s$scn$cells$cell_type)
  call_w(sim_dir("sim_tum2"), "tumour", cell_meta = cm, cells = cm$cell, sex = "male", groups = "group", verbose = FALSE,
         centromeres = cs_centromeres(s$scn$bins), params = params)
}
male_result = function(haploid) {
  key = paste0("male_", haploid)
  if (is.null(call_cache[[key]])) {
    p = modifyList(caller_defaults(), list(haploid_model = haploid))
    call_cache[[key]] = call_scn(sim_dir("sim_norm_m"), "normal", sex = "male", centromeres = cs_centromeres(sim_norm_m$scn$bins),
                                 params = p, verbose = FALSE)
  }
  call_cache[[key]]
}

# singlet carriers of sim_norm_m's private events (1 = loss of Y, 2 = chrX gain, 3 = chr8 gain) and all carrier barcodes
male_carriers = function() {
  tr = sim_norm_m$truth
  cells = sim_norm_m$scn$cells$cell
  car = lapply(tr$carriers, function(n) unique(cells[tr$nuclei$cell[n]]))
  single = tr$cells[n_nuclei == 1, cell]
  list(all = car, single = lapply(car, intersect, single))
}

test_that("simulate_scn: a male has one chrX and one chrY copy, a female no chrY", {
  g = sim_genome(c(chr1 = 20e6, chrX = 10e6, chrY = 10e6))
  m = simulate_scn(n_cells = 20, genome = g, sex = "male", events = NULL, multiplet_rate = 0, seed = 3)
  y = m$scn$bins$chrom == "chrY"; x = m$scn$bins$chrom == "chrX"
  expect_true(all(m$truth$cn[y, ] == 1) && all(m$truth$cn[x, ] == 1) && all(m$truth$cn[!x & !y, ] == 2))
  expect_gt(sum(m$scn$counts[y, ]), 0)
  f = simulate_scn(n_cells = 20, genome = g, sex = "female", events = NULL, multiplet_rate = 0, seed = 3)
  expect_true(all(f$truth$cn[y, ] == 0) && all(f$truth$cn[!y, ] == 2))
  expect_equal(sum(f$scn$counts[y, ]), 0)
  # loss of Y in sim_norm_m: carriers have no chrY copy and no chrY fragments
  car = male_carriers()$single[[1]]
  expect_gte(length(car), 3)
  ym = sim_norm_m$scn$bins$chrom == "chrY"
  expect_true(all(sim_norm_m$truth$cn[ym, car] == 0))
  expect_equal(sum(sim_norm_m$scn$counts[ym, car]), 0)
})

test_that("haploid_model = FALSE: no chrY regions, no ploidy, chrY bins unused (the model without the option)", {
  r0 = male_result(FALSE)
  expect_false(any(r0$regions$chrom == "chrY"))
  expect_false("ploidy" %in% names(r0$regions))
  expect_false("ploidy" %in% names(r0$features))
  expect_true(all(is.na(r0$thresholds[level == "cell", sexgrp])))
  expect_false(any(grepl("one-copy model", r0$notes)))
})

test_that("haploid_model = TRUE: loss of Y and male X gains are called per cell; autosomes, pools, female and tumour unchanged", {
  r0 = male_result(FALSE); r1 = male_result(TRUE)
  car = male_carriers()
  # chrY regions (no centromere row is needed: the test table has one, so chrYp / chrYq exist here), all one copy
  yr = r1$regions[chrom == "chrY"]
  expect_true(all(c("chrY", "5Mb|chrY:0") %in% yr$region))
  expect_true(all(r1$regions[chrom %in% c("chrX", "chrY"), ploidy] == 1L))
  expect_true(all(r1$regions[!chrom %in% c("chrX", "chrY"), ploidy] == 2L))
  expect_false(any(yr$null_region) || any(yr$allelic_ok))
  expect_true(any(grepl("one-copy model", r1$notes)))
  # per-cell calls: loss of Y on its carriers, chrX gains on theirs; no chrX / chrY call on a non-carrier
  cl = r1$calls[level == "cell" & called & reportable]
  gy = unique(cl[region == "chrY" & state == "loss", cell])
  gx = unique(cl[region == "chrX" & state == "gain", cell])
  rec_y = length(intersect(gy, car$single[[1]])) / length(car$single[[1]])
  rec_x = length(intersect(gx, car$single[[2]])) / length(car$single[[2]])
  non_y = setdiff(r1$cells$cell, car$all[[1]]); non_x = setdiff(r1$cells$cell, car$all[[2]])
  fr_y = length(intersect(gy, non_y)) / length(non_y); fr_x = length(intersect(gx, non_x)) / length(non_x)
  message(sprintf("haploid_model on sim_norm_m: loss of Y recall %.2f (%d singlet carriers), false %.3f; chrX gain recall %.2f (%d), false %.3f",
                  rec_y, length(car$single[[1]]), fr_y, rec_x, length(car$single[[2]]), fr_x))
  # every singlet carrier is called (6 with loss of Y, 12 with the chrX gain), and no non-carrier has a chrX / chrY call
  expect_equal(lengths(car$single)[1:2], c(6L, 12L))
  expect_equal(rec_y, 1); expect_equal(rec_x, 1)
  expect_equal(fr_y, 0); expect_equal(fr_x, 0)
  expect_equal(cl[chrom %in% c("chrX", "chrY") & !cell %in% c(car$all[[1]], car$all[[2]]), .N], 0L)
  # the window gain rule ran on these features (chromosome-scale phasing), so the round-5 label and gain steps are live
  expect_identical(r1$null_fit$resolved_gain_rule$rule, "window")
  # without the option loss of Y is not callable (no chrY rows)
  expect_equal(r0$calls[chrom == "chrY", .N], 0L)
  # one-copy rows have thresholds of their own (the autosomal null scored depth-only as one-copy rows); their realised
  # false-call rate on the null cells stays small
  th = r1$thresholds[level == "cell"]
  expect_setequal(unique(th$sexgrp), c("A", "X", "Y"))
  expect_true(all(th[sexgrp %in% c("X", "Y"), null_source] == "autosomal_depth_only"))
  hz = r1$null_fit$haploid_z_scale
  expect_setequal(hz$sexgrp, c("X", "Y"))
  expect_true(all(hz$scale >= 1))
  sc = r1$scores[ploidy == 1 & null_cell == TRUE & !(chrom == "chrY" & cell %in% car$all[[1]]) & !(chrom == "chrX" & cell %in% car$all[[2]])]
  # at most 8 false calls per 1,000 one-copy null rows in every class
  nr = sc[, .(n = .N, per_1000 = 1000 * mean(call_s_comb)), by = .(chrom, class)]
  message(sprintf("haploid_model on sim_norm_m: one-copy null calls per 1,000: %s",
                  paste(nr[, sprintf("%s %s %.2f (%d)", chrom, class, per_1000, n)], collapse = ", ")))
  expect_true(all(nr$per_1000 <= 8))
  # autosomes: features, scores, thresholds, cell and pooled calls identical to the run without the option
  auto = function(x) x[!chrom %in% c("chrX", "chrY")]
  key = c("cell", "region")
  f0 = auto(r0$features); f1 = auto(r1$features)[, names(f0), with = FALSE]
  setkeyv(f0, key); setkeyv(f1, key)
  expect_identical(f1, f0)
  s0 = auto(r0$scores); s1 = auto(r1$scores)[, names(s0), with = FALSE]
  setkeyv(s0, key); setkeyv(s1, key)
  expect_identical(s1, s0)
  t0 = r0$thresholds; t1 = r1$thresholds[sexgrp == "A" | level != "cell"]
  cn = setdiff(names(t0), "sexgrp")
  expect_identical(t1[level == "cell", cn, with = FALSE], t0[level == "cell", cn, with = FALSE])
  expect_identical(t1[level != "cell", names(t0), with = FALSE], t0[level != "cell"])
  # calls and events: identical but for the descriptive BH q, which is computed over all tested rows (the one-copy rows
  # are not tested, event_fdr()); q is the only column that moves, p does not
  c0 = r0$calls[!chrom %in% c("chrX", "chrY") | level == "pool"]; c1 = r1$calls[!chrom %in% c("chrX", "chrY") | level == "pool"]
  expect_identical(names(c1), names(c0))
  expect_identical(c1[, !"q"], c0[, !"q"])                                 # incl. the chrX pooled calls (two-copy model)
  expect_identical(r1$embedding, r0$embedding)
  expect_identical(r1$pools, r0$pools)
  ev = function(x) x[!chrom %in% c("chrX", "chrY")]
  expect_identical(names(r1$events), names(r0$events))
  expect_identical(ev(r1$events)[, !"q"], ev(r0$events)[, !"q"])
  expect_identical(r1$false_calls, r0$false_calls)
  expect_identical(r1$false_events, r0$false_events)
  expect_identical(r1$expected_false[chrom_group == "A"], r0$expected_false[chrom_group == "A"])
  # one-copy rows are not tested; with the model off the chrX rows are (borrowing the autosomal null)
  oc = r1$calls[level == "cell" & chrom %in% c("chrX", "chrY")]
  expect_true(all(is.na(oc$p) & is.na(oc$q) & is.na(oc$null_borrowed)))
  expect_true(any(!is.na(r0$calls[level == "cell" & chrom == "chrX", p])))
  # a female run is unaffected by the option
  rf = call_scn(sim_dir("sim_norm_f"), "normal", sex = "female", centromeres = cs_centromeres(sim_norm_f$scn$bins), verbose = FALSE,
                params = modifyList(caller_defaults(), list(haploid_model = TRUE)))
  r_f = norm_result()
  for (k in c("calls", "thresholds", "events", "regions", "features", "scores", "pools", "embedding")) expect_identical(rf[[k]], r_f[[k]], info = k)
  expect_true(any(grepl("haploid_model: not used \\(sex female\\)", rf$feature_info$notes)))
  # tumour mode ignores the option with a warning and gives the same result
  r_t = tum_result()$r
  x_t1 = tum_result(modifyList(caller_defaults(), list(haploid_model = TRUE)))
  expect_true(any(grepl("ignored in tumour mode", x_t1$w)))
  r_t1 = x_t1$r
  for (k in c("calls", "clones", "assignments", "segments", "regions", "events", "thresholds")) expect_identical(r_t1[[k]], r_t[[k]], info = k)
  expect_false(r_t1$params$haploid_model)
})

test_that("haploid_model = TRUE: one-copy rows keep their calls through the LOH labels, label inheritance and window gain rule", {
  r1 = male_result(TRUE)
  car = male_carriers()
  cl = r1$calls[level == "cell" & chrom %in% c("chrX", "chrY") & called %in% TRUE]
  expect_gt(nrow(cl), 0)
  # depth-only: no configuration, no label or window-gain text, no window-gain columns, no LOH label bounds
  expect_true(all(is.na(cl$config)))
  expect_false(any(grepl("label|window gain|extent", cl$resolved)))
  expect_true(all(is.na(cl$wg) & is.na(cl$label_z_up) & is.na(cl$label_z_dn)))
  expect_true(all(r1$scores[ploidy == 1, allelic_ok] %in% FALSE))
  expect_true(all(is.na(r1$scores[ploidy == 1, window_gain])))
  # the called one-copy states are those of the scores, and every carrier's whole-chromosome call stays reportable
  # (per-cell call rows exist for the classes of the calling policy: 5 / 10 Mb tiles are pooled only)
  sc = r1$scores[ploidy == 1 & call_s_comb %in% TRUE & class %in% unique(r1$calls[level == "cell", class])]
  expect_gt(nrow(sc), 0)
  k = match(paste(sc$cell, sc$region), paste(cl$cell, cl$region))
  expect_false(anyNA(k))
  expect_identical(cl$state[k], sc$state_comb)
  y = cl[region == "chrY" & cell %in% car$single[[1]]]
  expect_true(all(y$state == "loss" & y$reportable))
  x = cl[region == "chrX" & cell %in% car$single[[2]]]
  expect_true(all(x$state == "gain" & x$reportable))
  # events of the carriers carry the one-copy states
  ev = r1$events[level == "cell" & chrom == "chrY" & cell %in% car$single[[1]]]
  expect_setequal(unique(ev$cell), car$single[[1]])
  expect_true(all(ev$state == "loss"))
})

test_that("haploid_model: the default run does not reach the one-copy code (male and female), and a written run reads back", {
  # the default (haploid_model FALSE) with the one-copy entry points replaced by errors gives the default result
  local_mocked_bindings(haploid_thresholds = function(...) stop("one-copy code reached"),
                        haploid_z_scale = function(...) stop("one-copy code reached"),
                        normalise_extra_bins = function(...) stop("one-copy code reached"),
                        one_copy_shift = function(...) stop("one-copy code reached"))
  ks = c("calls", "events", "thresholds", "cells", "regions", "features", "scores", "pools", "false_calls", "expected_false",
         "null_fit")
  rm_ = call_scn(sim_dir("sim_norm_m"), "normal", sex = "male", centromeres = cs_centromeres(sim_norm_m$scn$bins), verbose = FALSE)
  r0 = male_result(FALSE)
  for (k in ks) expect_identical(rm_[[k]], r0[[k]], info = k)
  expect_false("ploidy" %in% names(rm_$scores))
  rf = withCallingHandlers(call_scn(sim_dir("sim_norm_f"), "normal", sex = "female", centromeres = cs_centromeres(sim_norm_f$scn$bins),
                                    verbose = FALSE), warning = function(w) invokeRestart("muffleWarning"))
  r_f = norm_result()
  for (k in ks) expect_identical(rf[[k]], r_f[[k]], info = k)
  # a written one-copy run reads back with its one-copy columns and parameters
  r1 = male_result(TRUE)
  out = file.path(tempdir(), "callscn_male_hap")
  write_lasco(r1, out)
  rb = read_lasco(out)
  expect_true(all(c("sexgrp", "null_source") %in% names(rb$thresholds)))
  expect_setequal(unique(rb$thresholds[level == "cell", sexgrp]), c("A", "X", "Y"))
  expect_true("ploidy" %in% names(rb$regions))
  expect_identical(rb$regions$ploidy, r1$regions$ploidy)
  expect_identical(rb$params$haploid_shifts, r1$params$haploid_shifts)
  expect_true(isTRUE(rb$params$haploid_model))
  expect_equal(caller_params(file.path(out, "params.yaml"))$haploid_shifts, caller_defaults()$haploid_shifts)
})

test_that("haploid_model: precomputed features that disagree with the run's setting warn", {
  s = sim_norm_m
  fh = cell_features(sim_dir("sim_norm_m"), sex = "male", centromeres = cs_centromeres(s$scn$bins),
                     params = modifyList(caller_defaults(), list(haploid_model = TRUE)))
  expect_true(any(fh$long$ploidy %in% 1) && any(fh$regions$chrom == "chrY") && any(fh$use_y))
  # off with one-copy features
  x = call_w(sim_dir("sim_norm_m"), "normal", features = fh, embedding = FALSE, verbose = FALSE)
  expect_true(any(grepl("built with haploid_model", x$w)))
  # on with features built without it (the male features of the run without the option)
  f0 = fh
  f0$long = f0$long[chrom != "chrY"][, ploidy := NULL]
  f0$regions = f0$regions[chrom != "chrY"][, ploidy := NULL]
  f0$use_y = NULL
  x0 = call_w(sim_dir("sim_norm_m"), "normal", features = f0, embedding = FALSE, verbose = FALSE,
              params = modifyList(caller_defaults(), list(haploid_model = TRUE)))
  expect_true(any(grepl("built without haploid_model", x0$w)))
  expect_false(any(x0$r$regions$chrom == "chrY"))
})

# ---- plot_cells.R on a call_scn.R --features run ---------------------------------------------------------------------

test_that("plot_cells.R on a call_scn.R --features run reads the recorded features when unchanged; else it recomputes with the recorded table", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  skip_on_cran()                                       # ~2 min of Rscript runs
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  rs = file.path(R.home("bin"), "Rscript")
  run = function(script, ...) suppressWarnings(system2(rs, c(system.file("scripts", script, package = "lasco"), ...),
                                                       stdout = TRUE, stderr = TRUE))
  stamp_of = function(f) { fi = file.info(f); sprintf("%.0f bytes, modified %s", fi$size, format(fi$mtime, "%F %T", tz = "UTC")) }
  d = sim_dir("sim_norm_f")
  cen = file.path(tempdir(), "cli_centromeres.tsv")
  fwrite(cs_centromeres(sim_norm_f$scn$bins), cen, sep = "\t")
  # features built on the simulation's table given as a path (norm_features() was built on the same table, given in R)
  fe = norm_features()
  fe$centromeres = normalizePath(cen)
  frds = file.path(tempdir(), "callscn_cli_pre_features.rds")
  saveRDS(fe, frds)
  rp = file.path(tempdir(), "callscn_cli_pre")
  unlink(rp, recursive = TRUE)
  owd = setwd(tempdir())
  log = tryCatch(run("call_scn.R", "--dir", d, "--out", rp, "--features", basename(frds), "--no-embedding", "--cores", "1"),
                 finally = setwd(owd))
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  nt = readLines(file.path(rp, "NOTES.md"))
  expect_true(paste0("- features: ", normalizePath(frds)) %in% nt, info = paste(nt, collapse = "\n"))   # absolute, given relative
  expect_true(paste0("- centromeres: ", normalizePath(cen)) %in% nt, info = paste(nt, collapse = "\n"))
  expect_identical(nt[grep("^- features: ", nt) + 1L], paste0("- features_file: ", stamp_of(frds)))   # the file's stamp
  cells = fread(file.path(rp, "cells.tsv"))$cell[c(1, 50, 100)]
  cl = shQuote(paste(cells, collapse = ";"))
  # no flags: the features the run used, not a recompute
  po = file.path(tempdir(), "callscn_cli_pre_plots")
  unlink(po, recursive = TRUE)
  log = run("plot_cells.R", "--run", rp, "--out", po, "--cells", cl, "--cores", "1", "--per-page", "2", "--save-tracks")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl(paste0("reading the run's features ", normalizePath(frds), " (the `features:` line of NOTES.md)"), log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_false(any(grepl("cell_features", log, fixed = TRUE)))
  # the script asks for 1, 5 and 10 Mb windows
  expect_equal(readRDS(file.path(po, "tracks.rds")), cell_tracks(fe, read_lasco(rp), cells = cells, bins = c(1e6, 5e6, 1e7)))
  # copies of the run with another features file and stamp (NULL: no `features_file:` line, as in runs written before
  # it was recorded), with or without the centromeres line
  ro_pre = function(name, features, stamp, drop_cen = FALSE) {
    dd = file.path(tempdir(), name)
    unlink(dd, recursive = TRUE); dir.create(dd)
    file.copy(list.files(rp, full.names = TRUE), dd)
    x = sub("^- features: .*$", paste0("- features: ", features), nt)
    x = if (is.null(stamp)) grep("^- features_file: ", x, value = TRUE, invert = TRUE) else sub("^- features_file: .*$", paste0("- features_file: ", stamp), x)
    if (drop_cen) x = grep("^- centromeres: ", x, value = TRUE, invert = TRUE)
    writeLines(x, file.path(dd, "NOTES.md"))
    dd
  }
  # the file changed since the run (here only its modification time): recomputed, not read
  f2 = file.path(tempdir(), "callscn_cli_pre_features2.rds")
  file.copy(frds, f2, overwrite = TRUE)
  s2 = stamp_of(f2)
  rc = ro_pre("callscn_cli_pre_changed", f2, s2)
  Sys.setFileTime(f2, file.info(f2)$mtime - 3600)
  log = run("plot_cells.R", "--run", rc, "--out", file.path(tempdir(), "callscn_cli_pre_plots_changed"), "--cells", cl, "--cores", "1")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl(sprintf("the run's features %s changed since the run (recorded: %s; found: %s): recomputing", f2, s2, stamp_of(f2)),
                        log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_false(any(grepl("reading the run's features", log, fixed = TRUE)))
  expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE)))
  # no `features_file:` line and a relative `features:` path (runs written before this change): recomputed, not read,
  # even where the relative path names a features file
  rn = ro_pre("callscn_cli_pre_nostamp", basename(frds), NULL)
  owd = setwd(tempdir())
  log = tryCatch(run("plot_cells.R", "--run", rn, "--out", file.path(tempdir(), "callscn_cli_pre_plots_nostamp"), "--cells", cl, "--cores", "1"),
                 finally = setwd(owd))
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl(paste0("NOTES.md has no `features_file:` line (a run written before lasco recorded it) to check the run's features ",
                               basename(frds), " against: recomputing"), log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_false(any(grepl("reading the run's features", log, fixed = TRUE)))
  expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE)))
  gone = file.path(tempdir(), "no_such_recorded_features.rds")
  rg = ro_pre("callscn_cli_pre_gone", gone, stamp_of(frds))
  log = run("plot_cells.R", "--run", rg, "--out", file.path(tempdir(), "callscn_cli_pre_plots_gone"), "--cells", cl, "--cores", "1")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl(paste0("the run's features ", gone, " (the `features:` line of NOTES.md) are gone: recomputing"), log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE)))
  expect_true(any(grepl(paste0("centromeres ", normalizePath(cen)), log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  # not an scn_features object, and no centromeres line (features built before lasco recorded their table): hg38, said so
  not_feat = file.path(tempdir(), "callscn_cli_pre_not_features.rds")
  saveRDS(list(a = 1), not_feat)
  ru = ro_pre("callscn_cli_pre_unusable", not_feat, stamp_of(not_feat), drop_cen = TRUE)
  log = run("plot_cells.R", "--run", ru, "--out", file.path(tempdir(), "callscn_cli_pre_plots_unusable"), "--cells", cl, "--cores", "1")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl(paste0("the run's features ", not_feat, " are not usable (not an scn_features object): recomputing"), log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_true(any(grepl("the centromere table of the run's precomputed features is not recorded", log, fixed = TRUE)),
              info = paste(log, collapse = "\n"))
  expect_true(any(grepl("centromeres hg38 (package)", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  # other unusable files, each with a matching stamp so the usability check is reached
  not_rds = file.path(tempdir(), "callscn_cli_pre_not_rds.rds")
  writeLines("not an rds", not_rds)
  fv = fe
  fv$votes = NULL
  no_votes = file.path(tempdir(), "callscn_cli_pre_no_votes.rds")
  saveRDS(fv, no_votes)
  fo = fe
  colnames(fo$win$x) = paste0("other_", colnames(fo$win$x))
  other_cells = file.path(tempdir(), "callscn_cli_pre_other_cells.rds")
  saveRDS(fo, other_cells)
  rm(fv, fo)
  for (k in list(list(not_rds, "not an .rds file"), list(no_votes, "no `win`, `votes` or `atoms`, which cell_tracks() needs"),
                 list(other_cells, "none of the run's cells"))) {
    rk = ro_pre(paste0("callscn_cli_pre_", basename(tools::file_path_sans_ext(k[[1]]))), k[[1]], stamp_of(k[[1]]))
    log = run("plot_cells.R", "--run", rk, "--out", paste0(rk, "_plots"), "--cells", cl, "--cores", "1")
    expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
    expect_true(any(grepl(sprintf("the run's features %s are not usable (%s): recomputing", k[[1]], k[[2]]), log, fixed = TRUE)),
                info = paste(log, collapse = "\n"))
    expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE)), info = k[[2]])
  }
  # --sex or --centromeres alone on the run with its usable features: recomputed, not read, with the given sex or table
  cen2 = file.path(tempdir(), "cli_centromeres_given.tsv")
  file.copy(cen, cen2, overwrite = TRUE)
  for (k in list(c("--sex", "female", "sex female, "), c("--centromeres", cen2, paste0("centromeres ", cen2)))) {
    log = run("plot_cells.R", "--run", rp, k[1], k[2], "--out", file.path(tempdir(), paste0("callscn_cli_pre_plots", sub("^-+", "_", k[1]))),
              "--cells", cl, "--cores", "1")
    expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
    expect_true(any(grepl(paste0("--dir, --sex or --centromeres given: recomputing the feature step, not reading the run's features ",
                                 normalizePath(frds)), log, fixed = TRUE)), info = paste(log, collapse = "\n"))
    expect_false(any(grepl(paste0("reading the run's features ", normalizePath(frds), " (the"), log, fixed = TRUE)), info = k[1])
    expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE) & grepl(k[3], log, fixed = TRUE)),
                info = paste(log, collapse = "\n"))
  }
  # --dir (also --sex, --centromeres) asks for the recompute: the recorded features are not read
  log = run("plot_cells.R", "--run", rp, "--dir", file.path(tempdir(), "no_such_extraction"), "--out", file.path(tempdir(), "callscn_cli_pre_plots_dir"))
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("--dir, --sex or --centromeres given: recomputing the feature step", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_true(any(grepl("no extraction directory: give --dir", log, fixed = TRUE)))
})
