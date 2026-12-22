# test-call-scn.R: the pipeline (R/call_scn.R): caller parameters from caller.yaml, input normalisation, call_scn()
# end to end on the sim_norm_f simulation written in the extraction layout (features -> embedding ->
# caller_normal), the output writer / reader and the summary, the tumour-mode dispatch to the tumour mode, and the CLI.

# centromere table of sim_genome(): p = [0, 0.4 x length)
cs_centromeres = function(bins) {
  cs = bins[, .(len = max(end)), by = chrom]
  cs[, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)]
}

call_cache = new.env()
sim_dir = function(name) {
  key = paste0(name, "_dir")
  if (is.null(call_cache[[key]])) {
    d = file.path(tempdir(), paste0("callscn_", name))
    unlink(d, recursive = TRUE)
    invisible(capture.output(suppressMessages(write_sim_dataset(get(name), d))))
    call_cache[[key]] = d
  }
  call_cache[[key]]
}
# a simulation written with the phase sets of `chroms` replaced: `block` bp read-backed blocks (orientation kept), or
# one phase set per chromosome (block = NULL), e.g. a hybrid phase with one chromosome left in blocks
rephased_dir = function(name, chroms, block = NULL) {
  key = paste0(name, "_", paste(chroms, collapse = "_"), "_", if (is.null(block)) "chrom" else format(block), "_dir")
  if (is.null(call_cache[[key]])) {
    s = get(name)
    s$fragments = copy(s$fragments)
    if (is.null(block)) s$fragments[chrom %in% chroms & ps > 0, ps := min(ps), by = chrom]
    else s$fragments[chrom %in% chroms & ps > 0, ps := as.integer(floor(start / block) * block + 1)]
    d = file.path(tempdir(), paste0("callscn_", sub("_dir$", "", key)))
    unlink(d, recursive = TRUE)
    invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
    call_cache[[key]] = d
  }
  call_cache[[key]]
}
# call_scn with its warnings collected: list(r, w)
call_w = function(...) {
  w = character()
  r = withCallingHandlers(call_scn(...), warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  list(r = r, w = w)
}
norm_result = function() {
  if (is.null(call_cache$norm)) {
    t0 = Sys.time()
    d = sim_dir("sim_norm_f")
    w = character()
    call_cache$norm = withCallingHandlers(
      call_scn(d, "normal", sex = "female", centromeres = cs_centromeres(sim_norm_f$scn$bins), verbose = FALSE),
      warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
    call_cache$norm_warnings = w
    call_cache$norm_min = as.numeric(difftime(Sys.time(), t0, units = "mins"))
  }
  call_cache$norm
}
# cell_features() of sim_norm_f as call_scn() computes it in norm_result() (normal mode: cell-type depth, the default
# parameters, molecule votes, atoms, windows), for the blocks whose subject is not the feature step; built once and
# handed out as a copy (a run adds data.table indices to the features it is given)
norm_features = function() {
  if (is.null(call_cache$norm_feat))
    call_cache$norm_feat = cell_features(sim_dir("sim_norm_f"), method = "celltype", sex = "female", params = caller_defaults(),
                                         centromeres = cs_centromeres(sim_norm_f$scn$bins), verbose = FALSE)
  copy(call_cache$norm_feat)
}
# sim_norm_blk (block-only phasing) called in normal mode without embedding, with its warnings: list(r, w); the same run
# in two blocks
blk_auto = function() {
  if (is.null(call_cache$blk_auto))
    call_cache$blk_auto = call_w(sim_dir("sim_norm_blk"), "normal", sex = "female", centromeres = cs_centromeres(sim_norm_blk$scn$bins),
                                 embedding = FALSE, verbose = FALSE, keep_scores = FALSE)
  call_cache$blk_auto
}

test_that("caller_params reads caller.yaml (= caller_defaults) and applies overrides", {
  f = system.file("config", "caller.yaml", package = "lasco")
  expect_true(file.exists(f))
  pf = caller_params(f)
  expect_identical(pf[names(caller_defaults())], caller_defaults())
  expect_setequal(names(pf), c(names(caller_defaults()), "normal", "tumour"))
  expect_identical(caller_params(), pf)
  # a file that is given and missing is an error, not the defaults
  expect_error(caller_params(file.path(tempdir(), "no_such_caller.yaml")), "not found")
  expect_error(caller_params(""), "not found")
  for (bad in list(character(), c("a.yaml", "b.yaml"), NA_character_, 1))
    expect_error(caller_params(bad), "`file` must be one path", info = format(bad))
  # the normal: / tumour: blocks are the full caller_normal() argument defaults / clone_defaults()
  expect_identical(pf$tumour, clone_defaults())
  expect_identical(pf$normal, normal_arg_defaults())
  expect_equal(pf$normal$n_draws, 20000)
  # the fallback parser (no yaml package) gives the same parameters
  y = parse_simple_yaml(readLines(f))
  p = caller_defaults()
  for (k in intersect(names(y), names(p))) { v = coerce_param(y[[k]], p[[k]]); if (!is.null(v)) p[[k]] = v }
  expect_equal(p, caller_defaults())
  expect_equal(block_params(y$tumour, clone_defaults(), "tumour"), clone_defaults())
  expect_setequal(names(y), c(names(caller_defaults()), "normal", "tumour"))
  p2 = caller_params(f, overrides = list(null_q = 0.99, shifts = c(loss = -1, gain = 0.6), extra_key = "x"))
  expect_equal(p2$null_q, 0.99)
  expect_equal(p2$shifts, c(loss = -1, gain = 0.6))
  expect_equal(p2$extra_key, "x")
  tf = tempfile(fileext = ".yaml")
  writeLines(c("null_q: 0.995", "n_pool: 10", "shifts:", "  loss: -0.9", "  gain: 0.5", "tabix: \"\"", "bogus: 1"), tf)
  expect_warning(p3 <- caller_params(tf), "bogus")
  expect_equal(p3$null_q, 0.995); expect_equal(p3$n_pool, 10); expect_equal(p3$shifts, c(loss = -0.9, gain = 0.5))
  expect_equal(p3$tabix, caller_defaults()$tabix)
  expect_null(p3$tumour); expect_null(p3$normal)
  # blocks: coerced to the defaults' types, a logical option takes a string (split_pass "disagree"), unknown keys warn
  tf3 = tempfile(fileext = ".yaml")
  writeLines(c("seed: 3", "tumour:", "  split_pass: \"disagree\"", "  em_rounds: 3", "  confirm_null: generic",
               "normal:", "  n_draws: 500", "  pool_loo: false"), tf3)
  p4 = caller_params(tf3)
  expect_equal(p4$seed, 3)
  expect_identical(p4$tumour$split_pass, "disagree")
  expect_identical(p4$tumour$em_rounds, 3)
  expect_identical(p4$tumour$confirm_null, "generic")
  expect_identical(p4$tumour$ref_null, clone_defaults()$ref_null)
  expect_equal(p4$normal$n_draws, 500); expect_false(p4$normal$pool_loo); expect_true(p4$normal$pool_standardize)
  writeLines(c("tumour:", "  nope: 1"), tf3)
  expect_warning(caller_params(tf3), "nope")
  # params.yaml written by write_lasco reads back to the same parameters
  tf2 = tempfile(fileext = ".yaml")
  writeLines(yaml_lines(caller_defaults()), tf2)
  expect_equal(caller_params(tf2), caller_defaults())
})

test_that("the gain gate arguments of caller_normal() round-trip through caller.yaml and params.yaml", {
  pf = caller_params()
  expect_identical(pf$normal$gain_gate, "dl")
  expect_identical(pf$normal$gain_gate_q, 0.95)
  tf = tempfile(fileext = ".yaml")
  writeLines(c("normal:", "  gain_gate: \"z\"", "  gain_gate_q: 0.99"), tf)
  p = caller_params(tf)
  expect_identical(p$normal$gain_gate, "z")
  expect_identical(p$normal$gain_gate_q, 0.99)
  expect_identical(p$normal$gain_min_dl, 0)
  y = parse_simple_yaml(readLines(tf))                          # the fallback parser reads the block the same way
  expect_equal(block_params(y$normal, normal_arg_defaults(), "normal"), p$normal)
  tf2 = tempfile(fileext = ".yaml")                             # params.yaml of a run reads back
  writeLines(yaml_lines(p), tf2)
  expect_equal(caller_params(tf2)$normal, p$normal)
})

test_that("multiplet_table normalises vectors, files and multiplet score tables", {
  expect_equal(multiplet_table(c("a", "b")), data.table(cell = c("a", "b"), prob = 1))
  expect_null(multiplet_table(NULL))
  e0 = data.table(cell = c("a", "b", "c"), clean_singlet = c(TRUE, FALSE, NA))
  expect_equal(multiplet_table(e0)$prob, c(0, 1, 0))
  expect_equal(multiplet_table(data.table(cell = "a", prob = 0.3))$prob, 0.3)
  tf = tempfile(); writeLines(c("x", "y"), tf)
  expect_equal(multiplet_table(tf)$cell, c("x", "y"))
})

test_that("call_scn runs end to end on sim_norm_f (normal mode) in under 2 minutes", {
  res = norm_result()
  expect_s3_class(res, "lasco")
  expect_equal(res$mode, "normal")
  expect_lt(call_cache$norm_min, 2)
  expect_equal(nrow(res$cells), nrow(res$feature_info$cells))
  expect_true(all(c("cell", "qc", "stratum", "fold", "null_cell", "n_calls") %in% names(res$cells)))
  check_calls(res$calls); check_thresholds(res$thresholds)
  expect_true(all(c("cell", "pool") %in% res$calls$level))
  expect_true(any(res$pools$kind == "knn"))                         # chromatin embedding -> kNN pools
  expect_equal(nrow(res$embedding), nrow(res$cells))
  # truth: every reportable chr8 gain / chr1p loss / chr21 gain call is on a carrier, and most carriers are found
  tr = sim_norm_f$truth
  cells = sim_norm_f$scn$cells$cell
  car = lapply(tr$carriers, function(n) unique(cells[tr$nuclei$cell[n]]))
  mult = tr$cells[multiplet == TRUE, cell]
  cl = res$calls[level == "cell" & called & reportable]
  for (k in list(list("chr1p", "loss", 1), list("chr8", "gain", 2), list("chr21", "gain", 4))) {
    got = unique(cl[region == k[[1]] & state == k[[2]], cell])
    expect_true(all(got %in% car[[k[[3]]]]), info = k[[1]])
    # chr21: recall over the singlet carriers (in a multiplet barcode one of two or three nuclei carries the event)
    rc = if (k[[1]] == "chr21") setdiff(car[[k[[3]]]], mult) else car[[k[[3]]]]
    expect_gte(length(intersect(got, rc)) / length(rc), 0.7)
  }
  # null false calls: rates per class x stratum + "all", per-cell false events
  expect_true(all(c("class", "stratum", "n_null", "n_called", "per_1000") %in% names(res$false_calls)))
  expect_true("all" %in% res$false_calls$stratum)
  expect_equal(res$false_events$state, c("any", "loss", "gain", "cnloh"))
  expect_true(any(grepl("^call_scn normal", res$notes)))
  expect_true("centromeres: table" %in% res$notes)                       # a centromere table was given to the feature step
  # false-event accounting (event_fdr): p / q on the tested cell rows, null_cell / q on the events, expected false
  expect_true(all(c("p", "q", "null_borrowed") %in% names(res$calls)))
  expect_true(all(is.na(res$calls[level == "pool", q])))
  expect_true(all(c("null_cell", "p", "q", "null_borrowed") %in% names(res$events)))
  ce = res$events[level == "cell"]
  expect_false(anyNA(ce$q))
  expect_equal(ce$null_cell, ce$cell %in% res$cells[null_cell == TRUE, cell])
  expect_true(all(ce[chrom == "chrX", null_borrowed]))
  expect_true(all(c("class", "state", "chrom_group", "expected_false_calls", "expected_false_events") %in% names(res$expected_false)))
  expect_equal(sum(res$expected_false$n_events), nrow(ce))
  expect_null(res$null_check)
})

test_that("write_lasco writes every file, read_lasco round-trips, lasco_summary has the headline rows", {
  res = norm_result()
  out = file.path(tempdir(), "callscn_out")
  unlink(out, recursive = TRUE)
  files = write_lasco(res, out, write_scores = TRUE)
  want = c("cells.tsv", "calls.tsv", "pooled_calls.tsv", "events.tsv", "thresholds.tsv", "null_fit.tsv", "false_calls.tsv",
           "false_events.tsv", "expected_false.tsv", "regions.tsv", "summary.tsv", "result.rds", "params.yaml", "NOTES.md", "scores.tsv.gz")
  expect_true(all(file.exists(file.path(out, want))))
  expect_setequal(names(files), want)
  ct = fread(file.path(out, "cells.tsv"))
  expect_equal(names(ct)[1:6], c("cell", "qc", "stratum", "fold", "null_cell", "n_calls"))
  expect_equal(nrow(ct), nrow(res$cells))
  calls = fread(file.path(out, "calls.tsv"))
  expect_true(all(calls$called) && all(calls$level == "cell"))
  expect_equal(nrow(calls), res$calls[level == "cell" & called == TRUE, .N])
  expect_equal(nrow(fread(file.path(out, "pooled_calls.tsv"))), res$calls[level == "pool" & called == TRUE, .N])
  nf = fread(file.path(out, "null_fit.tsv"))
  expect_true(all(c("depth_t", "allelic_rho") %in% nf$kind))
  expect_equal(nf[kind == "allelic_rho", rho], res$null_fit$rho)
  expect_equal(caller_params(file.path(out, "params.yaml")), res$params)
  # params records the caller_normal() arguments of the run (defaults filled in)
  expect_equal(res$params$normal$n_draws, 20000)
  expect_true(res$params$normal$pool_loo)
  expect_setequal(names(res$params$normal), names(normal_arg_defaults()))
  expect_true(any(grepl("## Summary", readLines(file.path(out, "NOTES.md")))))
  back = read_lasco(out)
  expect_s3_class(back, "lasco")
  expect_equal(back$calls, res$calls)
  expect_equal(back$cells, res$cells)
  expect_equal(back$thresholds, res$thresholds)
  expect_equal(back$events, res$events)
  expect_null(back$scores); expect_null(back$features)
  expect_equal(read_lasco(file.path(out, "result.rds"))$mode, "normal")
  expect_error(read_lasco(tempfile()), "no result.rds")
  # a result.rds written under an earlier package name (class "scphasedcn": releases 0.1.0 and 0.1.1; "scncall": the
  # builds before 0.1.0) reads back as lasco, prints and writes
  f_old = tempfile(fileext = ".rds")
  for (cls in c("scphasedcn", "scncall")) {
    old = readRDS(file.path(out, "result.rds")); class(old) = cls
    saveRDS(old, f_old)
    back_old = read_lasco(f_old)
    expect_s3_class(back_old, "lasco")
    expect_false(inherits(back_old, cls))
    expect_equal(back_old$calls, res$calls)
    expect_output(print(back_old), "<lasco> mode: normal")
    out_old = file.path(tempdir(), paste0("callscn_out_legacy_", cls))
    unlink(out_old, recursive = TRUE)
    write_lasco(old, out_old)                         # write_lasco() relabels an old object too
    expect_s3_class(readRDS(file.path(out_old, "result.rds")), "lasco")
    expect_equal(read_lasco(out_old)$calls, res$calls)
  }
  saveRDS(list(a = 1), f_old)
  expect_error(read_lasco(f_old), "not a lasco object")

  sm = lasco_summary(res)
  expect_equal(names(sm), c("section", "item", "value", "n", "note"))
  expect_true(all(c("cells", "calls", "false_calls", "false_events", "events") %in% sm$section))
  expect_equal(sm[item == "cells", value], nrow(res$cells))
  expect_equal(sm[item == "null_cells", value], sum(res$cells$null_cell))
  expect_equal(sm[item == "pooled_calls", value], res$calls[level == "pool", sum(called)])
  expect_equal(sm[section == "calls", sum(value)], res$calls[called == TRUE, .N])
  expect_equal(sm[item == "arm_calls_per_null_cell|any", value], res$false_events[state == "any", arm_calls_per_cell])
  expect_true(all(c("pooled_calls|type", "pooled_calls|knn") %in% sm$item))
  # the false-event headline rows
  expect_true(all(c("cell_events_in_null_cells", "expected_false_cell_events", "expected_false_cell_event_fraction",
                    "cell_events_q_below_0.05", "empirical_p_floor") %in% sm[section == "events", item]))
  expect_equal(sm[item == "expected_false_cell_events", value], sum(res$expected_false$expected_false_events))
  expect_equal(sm[item == "cell_events_in_null_cells", value], res$events[level == "cell", sum(null_cell)])
  # the q count is of events at a row-level q, and its note says so
  expect_equal(sm[item == "cell_events_q_below_0.05", value], res$events[level == "cell", sum(q < 0.05, na.rm = TRUE)])
  expect_match(sm[item == "cell_events_q_below_0.05", note], "descriptive only: not a false discovery rate and not a filter", fixed = TRUE)
  expect_equal(sm[item == "expected_false_reportable_cell_calls", section], "calls")
  ef = fread(file.path(out, "expected_false.tsv"))
  expect_equal(nrow(ef), nrow(res$expected_false))
  expect_true(all(c("null_cell", "q") %in% names(fread(file.path(out, "events.tsv")))))
  expect_false(file.exists(file.path(out, "null_selection_check.tsv")))
})

test_that("read_lasco: data.tables kept as attributes are restored too", {
  inner = data.table(z = 1:2)
  obj = structure(list(null_check = data.table(y = 1:3), notes = structure(list(n = 1), tab = data.table(w = 1))),
                  class = "lasco")
  setattr(obj$null_check, "halves", inner)
  out = file.path(tempdir(), "callscn_out_selfref_attr")
  dir.create(out, showWarnings = FALSE)
  saveRDS(obj, file.path(out, "result.rds"))
  back = read_lasco(out)
  expect_s3_class(back, "lasco")
  expect_identical(names(back), names(obj))
  add_col = function(d) d[, tmp_selfref := 1L]
  for (d in list(back$null_check, attr(back$null_check, "halves"), attr(back$notes, "tab"))) {
    expect_gt(truelength(d), 0)
    add_col(d)
    expect_true("tmp_selfref" %in% names(d))
  }
  expect_true(identical(attr(read_lasco(out)$null_check, "halves"), inner))
})

test_that("read_lasco: the data.tables read back are identical to the written ones and take := by reference", {
  res = norm_result()
  out = file.path(tempdir(), "callscn_out_selfref")
  unlink(out, recursive = TRUE)
  write_lasco(res, out)
  back = read_lasco(out)
  # identical(), not expect_identical(): waldo does not compare the .internal.selfref attribute
  expect_true(identical(back$calls, res$calls))
  add_col = function(d) d[, tmp_selfref := 1L]
  dt_paths = function(x, path = character()) {
    if (is.data.table(x)) return(list(path))
    if (!is.list(x) || is.data.frame(x)) return(list())
    do.call(c, lapply(names(x), function(n) dt_paths(x[[n]], c(path, n))))
  }
  paths = dt_paths(unclass(back))
  expect_true(all(c("cells", "calls", "events", "thresholds", "regions") %in% vapply(paths, `[`, "", 1)))
  expect_true(any(lengths(paths) > 1))
  for (p in paths) {
    lab = paste(p, collapse = "$")
    d = back[[p]]
    expect_true(identical(d, res[[p]]), label = lab)
    expect_true(truelength(d) > 0, label = lab)
    expect_no_warning(add_col(d))
    expect_true("tmp_selfref" %in% names(d), label = lab)
  }
})

test_that("call_scn takes precomputed features, explicit null cells and multiplets", {
  res = norm_result()
  fe = list(long = copy(res$features), regions = res$regions, cells = res$feature_info$cells, use = res$feature_info$use,
            phasing = res$feature_info$phasing, notes = character())
  nulls = res$cells[null_cell == TRUE, cell][1:120]
  mult = res$cells$cell[1:5]
  r2 = call_scn(sim_dir("sim_norm_f"), "normal", features = fe, null_cells = nulls, multiplets = mult, embedding = FALSE,
                verbose = FALSE, keep_scores = FALSE)
  expect_setequal(r2$cells[null_cell == TRUE, cell], setdiff(nulls, mult))
  expect_true(all(r2$cells[cell %in% mult, multiplet]))
  expect_null(r2$scores)
  expect_false(any(r2$pools$kind == "knn"))
  expect_false(any(r2$pools$cell %in% mult))
  # normal mode: `groups` is ignored with a warning; caller_args override the params' normal: block and are recorded
  prm = caller_defaults(); prm$normal = utils::modifyList(normal_arg_defaults(), list(n_draws = 3000, pool_loo = FALSE))
  expect_warning(r3 <- call_scn(sim_dir("sim_norm_f"), "normal", features = fe, null_cells = nulls, embedding = FALSE, groups = "x",
                                params = prm, caller_args = list(n_draws = 2000), verbose = FALSE, keep_scores = FALSE),
                 "tumour mode only")
  expect_equal(r3$params$normal$n_draws, 2000)
  expect_false(r3$params$normal$pool_loo)
  expect_true(any(grepl("called on s_comb", r3$notes)))
  expect_null(r3$params$tumour)
})

test_that("call_scn records the centromere table of its feature step as an absolute path, also under an abbreviated name", {
  # the feature step (with the arguments of cell_features()) returns the features of the default run, recording the
  # table it was given as cell_features() does: only the run note is under test
  fe = norm_features()
  mock = cell_features
  body(mock) = quote({ f = copy(fe); f$centromeres = normalizePath(centromeres, mustWork = FALSE); f })
  environment(mock) = environment()
  local_mocked_bindings(cell_features = mock)
  cen = file.path(tempdir(), "callscn_cen_abbrev.tsv")
  fwrite(cs_centromeres(sim_norm_f$scn$bins), cen, sep = "\t")
  owd = setwd(tempdir())
  r = tryCatch(call_scn(sim_dir("sim_norm_f"), "normal", sex = "female", embedding = FALSE, keep_scores = FALSE, verbose = FALSE,
                        cen = basename(cen)), finally = setwd(owd))
  expect_true(paste0("centromeres: ", normalizePath(cen)) %in% r$notes, info = paste(r$notes, collapse = "\n"))
})

test_that("call_scn records the centromere table of precomputed features and the absolute path of their .rds", {
  # features built on a table given as a path, read from an .rds given as a relative path
  cen = file.path(tempdir(), "callscn_cen_pre.tsv")
  fe = norm_features()
  fe$centromeres = normalizePath(cen, mustWork = FALSE)
  frds = file.path(tempdir(), "callscn_pre_features.rds")
  saveRDS(fe, frds)
  owd = setwd(tempdir())
  r = tryCatch(call_scn(sim_dir("sim_norm_f"), "normal", features = basename(frds), embedding = FALSE, keep_scores = FALSE, verbose = FALSE),
               finally = setwd(owd))
  expect_true(paste0("features: ", normalizePath(frds)) %in% r$notes, info = paste(r$notes, collapse = "\n"))
  expect_identical(r$feature_info$path, normalizePath(frds))
  # the stamp of the file read (size, modification time in UTC to the second), the note after the `features:` one
  fi = file.info(frds)
  stamp = sprintf("%.0f bytes, modified %s", fi$size, format(fi$mtime, "%F %T", tz = "UTC"))
  expect_identical(r$notes[grep("^features: ", r$notes) + 1L], paste0("features_file: ", stamp))
  expect_identical(r$feature_info$file, stamp)
  # the note of the features' table, in the place of the note of a computed feature step (after the multiplets)
  k = grep("^centromeres: ", r$notes)
  expect_identical(r$notes[k], paste0("centromeres: ", fe$centromeres))
  expect_identical(k, grep("^multiplets: ", r$notes) + 1L)
  expect_true(paste0("centromeres: ", fe$centromeres) %in% r$run$inputs)
  # features built on a table given in R
  r2 = call_scn(sim_dir("sim_norm_f"), "normal", features = norm_features(), embedding = FALSE, keep_scores = FALSE, verbose = FALSE)
  expect_true("centromeres: table" %in% r2$notes, info = paste(r2$notes, collapse = "\n"))
  # a features object: no file, so no stamp
  expect_true("features: computed" %in% r2$notes)
  expect_false(any(grepl("^features_file:", r2$notes)))
  expect_null(r2$feature_info$file)
})

test_that("call_scn with mask_f0 runs the bias mask pass and records it; depth is untouched", {
  res = norm_result()
  expect_null(res$null_fit$allelic_mask)                                  # default: no mask pass
  # the features of the default run (the mask pass starts from them; their parameters do not depend on the mask keys)
  # (features that do not record their centromere table, as those built before cell_features() recorded it, and a
  # centromere table given with them, which is not used: a warning, and no centromeres run note)
  fe0 = norm_features()
  fe0$centromeres = NULL
  expect_warning(r <- call_scn(sim_dir("sim_norm_f"), "normal", features = fe0, verbose = FALSE,
                               params = modifyList(caller_defaults(), list(mask_f0 = TRUE)),
                               centromeres = cs_centromeres(sim_norm_f$scn$bins)),
                 "these inputs of the feature step are not used: centromeres (...)", fixed = TRUE)
  expect_false(any(grepl("^centromeres:", r$notes)))
  am = r$null_fit$allelic_mask
  expect_true(all(c("f0", "d0", "z_f0", "masked_rho", "masked_f0") %in% names(am)))
  expect_identical(am$masked, am$masked_f0)                               # mask_allelic off: the bias rule alone
  expect_true(all(am$chrom %in% AUTOSOMES_CALLER))
  expect_true(any(grepl("allelic mask: .*bias rule .*: \\d+", r$notes)))
  # sim_norm_f has no shared allelic bias: nothing is masked at the default thresholds and the calls are those of
  # the default run
  expect_equal(sum(am$masked), 0)
  expect_identical(r$features$z, res$features$z)
  expect_identical(r$calls, res$calls)
  # both rules on, the bias rule forced to fire (thresholds below the simulation's noise): the union is masked,
  # the run notes give the count per rule, the allele votes of the masked tiles are gone, depth is untouched and
  # the truth checks of the default run still hold
  prm = modifyList(caller_defaults(), list(mask_allelic = TRUE, mask_f0 = TRUE, mask_f0_mad = 1.5, mask_f0_min = 0.005))
  r2 = call_scn(sim_dir("sim_norm_f"), "normal", features = norm_features(), verbose = FALSE, params = prm)
  am2 = r2$null_fit$allelic_mask
  expect_gt(sum(am2$masked_f0), 0)
  expect_identical(am2$masked, am2$masked_rho | am2$masked_f0)
  nt = regmatches(r2$notes, regexpr("overdispersion rule [^;]*: \\d+; bias rule [^;]*: \\d+", r2$notes))
  expect_length(nt, 1)
  expect_equal(as.integer(regmatches(nt, gregexpr("\\d+(?=$|;)", nt, perl = TRUE))[[1]]), c(sum(am2$masked_rho), sum(am2$masked_f0)))
  mt = am2[masked == TRUE, tile]
  expect_true(all(r2$features[region %in% mt, n_hap] == 0))
  expect_gt(res$features[region %in% mt, sum(n_hap)], 0)
  expect_identical(r2$features$z, res$features$z)
  tr = sim_norm_f$truth
  cells = sim_norm_f$scn$cells$cell
  car = lapply(tr$carriers, function(n) unique(cells[tr$nuclei$cell[n]]))
  mult = tr$cells[multiplet == TRUE, cell]
  cl = r2$calls[level == "cell" & called & reportable]
  for (k in list(list("chr1p", "loss", 1), list("chr8", "gain", 2), list("chr21", "gain", 4))) {
    got = unique(cl[region == k[[1]] & state == k[[2]], cell])
    expect_true(all(got %in% car[[k[[3]]]]), info = k[[1]])
    rc = if (k[[1]] == "chr21") setdiff(car[[k[[3]]]], mult) else car[[k[[3]]]]     # chr21: singlet carriers, as above
    expect_gte(length(intersect(got, rc)) / length(rc), 0.7)
  }
  # the reportable cell calls on chromosomes without a masked tile are those of the default run (here 5 tiles of
  # chr1, chr2 and chr22 are masked; the 56 calls elsewhere are unchanged)
  key = function(x) x[level == "cell" & called & reportable & !chrom %in% am2[masked == TRUE, chrom], paste(cell, region, state)]
  expect_gt(length(key(res$calls)), 0)
  expect_setequal(key(r2$calls), key(res$calls))
})

test_that("call_scn does not apply the bias rule (mask_f0) under mirrored orientation: noted, warned, results unchanged", {
  cen = cs_centromeres(sim_norm_f$scn$bins)
  f = suppressWarnings(cell_features(sim_dir("sim_norm_f"), sex = "female", centromeres = cen, phasing = "mirrored"))
  expect_identical(features_orientation(f), "mirrored")
  # thresholds at zero: under mirrored orientation about half the tiles would be bias outliers if the rule ran
  prm = modifyList(caller_defaults(), list(mask_f0 = TRUE, mask_f0_mad = 0, mask_f0_min = 0))
  # every normal-mode run on mirrored features also warns that this orientation is a diagnostic; collect the warnings
  run = function(p) call_w(sim_dir("sim_norm_f"), "normal", features = f, params = p, embedding = FALSE, verbose = FALSE)
  x1 = run(prm); r1 = x1$r
  expect_length(grep("mask_f0.*mirrored", x1$w), 1L)
  x0 = run(caller_defaults()); r0 = x0$r
  expect_false(any(grepl("mask_f0", x0$w)))
  expect_null(r1$null_fit$allelic_mask)                                   # no tile masked, no mask pass
  expect_equal(sum(grepl("bias rule \\(mask_f0\\) not applied: under mirrored orientation", r1$notes)), 1)
  expect_false(any(grepl("mask_f0", r0$notes)))
  for (k in c("features", "scores", "thresholds", "calls", "events", "pools", "null_fit", "false_calls", "false_events"))
    expect_identical(r1[[k]], r0[[k]], info = k)
  # the overdispersion rule still runs under mirrored orientation; the bias rule is not part of it
  x2 = run(modifyList(prm, list(mask_allelic = TRUE))); r2 = x2$r
  expect_equal(sum(grepl("mask_f0", x2$w)), 1)                             # warned once
  expect_identical(r2$null_fit$allelic_mask$masked, r2$null_fit$allelic_mask$masked_rho)
  # the orientation of a features object without `phasing`: from its long table
  expect_identical(features_orientation(list(long = f$long)), "mirrored")
  l2 = copy(f$long)[allelic_ok %in% TRUE, orient := "pseudobulk"]
  expect_true(is.na(features_orientation(list(long = l2))))
})

test_that("call_scn with both allelic masks on a run without any allele votes: nothing masked, depth-only with one warning", {
  # an unphased extraction: no molecule vote and nA = nB = n_hap = 0 on every row; caller_normal warns and runs
  # depth-only, and the mask pass (mask_allelic, mask_f0) has no tile to assess
  f = norm_features()
  f$long[, `:=`(nA = 0, nB = 0, n_hap = 0)]
  if ("f" %in% names(f$long)) f$long[, f := NA_real_]
  f$votes = f$votes[0]
  run = function(p) {
    ws = character()
    r = withCallingHandlers(call_scn(sim_dir("sim_norm_f"), "normal", features = f, params = p, embedding = FALSE, verbose = FALSE),
                            warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
    list(r = r, ws = ws)
  }
  x = run(modifyList(caller_defaults(), list(mask_allelic = TRUE, mask_f0 = TRUE)))
  x0 = run(caller_defaults())
  expect_length(grep("no allele votes", x$ws), 1)
  expect_false(any(grepl("mask", x$ws)))
  am = x$r$null_fit$allelic_mask
  expect_gt(nrow(am), 0)
  expect_false(any(am$assessed))
  expect_false(any(am$masked))
  expect_true(any(grepl("allelic mask: 0 of 0 assessed 5 Mb tiles masked", x$r$notes)))
  expect_true(any(grepl("no allele votes", x$r$notes)))
  expect_gt(nrow(x$r$calls), 0)
  expect_identical(x$r$calls, x0$r$calls)
})

test_that("call_scn(null_check = TRUE) adds the selection check and changes no call, event, threshold or cell", {
  res = norm_result()
  fe = list(long = copy(res$features), regions = res$regions, cells = res$feature_info$cells, use = res$feature_info$use,
            phasing = res$feature_info$phasing, notes = character())
  nulls = res$cells[null_cell == TRUE, cell]
  ra = call_scn(sim_dir("sim_norm_f"), "normal", features = fe, null_cells = nulls, embedding = FALSE, verbose = FALSE)
  # no warning: a class without null rows on one half has no threshold in that half's pass by design
  expect_no_warning({
    rb = call_scn(sim_dir("sim_norm_f"), "normal", features = fe, null_cells = nulls, embedding = FALSE, verbose = FALSE,
                  null_check = TRUE)
  })
  for (k in c("calls", "events", "thresholds", "cells", "expected_false", "false_calls")) expect_equal(rb[[k]], ra[[k]], info = k)
  nc = rb$null_check
  expect_true(all(c("class", "stratum", "per_1000", "lo_per_1000", "hi_per_1000", "insample_per_1000", "cv_per_1000") %in% names(nc)))
  expect_equal(nrow(attr(nc, "halves")), 2)
  expect_equal(nc[class == "arm" & stratum == "all", cv_per_1000], rb$false_calls[class == "arm" & stratum == "all", per_1000])
  expect_true(any(grepl("^null selection check", rb$notes)))
  # the pre-existing columns equal a plain caller_normal() run on the same inputs (event_fdr only adds columns)
  long = copy(fe$long)[, null_cell := cell %in% nulls]
  direct = caller_normal(long, params = caller_defaults(), regions = fe$regions, null_cells = "features")
  expect_equal(rb$calls[, names(direct$calls), with = FALSE], direct$calls)
  expect_equal(rb$events[, names(direct$events), with = FALSE], direct$events)
  expect_equal(rb$thresholds, direct$thresholds)
  expect_equal(rb$cells[, names(direct$cells), with = FALSE], direct$cells)
  out = file.path(tempdir(), "callscn_nullcheck")
  unlink(out, recursive = TRUE)
  write_lasco(rb, out)
  expect_equal(nrow(fread(file.path(out, "null_selection_check.tsv"))), nrow(nc))
  sm = lasco_summary(rb)
  expect_true(all(paste0(nc[stratum == "all", class], "|per_1000") %in% sm[section == "null_check", item]))
})

test_that("normal mode warns on block-only phasing (loo orientation), not on chromosome-wide phasing", {
  # sim_norm_f: one phase set per chromosome -> chromosome orientation, no warning, no run note
  res = norm_result()
  expect_equal(unname(res$feature_info$phasing), c("chromosome", "chromosome"))
  expect_false(any(grepl("block phasing", call_cache$norm_warnings)))
  expect_false(any(grepl("block phasing", res$notes)))
  pc0 = res$feature_info$phasing_chrom
  expect_s3_class(pc0, "data.table")
  expect_setequal(pc0$chrom, unique(sim_norm_f$scn$bins$chrom))
  expect_equal(unique(pc0$regime), "chromosome")
  expect_false(any(grepl("while the run's regime", res$notes, fixed = TRUE)))
  # sim_norm_blk: unoriented 200 kb blocks -> loo orientation -> one warning and a run note that reaches NOTES.md
  s = sim_norm_blk
  d = sim_dir("sim_norm_blk")
  x = blk_auto()
  r = x$r
  w = x$w
  hit = grepl("normal mode on block phasing", w)
  expect_equal(sum(hit), 1L)
  expect_match(w[hit], "lasco-inputs", fixed = TRUE)
  expect_match(w[hit], "lasco hybrid-phase", fixed = TRUE)
  expect_equal(unname(r$feature_info$phasing), c("block", "loo"))
  pc = r$feature_info$phasing_chrom
  expect_s3_class(pc, "data.table")
  expect_equal(anyDuplicated(pc$chrom), 0L)
  expect_setequal(pc$chrom, unique(s$scn$bins$chrom))
  expect_true(all(pc$n_votes > 0))
  expect_equal(unique(pc$regime), "block")
  expect_true(any(grepl("phasing per chromosome", r$feature_info$notes)))
  expect_equal(sum(grepl("normal mode on block phasing", r$notes)), 1L)
  out = file.path(tempdir(), "callscn_blk")
  unlink(out, recursive = TRUE)
  write_lasco(r, out)
  expect_true(any(grepl("normal mode on block phasing", readLines(file.path(out, "NOTES.md")))))
  expect_equal(read_lasco(out)$feature_info$phasing_chrom, pc)
  # the note follows the features' phasing record: precomputed block features warn too, tumour mode never
  expect_null(phasing_run_note(c(detected = "block", orientation = "loo"), "tumour"))
  expect_null(phasing_run_note(c(detected = "chromosome", orientation = "chromosome"), "normal"))
  expect_null(phasing_run_note(c(detected = "block", orientation = "mirrored"), "normal"))
  expect_null(phasing_run_note(NULL, "normal"))
  expect_type(phasing_run_note(c(detected = "block", orientation = "block"), "normal"), "character")
  # `phasing` is checked up front
  expect_error(call_scn(d, "normal", phasing = "bogus"), "should be one of")
})

test_that("chromosomes left in blocks under chromosome-scale phasing reach the run notes and NOTES.md", {
  s = sim_norm_f
  x = call_w(rephased_dir("sim_norm_f", "chr22", block = 2e5), "normal", sex = "female", centromeres = cs_centromeres(s$scn$bins),
             embedding = FALSE, verbose = FALSE, keep_scores = FALSE)
  call_cache$mixed = x
  r = x$r
  expect_equal(unname(r$feature_info$phasing), c("chromosome", "chromosome"))
  pc = r$feature_info$phasing_chrom
  expect_equal(pc[regime == "block", chrom], "chr22")
  expect_setequal(pc[regime == "chromosome", chrom], setdiff(unique(s$scn$bins$chrom), "chr22"))
  msg = "chr22 phased in blocks while the run's regime is chromosome"
  expect_equal(sum(grepl(msg, r$notes, fixed = TRUE)), 1L)
  # the note says what chromosome orientation does to the blocks (summed unoriented); not under loo
  expect_match(r$notes[grepl(msg, r$notes, fixed = TRUE)], "attenuates or cancels their allele signal", fixed = TRUE)
  pcb = data.table(chrom = c("chr1", "chr2"), n_votes = c(100, 80), n_ps = c(1L, 40L), k = c(1L, 30L),
                   regime = c("chromosome", "block"))
  expect_false(grepl("attenuates", phasing_mixed_note(pcb, "block", "loo"), fixed = TRUE))
  expect_match(phasing_mixed_note(pcb, "block", "loo"), "chr1 phased chromosome-wide", fixed = TRUE)
  out = file.path(tempdir(), "callscn_mixed")
  unlink(out, recursive = TRUE)
  write_lasco(r, out)
  expect_equal(sum(grepl(msg, readLines(file.path(out, "NOTES.md")), fixed = TRUE)), 1L)
})

test_that("chromosome orientation on block phasing and mirrored orientation in normal mode warn", {
  s = sim_norm_blk
  d = sim_dir("sim_norm_blk")
  run = function(ph) call_w(d, "normal", sex = "female", centromeres = cs_centromeres(s$scn$bins), embedding = FALSE,
                            verbose = FALSE, keep_scores = FALSE, phasing = ph)
  forced = 'phasing = "chromosome" on block phasing'
  mirr = 'normal mode with phasing = "mirrored"'
  # `chromosome` forced on unoriented blocks: one warning, one run note in NOTES.md
  x = run("chromosome")
  expect_equal(unname(x$r$feature_info$phasing), c("block", "chromosome"))
  hit = grepl(forced, x$w, fixed = TRUE)
  expect_equal(sum(hit), 1L)
  expect_match(x$w[hit], "carries no signal", fixed = TRUE)
  expect_false(any(grepl(mirr, x$w, fixed = TRUE)))
  out = file.path(tempdir(), "callscn_forced")
  unlink(out, recursive = TRUE)
  write_lasco(x$r, out)
  expect_equal(sum(grepl(forced, readLines(file.path(out, "NOTES.md")), fixed = TRUE)), 1L)
  # `mirrored`: one warning, one run note
  y = run("mirrored")
  hit = grepl(mirr, y$w, fixed = TRUE)
  expect_equal(sum(hit), 1L)
  expect_match(y$w[hit], "not calibrated for calling", fixed = TRUE)
  expect_false(any(grepl(forced, y$w, fixed = TRUE)))
  expect_equal(sum(grepl(mirr, y$r$notes, fixed = TRUE)), 1L)
  # valid cases are silent: auto on chromosome-wide phasing (sim_norm_f) and on blocks (loo note only), chromosome
  # requested on chromosome-wide phasing
  res = norm_result()
  expect_false(any(grepl(paste0(forced, "|", mirr), call_cache$norm_warnings)))
  z = blk_auto()                                                        # = run("auto")
  expect_false(any(grepl(forced, z$w, fixed = TRUE) | grepl(mirr, z$w, fixed = TRUE)))
  expect_length(phasing_orientation_notes(res$feature_info$phasing, res$feature_info$phasing_chrom, "normal", "chromosome"), 0L)
  # one chromosome in blocks: `chromosome` requested names it, `auto` does not warn
  pc = data.table(chrom = c("chr1", "chr2", "chrX"), n_votes = c(100, 80, 40), n_ps = c(1L, 2L, 30L), k = c(1L, 1L, 20L),
                  regime = c("chromosome", "chromosome", "block"))
  ph = c(detected = "chromosome", orientation = "chromosome")
  n1 = phasing_orientation_notes(ph, pc, "normal", "chromosome")
  expect_length(n1, 1L)
  expect_match(n1, paste0(forced, " (chrX)"), fixed = TRUE)
  expect_length(phasing_orientation_notes(ph, pc, "normal", "auto"), 0L)
  expect_length(phasing_orientation_notes(ph, pc[regime == "chromosome"], "normal", "chromosome"), 0L)
  # tumour mode: the forced warning applies, mirrored is not flagged
  expect_length(phasing_orientation_notes(c(detected = "block", orientation = "chromosome"), NULL, "tumour", "chromosome"), 1L)
  expect_length(phasing_orientation_notes(c(detected = "block", orientation = "mirrored"), NULL, "tumour", "mirrored"), 0L)
})

test_that("scn_embedding is reproducible (seeded truncated SVD) and named by cell", {
  res = norm_result()
  d = sim_dir("sim_norm_f")
  e1 = scn_embedding(d, res$cells$cell, res$feature_info$use)
  expect_equal(rownames(e1), res$cells$cell)
  expect_identical(e1, scn_embedding(d, res$cells$cell, res$feature_info$use))
  expect_identical(e1, res$embedding)
})

test_that("tumour mode dispatches to the tumour mode", {
  d = sim_dir("sim_tum2")
  s = sim_tum2
  cm = data.table(cell = s$scn$cells$cell, group = s$scn$cells$cell_type)
  # multiplet scores between 0.5 and the tumour mode's multiplet_prob (0.9) are not flagged: the cells are used as singlets
  mult = data.table(cell = cm$cell[1:4], prob = c(0.6, 0.85, 0.95, 1))
  # no flagged null cells: the input null is fitted on the cells without a call on the null rows, with a warning
  x = call_w(d, "tumour", cell_meta = cm, cells = cm$cell, sex = "male", groups = "group", verbose = FALSE,
             centromeres = cs_centromeres(s$scn$bins), multiplets = mult)
  res = x$r
  expect_length(grep("without flagged null cells", x$w, fixed = TRUE), 1L)
  expect_false(any(grepl("chromosome-scale phasing", x$w, fixed = TRUE)))
  expect_false(any(grepl("chromosome-scale phasing", res$notes, fixed = TRUE)))
  expect_s3_class(res, "lasco")
  expect_equal(res$mode, "tumour")
  expect_true(all(c("clone", "posterior") %in% names(res$cells)))
  expect_identical(res$cells[match(mult$cell, cell), multiplet], c(FALSE, FALSE, TRUE, TRUE))
  asg = as.data.table(res$assignments)
  expect_identical(res$cells[match(asg$cell, cell), multiplet], asg$multiplet)
  # the tumour options of the run are kept in params (call_scn no longer replaces the caller's record)
  expect_identical(res$params$tumour, clone_defaults())
  expect_null(res$params$normal)
  out = file.path(tempdir(), "callscn_tum")
  write_lasco(res, out)
  expect_true(all(file.exists(file.path(out, c("clones.tsv", "assignments.tsv", "clone_segments.tsv", "clone_profiles.tsv.gz",
                                               "reference_pool.txt", "cells.tsv", "calls.tsv", "result.rds")))))
  expect_equal(caller_params(file.path(out, "params.yaml")), res$params)
})

# ---- tumour input null: flagged null cells, else cells without a call on the null rows, else all cells ---------------
# sim_tum2 features as call_scn computes them in tumour mode (model depth, groups = the cell types); no cell flagged.
tum2_features = function() {
  if (is.null(call_cache$tum2_feat)) {
    s = sim_tum2
    cm = data.table(cell = s$scn$cells$cell, group = s$scn$cells$cell_type)
    call_cache$tum2_feat = suppressMessages(cell_features(sim_dir("sim_tum2"), cells = cm$cell, cell_meta = cm, method = "model",
                                                          sex = "male", phasing = "auto", groups = setNames(cm$group, cm$cell),
                                                          centromeres = cs_centromeres(s$scn$bins), verbose = FALSE))
  }
  call_cache$tum2_feat
}
tum2_normal_cells = function() sim_tum2$scn$cells$cell[sim_tum2$scn$cells$cell_type == "normal" & !sim_tum2$truth$cells$multiplet]
# the input null of call_scn before tumour_null_fit(): null rows of the flagged cells if any, else of all cells
old_tumour_null = function(long) {
  nr = !is.na(long$null_region) & long$null_region & !is.na(long$eligible) & long$eligible
  if (any(long$null_cell %in% TRUE)) nr = nr & long$null_cell %in% TRUE
  tpar = complete_tpar(long, fit_depth_null(long[nr]))
  arm = nr & long$class == "arm" & long$n_hap > 0
  list(tpar = tpar, rho = fit_allelic_null(long$nA[arm %in% TRUE], long$n_hap[arm %in% TRUE]))
}

test_that("tumour_null_fit: without flagged cells the null comes from the cells without a call on the null rows, not from all cells", {
  long = tum2_features()$long
  expect_false(any(long$null_cell %in% TRUE))
  nn = tum2_normal_cells()
  ref = old_tumour_null(copy(long)[, null_cell := cell %in% nn])        # the reference: the true normal cells
  all = old_tumour_null(long)                                           # the old fit without flagged cells (all cells)
  nf = tumour_null_fit(long)
  expect_identical(nf$source, "selected")
  expect_gte(mean(nf$null_cells %in% nn), 0.9)
  expect_gte(mean(nn %in% nf$null_cells), 0.8)
  # rho within a factor 3 of the normal-cell rho; the all-cell rho (the tumour's LOH and gains on the null rows) is
  # more than 100 times larger
  expect_lt(abs(log(nf$rho / ref$rho)), log(3))
  expect_gt(all$rho / nf$rho, 100)
  expect_match(nf$note, "no flagged null cells; fitted on the [0-9]+ cells without a call on the null rows")
  expect_false(grepl("neutral|normal cells", nf$note))                   # the selection does not show neutrality
  # tumour cells only: no stable selection, so all cells (the old fit), and the note says so
  lt = long[!cell %in% sim_tum2$scn$cells$cell[sim_tum2$scn$cells$cell_type == "normal"]]
  nt = tumour_null_fit(lt)
  expect_identical(nt$source, "all")
  expect_identical(nt[c("tpar", "rho")], old_tumour_null(lt))
  expect_match(nt$note, "so fitted on all cells: rho and the depth tails absorb the tumour's events")
  # flagged cells: exactly the old fit; select = TRUE selects anyway
  lf = copy(long)[, null_cell := cell %in% nn]
  nfl = tumour_null_fit(lf)
  expect_identical(nfl$source, "flagged")
  expect_identical(nfl[c("tpar", "rho")], ref)
  expect_null(nfl$selection)
  expect_identical(tumour_null_fit(lf, select = TRUE)$source, "selected")
  # caller_tumour() without an input null (clone_input) uses the same recipe
  f0 = tum2_features(); f0$null_fit = NULL
  ci = clone_input(f0)
  expect_identical(ci$rho, nf$rho)
  expect_identical(ci$tpar, nf$tpar)
})

test_that("call_scn tumour: flagged null cells give the old result; without them a warning and a note on the null", {
  feat = tum2_features()
  d = sim_dir("sim_tum2")
  nn = tum2_normal_cells()
  # flagged (given) null cells: bit-identical to caller_tumour on the old input null; no warning (in particular not
  # "the features carry their own null fit": these features carry none, call_scn fits it from the given cells)
  expect_no_warning(rf <- call_scn(d, "tumour", features = feat, null_cells = nn, verbose = FALSE))
  f_old = feat
  f_old$null_fit = old_tumour_null(copy(feat$long)[, null_cell := cell %in% nn])
  r_old = caller_tumour(f_old, verbose = FALSE)
  for (nm in c("clones", "assignments", "segments", "calls", "events", "null_fit")) expect_identical(rf[[nm]], r_old[[nm]], info = nm)
  expect_true(any(grepl("fitted on the [0-9]+ flagged null cells", rf$notes)))
  # no flagged cells: one warning, and the notes name the selected null
  expect_warning(r0 <- call_scn(d, "tumour", features = feat, verbose = FALSE), "without flagged null cells")
  expect_true(any(grepl("no flagged null cells; fitted on the [0-9]+ cells without a call on the null rows", r0$notes)))
  expect_identical(r0$null_fit$rho, tumour_null_fit(feat$long)$rho)
  # features with their own null fit: kept, and a selection asked for warns that it is not used
  expect_warning(r1 <- call_scn(d, "tumour", features = f_old, null_cells = "select", verbose = FALSE), "carry their own null fit")
  expect_identical(r1$null_fit$rho, f_old$null_fit$rho)
  expect_true(any(grepl("the features' own null fit", r1$notes)))
})

test_that("tumour_null_fit / call_scn: a selection that keeps most of the cells carries a caution and warns", {
  feat = tum2_features()
  nn = tum2_normal_cells()
  nf = tumour_null_fit(feat$long)                                         # the normal cells, about a third: no caution
  expect_identical(nf$source, "selected")
  expect_lt(nf$share, 2 / 3)
  expect_null(nf$caution)
  expect_false(grepl("caution", nf$note, fixed = TRUE))
  # the normal cells and 15 tumour cells: the selection keeps most of the cells
  tc = head(setdiff(sim_tum2$scn$cells$cell[sim_tum2$scn$cells$cell_type == "cloneA" & !sim_tum2$truth$cells$multiplet], nn), 15)
  ls = feat$long[cell %in% c(nn, tc)]
  ns = tumour_null_fit(ls)
  expect_identical(ns$source, "selected")
  expect_gt(ns$share, 2 / 3)
  expect_match(ns$caution, "a stable selection does not show that they are copy-number neutral")
  expect_match(ns$note, "; caution: the selection keeps [0-9]+ % of the cells")
  # the caution does not change the fit
  n1 = tumour_null_fit(ls, max_share = 1)
  expect_null(n1$caution)
  expect_identical(n1[c("tpar", "rho", "null_cells", "share")], ns[c("tpar", "rho", "null_cells", "share")])
  # call_scn: one warning, which carries the caution; the note too
  x = call_w(sim_dir("sim_tum2"), "tumour", features = subset_features(feat, c(nn, tc)), verbose = FALSE)
  wn = grep("without flagged null cells", x$w, fixed = TRUE, value = TRUE)
  expect_length(wn, 1L)
  expect_match(wn, "does not show that they are copy-number neutral", fixed = TRUE)
  expect_true(any(grepl("; caution: the selection keeps", x$r$notes, fixed = TRUE)))
})

test_that("tumour mode on chromosome-scale phasing warns once and notes it", {
  s = sim_tum2
  d = rephased_dir("sim_tum2", unique(s$scn$bins$chrom))
  cm = data.table(cell = s$scn$cells$cell, group = s$scn$cells$cell_type)
  # phase_span "off" pinned: the default "auto" caps these chromosome-scale phase sets (then block: no warning)
  x = call_w(d, "tumour", cell_meta = cm, cells = cm$cell, sex = "male", groups = "group", verbose = FALSE,
             centromeres = cs_centromeres(s$scn$bins), params = utils::modifyList(caller_defaults(), list(phase_span = "off")))
  expect_equal(x$r$feature_info$phasing[["detected"]], "chromosome")
  msg = "tumour mode on chromosome-scale phasing"
  hit = grepl(msg, x$w, fixed = TRUE)
  expect_equal(sum(hit), 1L)
  expect_match(x$w[hit], "cannot be re-oriented per clone", fixed = TRUE)
  out = file.path(tempdir(), "callscn_tum_chrom")
  unlink(out, recursive = TRUE)
  write_lasco(x$r, out)
  expect_equal(sum(grepl(msg, readLines(file.path(out, "NOTES.md")), fixed = TRUE)), 1L)
  expect_type(phasing_run_note(c(detected = "chromosome", orientation = "chromosome"), "tumour"), "character")
  expect_null(phasing_run_note(c(detected = "chromosome", orientation = "chromosome"), "tumour", phasing_chrom = data.table(chrom = character(), regime = character())))
})

# a simulation written without phase sets (ps = 0: an unphased extraction), so the run has no allele votes at all
unphased_dir = function(name) {
  key = paste0(name, "_unphased_dir")
  if (is.null(call_cache[[key]])) {
    s = get(name)
    s$fragments = copy(s$fragments)[, ps := 0L]
    d = file.path(tempdir(), paste0("callscn_", name, "_unphased"))
    unlink(d, recursive = TRUE)
    invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
    call_cache[[key]] = d
  }
  call_cache[[key]]
}

test_that("a run without allele votes: the phasing checks stay quiet (normal: depth-only calls; tumour: the caller's stop)", {
  s = sim_norm_f
  # phasing = "chromosome" requested: the check of block-phased chromosomes sees an empty per-chromosome table
  x = call_w(unphased_dir("sim_norm_f"), "normal", sex = "female", centromeres = cs_centromeres(s$scn$bins),
             phasing = "chromosome", verbose = FALSE)
  expect_s3_class(x$r, "lasco")
  expect_equal(nrow(x$r$feature_info$phasing_chrom), 0L)
  expect_equal(unname(x$r$feature_info$phasing[["orientation"]]), "chromosome")
  expect_length(grep("no allele votes", x$w), 1L)
  expect_false(any(grepl("block phasing|chromosome-scale phasing|phased in blocks|chromosome-wide", x$w)))
  expect_false(any(grepl("block phasing|chromosome-scale phasing|phased in blocks|chromosome-wide", x$r$notes)))
  out = file.path(tempdir(), "callscn_norm_unphased")
  unlink(out, recursive = TRUE)
  expect_no_error(write_lasco(x$r, out))
  # the other requested regimes on the same (empty) phasing record give no phasing note either
  pc = x$r$feature_info$phasing_chrom
  for (ori in c("loo", "chromosome")) {
    ph = c(detected = "chromosome", orientation = ori)
    expect_null(phasing_run_note(ph, "normal", pc))
    expect_length(phasing_orientation_notes(ph, pc, "normal", if (ori == "loo") "block" else "chromosome"), 0L)
    expect_null(phasing_mixed_note(pc, "chromosome", ori))
  }
  # tumour mode stops in the caller with its own message, not in the phasing code
  t2 = sim_tum2
  cm = data.table(cell = t2$scn$cells$cell, group = t2$scn$cells$cell_type)
  expect_error(suppressWarnings(call_scn(unphased_dir("sim_tum2"), "tumour", cell_meta = cm, cells = cm$cell, sex = "male",
                                         groups = "group", verbose = FALSE, centromeres = cs_centromeres(t2$scn$bins))),
               "caller_tumour: no allele votes")
})

test_that("inst/scripts/call_scn.R --help exits 0 without data", {
  script = system.file("scripts", "call_scn.R", package = "lasco")
  expect_true(file.exists(script))
  rs = file.path(R.home("bin"), "Rscript")
  out = suppressWarnings(system2(rs, c(script, "--help"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out, "status"))
  expect_true(any(grepl("--sample", out)))
  expect_true(any(grepl("--null-cells", out)))
  expect_true(any(grepl("--null-check", out)))
  expect_true(any(grepl("--phasing", out)))
})

test_that("call_scn.R runs on --dir / --out alone, without a sample yaml", {
  # the script loads the installed package: run it under R CMD check (or LASCO_TEST_CLI=true after an install)
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  script = system.file("scripts", "call_scn.R", package = "lasco")
  rs = file.path(R.home("bin"), "Rscript")
  d = sim_dir("sim_norm_f")
  cen = file.path(tempdir(), "cli_centromeres.tsv")
  fwrite(cs_centromeres(sim_norm_f$scn$bins), cen, sep = "\t")
  out = file.path(tempdir(), "callscn_cli")
  unlink(out, recursive = TRUE)
  log = suppressWarnings(system2(rs, c(script, "--dir", d, "--out", out, "--sex", "female", "--centromeres", cen,
                                       "--cores", "1"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(log, "status"))
  expect_true(all(file.exists(file.path(out, c("cells.tsv", "calls.tsv", "params.yaml", "NOTES.md")))))
  expect_false(any(grepl("^\\[1\\] \".*\\.h5ad\"", log)), info = paste(log, collapse = "\n"))   # no autoprinted bins file
  expect_true(paste0("- centromeres: ", normalizePath(cen)) %in% readLines(file.path(out, "NOTES.md")))
  # the same calls as the R API
  api = file.path(tempdir(), "callscn_cli_api")
  write_lasco(norm_result(), api)
  for (f in c("calls.tsv", "cells.tsv", "thresholds.tsv"))
    expect_identical(readLines(file.path(out, f)), readLines(file.path(api, f)), info = f)
  # no --out and no sample yaml: a clear error
  log2 = suppressWarnings(system2(rs, c(script, "--dir", d, "--sex", "female"), stdout = TRUE, stderr = TRUE))
  expect_false(is.null(attr(log2, "status")))
  expect_true(any(grepl("give --out", log2)))
  # without --config the sample yaml comes from LASCO_SAMPLE_CONFIG
  missing_yaml = file.path(tempdir(), "no_such_sample.yaml")
  log3 = suppressWarnings(system2(rs, c(script, "--sample", "s1"), stdout = TRUE, stderr = TRUE,
                                  env = paste0("LASCO_SAMPLE_CONFIG=", missing_yaml)))
  expect_false(is.null(attr(log3, "status")))
  expect_true(any(grepl("sample yaml not found: .*no_such_sample.yaml", log3)))
})

test_that("call_scn: a malformed event string stops before the feature step reads the extraction directory", {
  nodir = file.path(tempdir(), "no_such_extraction")
  for (m in c("normal", "tumour")) {
    expect_error(call_scn(nodir, m, sex = "female", events = c(g20 = "chr20:28e6x-", "chr2"), embedding = FALSE, verbose = FALSE),
                 "call_scn: `events`: parse_region: cannot read region 'chr20:28e6x-'", fixed = TRUE, info = m)
    expect_error(call_scn(nodir, m, sex = "female", events = list(a = "chr2", b = "chr1:-5000"), embedding = FALSE, verbose = FALSE),
                 "cannot read region 'chr1:-5000'", fixed = TRUE, info = m)
  }
  # well-formed strings (scientific notation too) and a table pass the check: the run stops later, on the directory
  for (ev in list(c(g20 = "chr20:28e6-"), data.table(region = "x", chrom = "chr1", start = 5, end = 1))) {
    err = tryCatch(suppressWarnings({call_scn(nodir, "normal", sex = "female", events = ev, embedding = FALSE, verbose = FALSE)
                                     "no error"}), error = conditionMessage)
    expect_match(err, "no bins file", fixed = TRUE)
    expect_match(err, "no_such_extraction", fixed = TRUE)
  }
})

test_that("call_scn.R: a malformed --events region fails before the depth is read and writes nothing", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  script = system.file("scripts", "call_scn.R", package = "lasco")
  rs = file.path(R.home("bin"), "Rscript")
  out = file.path(tempdir(), "callscn_cli_bad_events")
  unlink(out, recursive = TRUE)
  log = suppressWarnings(system2(rs, c(script, "--dir", sim_dir("sim_norm_f"), "--out", out, "--sex", "female",
                                       "--events", shQuote("g20=chr20:28e6-;chr2:5Mb-")), stdout = TRUE, stderr = TRUE))
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("call_scn.R: parse_region: cannot read region 'chr2:5Mb-'", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_false(any(grepl("cell_features", log, fixed = TRUE)))
  expect_false(dir.exists(out))
})

test_that("make_cell_meta builds the cell metadata from cells_qc and user labels", {
  qc = data.table(cell = c("AAAC-1", "AAAG", "AAAT"), n_clean = c(40000, 25000, 900))
  types = data.table(cell = c("AAAC", "AAAG", "CCCC"), cell_type = c("epi", "immune", "epi"))
  expect_message(m <- make_cell_meta(qc, cell_types = types, flat = c("AAAG"), groups = c(AAAC = "g1")), "not in cells_qc")
  expect_equal(m$cell, c("AAAC", "AAAG", "AAAT"))
  expect_equal(m$qc_pass, c(TRUE, TRUE, FALSE))
  expect_equal(m$cell_type, c("epi", "immune", NA))
  expect_equal(m$flat, c(FALSE, TRUE, FALSE))
  expect_equal(m$group, c("g1", NA, NA))
  # no labels: NA columns; an extraction directory as input
  d = sim_dir("sim_norm_f")
  m2 = make_cell_meta(d)
  expect_equal(nrow(m2), nrow(fread(file.path(d, "cells_qc.tsv"))))
  expect_true(all(is.na(m2$cell_type)) && all(is.na(m2$flat)))
  expect_error(make_cell_meta(), "no cells")
})

test_that("cell selection: the cell QC applies, a cell_meta qc_pass column restricts it further; `cells` bypasses QC", {
  all = paste0("c", 1:6)
  qct = data.table(cell = all, qc_pass = c(TRUE, TRUE, TRUE, FALSE, FALSE, TRUE))
  expect_identical(feature_cells(all, qct)$keep, c("c1", "c2", "c3", "c6"))
  # a cell_meta without qc_pass: its cells that pass the QC (the CLI no longer passes them as `cells`)
  m = data.table(cell = c("c6", "c4", "c2", "x9"))
  s = feature_cells(all, qct, cell_meta = m)
  expect_identical(s$keep, c("c2", "c6"))
  expect_identical(s$how, "QC pass")
  # with qc_pass: a cell must pass both the QC and the table's qc_pass (c4 fails the QC, c2 / c1 the table)
  m2 = data.table(cell = c("c6", "c4", "c2", "c1"), qc_pass = c(TRUE, TRUE, FALSE, NA))
  s2 = feature_cells(all, qct, cell_meta = m2)
  expect_identical(s2$keep, "c6")
  expect_identical(s2$how, "QC pass and cell_meta qc_pass")
  # explicit cells: no QC, in the sample's order
  expect_identical(feature_cells(all, qct, cells = c("c5", "c4", "zz"), cell_meta = m2)$keep, c("c4", "c5"))
})

test_that("cell_features: a cell_meta qc_pass column does not override the `qc` argument", {
  # make_cell_meta() writes qc_pass with its own QC arguments; a stricter `qc` of the run still applies
  d = sim_dir("sim_norm_f")
  m = make_cell_meta(d)
  expect_true("qc_pass" %in% names(m))
  qc = list(min_frag = 20000)
  qct = do.call(cell_qc, c(list(read_sample_depth(d)), qc))
  want = intersect(qct[qc_pass == TRUE, cell], m[qc_pass %in% TRUE, cell])
  expect_lt(length(want), sum(m$qc_pass))                            # the stricter QC removes cells
  f = suppressWarnings(cell_features(d, cell_meta = m, sex = "female", centromeres = cs_centromeres(sim_norm_f$scn$bins),
                                     qc = qc, classes = c("arm", "chrom")))
  expect_setequal(f$cells$cell, want)
})

test_that("cell_features: the sample's sex from a cells table must be one sex", {
  s = sim_norm_f
  s$scn$cells = copy(s$scn$cells)[, sex := rep(c("F", "male"), length.out = .N)]
  d = file.path(tempdir(), "mixed_sex")
  unlink(d, recursive = TRUE)
  invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
  expect_error(cell_features(d, centromeres = cs_centromeres(s$scn$bins), classes = c("arm", "chrom")),
               "cell_features: the cells' `sex` column mixes both sexes")
  # spellings normalised, missing / empty values ignored
  expect_identical(cells_sex(c("F", NA, "female", " ")), "female")
  expect_identical(cells_sex(c(NA, "M")), "male")
  expect_identical(cells_sex(c(NA, NA)), NA_character_)
  expect_error(cells_sex(c("m", "Female")), "mixes both sexes")
  expect_error(cells_sex(c("m", "x")), "`sex` must be")
})

test_that("call_scn.R --cell-meta without qc_pass applies the cell QC (as the R API does)", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  script = system.file("scripts", "call_scn.R", package = "lasco")
  rs = file.path(R.home("bin"), "Rscript")
  d = sim_dir("sim_norm_f")
  all_cells = fread(file.path(d, "cells_qc.tsv"))$cell
  api = norm_result()$cells$cell                                     # QC-pass cells
  expect_gt(length(setdiff(all_cells, api)), 0)                     # some cells of the simulation fail the QC
  cm = file.path(tempdir(), "cli_meta_noqc.tsv")
  fwrite(data.table(cell = all_cells), cm, sep = "\t")
  cen = file.path(tempdir(), "cli_centromeres.tsv")
  fwrite(cs_centromeres(sim_norm_f$scn$bins), cen, sep = "\t")
  out = file.path(tempdir(), "callscn_cli_qc_out")
  unlink(out, recursive = TRUE)
  log = suppressWarnings(system2(rs, c(script, "--dir", d, "--out", out, "--sex", "female", "--centromeres", cen,
                                       "--cell-meta", cm, "--no-embedding", "--cores", "1"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(log, "status"))
  expect_setequal(fread(file.path(out, "cells.tsv"))$cell, api)
})

test_that("params.yaml round-trips empty vectors and strings with backslashes / quotes", {
  p = caller_defaults()
  p$tabix = "C:\\tools\\tabix \"v2\""
  p$tumour = clone_defaults()
  p$tumour$allelic_exclude = character()
  p$tumour$checkpoint = "ck\\run\t1.rds"
  p$normal = normal_arg_defaults()
  tf = tempfile(fileext = ".yaml")
  writeLines(c("# lasco caller parameters", yaml_lines(p)), tf)
  r = caller_params(tf)
  expect_identical(r$tumour$allelic_exclude, character())             # not the default chrX, chrY
  expect_identical(r$tabix, p$tabix)
  expect_identical(r$tumour$checkpoint, p$tumour$checkpoint)
  expect_equal(r, p)
  # a null keeps the default, an empty list is empty
  writeLines(c("tumour:", "  allelic_exclude: null", "  mix_w: []"), tf)
  r2 = caller_params(tf)
  expect_identical(r2$tumour$allelic_exclude, c("chrX", "chrY"))
  expect_identical(r2$tumour$mix_w, numeric())
})

test_that("headerless one-column barcode files keep their first barcode (make_cell_meta, cli_cells, call_scn)", {
  f = tempfile(); writeLines(c("AAAC-1", "AAAG", "AAAT"), f)
  fh = tempfile(); writeLines(c("cell", "AAAC", "AAAT"), fh)
  expect_identical(cli_cells(f, c("AAAC-1", "AAAG", "AAAT", "CCCC")), c("AAAC-1", "AAAG", "AAAT"))
  expect_identical(cli_cells(fh, c("AAAC", "AAAG", "AAAT")), c("AAAC", "AAAT"))
  m = make_cell_meta(data.table(cell = c("AAAC", "AAAG", "AAAT"), n_clean = 1e4), flat = f)
  expect_identical(m$flat, c(TRUE, TRUE, TRUE))
  expect_identical(make_cell_meta(data.table(cell = c("AAAC", "AAAG", "AAAT"), n_clean = 1e4), flat = fh)$flat, c(TRUE, FALSE, TRUE))
  expect_identical(as_cell_vector(f), c("AAAC-1", "AAAG", "AAAT"))
  expect_identical(multiplet_table(f)$cell, c("AAAC-1", "AAAG", "AAAT"))
})

test_that("barcodes of every input lose a trailing -1; matched counts in the notes; a warning when none match", {
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(120, rg, seed = 9)
  ids = unique(ff$cell)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))
  run = function(...) call_scn(tempdir(), "normal", features = fe, embedding = FALSE, verbose = FALSE, keep_scores = FALSE,
                               caller_args = list(n_draws = 500), ...)
  r = run(null_cells = paste0(ids[1:100], "-1"), multiplets = c("cell_0101-1", "nope"))
  expect_setequal(r$cells[null_cell == TRUE, cell], ids[1:100])
  expect_true(r$cells[cell == "cell_0101", multiplet])
  expect_true(any(grepl("null_cells: 100 given, 100 matched", r$notes)))
  expect_true(any(grepl("multiplets: 2 given, 1 matched", r$notes)))
  expect_warning(run(multiplets = "AAAC-1"), "none of the 1 multiplets barcodes")
  expect_identical(cli_cells({ f = tempfile(); writeLines(c("cell_0002-1", "cell_0003"), f); f }, ids[1:4]), ids[2:3])
})

test_that("write_lasco clears the files of a previous result and nothing else", {
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(100, rg, seed = 10)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))
  res = call_scn(tempdir(), "normal", features = fe, embedding = FALSE, verbose = FALSE, caller_args = list(n_draws = 500))
  out = file.path(tempdir(), "write_clear")
  unlink(out, recursive = TRUE); dir.create(out)
  # null_selection_check.tsv: of an earlier run with null_check = TRUE; this result has no null check
  stale = c("clones.tsv", "assignments.tsv", "scores.tsv.gz", "reference_pool.txt", "null_selection_check.tsv")
  for (f in c(stale, "my_notes.txt")) writeLines("old", file.path(out, f))
  dir.create(file.path(out, "plots"))
  expect_null(res$null_check)
  files = write_lasco(res, out)
  expect_false(any(file.exists(file.path(out, stale))))
  expect_true("expected_false.tsv" %in% basename(files))
  expect_true(file.exists(file.path(out, "my_notes.txt")))                 # not ours: kept
  expect_true(dir.exists(file.path(out, "plots")))
  expect_setequal(list.files(out), c(basename(files), "my_notes.txt", "plots"))
  expect_true(all(basename(files) %in% lasco_output_files()))
})

test_that("write_lasco: rewriting a read-back result into its own directory keeps its scores and features", {
  # result.rds is stored without scores / features, so they cannot be written again from a read-back object
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(100, rg, seed = 10)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))
  res = call_scn(tempdir(), "normal", features = fe, embedding = FALSE, verbose = FALSE, caller_args = list(n_draws = 500))
  out = file.path(tempdir(), "write_roundtrip")
  unlink(out, recursive = TRUE)
  write_lasco(res, out, write_scores = TRUE, write_features = TRUE)
  big = file.path(out, c("scores.tsv.gz", "features.tsv.gz"))
  expect_true(all(file.exists(big)))
  md5 = unname(tools::md5sum(big))
  back = read_lasco(out)
  expect_null(back$scores)
  expect_null(back$features)
  write_lasco(back, out, write_scores = TRUE, write_features = TRUE)
  expect_true(all(file.exists(big)))
  expect_identical(unname(tools::md5sum(big)), md5)
  # an object that carries them: written again when asked, cleared as stale when not
  write_lasco(res, out, write_scores = TRUE)
  expect_true(file.exists(big[1]))
  expect_false(file.exists(big[2]))
  write_lasco(res, out)
  expect_false(file.exists(big[1]))
})

test_that("precomputed features: unused feature-step inputs warn", {
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(100, rg, seed = 12)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))
  cm = data.table(cell = unique(ff$cell), cell_type = "a", flat = TRUE)
  expect_warning(call_scn(tempdir(), "normal", features = fe, sex = "female", events = c(x = "chr8"), cell_meta = cm,
                          centromeres = "cen.tsv", embedding = FALSE, verbose = FALSE, caller_args = list(n_draws = 500)),
                 "not used: sex; events; centromeres \\(\\.\\.\\.\\); cell_meta column\\(s\\) flat")
  expect_silent(call_scn(tempdir(), "normal", features = fe, cell_meta = cm[, .(cell, cell_type)], centromeres = NULL,
                         embedding = FALSE, verbose = FALSE, caller_args = list(n_draws = 500)))
})

test_that("the header of call_scn.R lists every file write_lasco() can write", {
  hdr = readLines(system.file("scripts", "call_scn.R", package = "lasco"), warn = FALSE)
  i = grep("^# Outputs:", hdr)
  expect_length(i, 1)
  j = i
  while (j < length(hdr) && grepl("^#\\s{2,}\\S", hdr[j + 1])) j = j + 1
  txt = paste(hdr[i:j], collapse = " ")
  listed = vapply(lasco_output_files(), function(f)
    grepl(paste0("(^|[\\s/(])", gsub(".", "\\.", f, fixed = TRUE), "([\\s,).]|$)"), txt, perl = TRUE), logical(1))
  expect_identical(names(listed)[!listed], character())
})

test_that("precomputed features: tumour mode warns when params$gc_method differs from the features'; unknown values stop", {
  rg = fake_regions(tiles = c("20Mb" = 2e7))
  ff = fake_features(100, rg, seed = 12)
  fe = list(long = ff, regions = rg, cells = unique(ff[, .(cell, stratum, n_frag)]))   # no params: built with "lowess"
  p = caller_defaults(); p$gc_method = "ratio"
  expect_warning(try(call_scn(tempdir(), "tumour", features = fe, params = p, verbose = FALSE), silent = TRUE),
                 "built with gc_method \"lowess\"; gc_method \"ratio\" needs features recomputed")
  p$gc_method = "spline"
  expect_error(call_scn(tempdir(), "normal", features = fe, params = p, embedding = FALSE, verbose = FALSE),
               "gc_method must be \"lowess\" or \"ratio\"")
  fe$params = p
  expect_error(call_scn(tempdir(), "tumour", features = fe, params = caller_defaults(), verbose = FALSE), "gc_method must be")
})

test_that("call_scn: states_normal 'auto' picks the state set from the features' phasing regime; the yaml keys switch it on", {
  res = norm_result()
  fe = list(long = copy(res$features), regions = res$regions, cells = res$feature_info$cells, use = res$feature_info$use,
            phasing = res$feature_info$phasing, phasing_chrom = res$feature_info$phasing_chrom, notes = character())
  expect_equal(unname(fe$phasing[["detected"]]), "chromosome")
  # the run's default: the normal set, named in the run notes
  expect_equal(res$null_fit$state_set, "normal")
  expect_true(any(grepl("state set normal (states_normal = \"normal\")", res$notes, fixed = TRUE)))
  # the yaml keys: states_normal and f_att_normal
  f = tempfile(fileext = ".yaml")
  writeLines(c("states_normal: \"auto\"", "f_att_normal: [0.75, 0.9, 0.98]"), f)
  prm = caller_params(f)
  expect_identical(prm$states_normal, "auto")
  expect_identical(prm$f_att_normal, c(0.75, 0.9, 0.98))
  run = function(fe, prm) call_scn(sim_dir("sim_norm_f"), "normal", features = fe, embedding = FALSE, verbose = FALSE,
                                   keep_scores = TRUE, params = prm, caller_args = list(n_draws = 1000))
  r1 = run(fe, prm)                                                      # chromosome-scale phase sets -> normal_att
  expect_equal(r1$null_fit$state_set, "normal_att")
  expect_true(any(grepl("state set normal_att (states_normal = \"auto\": phasing regime chromosome); loss and CN-LOH rows over f 0.75, 0.9, 0.98",
                        r1$notes, fixed = TRUE)))
  expect_true(all(paste0("ar_loss_", 1:3) %in% names(r1$scores)))
  expect_true("f_state" %in% names(r1$calls))
  expect_identical(r1$params$states_normal, "auto")
  expect_false("phasing" %in% names(r1$params$normal))
  fb = fe; fb$phasing = c(detected = "block", orientation = "loo"); fb$phasing_chrom = NULL
  r2 = suppressWarnings(run(fb, prm))                                    # block phasing -> normal (and the block warning)
  expect_equal(r2$null_fit$state_set, "normal")
  expect_true(any(grepl("state set normal (states_normal = \"auto\": phasing regime block)", r2$notes, fixed = TRUE)))
  expect_false("f_state" %in% names(r2$calls))
})

test_that("scn_embedding leaves the caller's RNG state as it found it", {
  d = sim_dir("sim_norm_f")
  set.seed(42)
  s0 = .Random.seed
  e = scn_embedding(d)
  expect_identical(.Random.seed, s0)
  expect_gt(nrow(e), 0)
})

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

# ---- command-line error paths and plot_cells.R on a call_scn.R output -------------------------------------------

test_that("call_scn.R: missing --dir, bad --mode / --phasing / --sex / --cdna, missing inputs and invalid caller config values stop before any output", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  skip_on_cran()                                       # ~20 s of Rscript runs
  rs = file.path(R.home("bin"), "Rscript")
  run = function(...) suppressWarnings(system2(rs, c(system.file("scripts", "call_scn.R", package = "lasco"), ...),
                                               stdout = TRUE, stderr = TRUE))
  # bins_file() only looks for the name: every case below stops before the bins file is read
  d = file.path(tempdir(), "callscn_cli_bad")
  dir.create(d, showWarnings = FALSE)
  file.create(file.path(d, "bins_100kb.h5ad"))
  out = file.path(tempdir(), "callscn_cli_bad_out")
  unlink(out, recursive = TRUE)
  cm = file.path(tempdir(), "callscn_cli_bad_meta.tsv")
  fwrite(data.table(barcode = "c1", cell_type = "epi"), cm, sep = "\t")
  cc = tempfile(fileext = ".yaml")
  writeLines(c("null_q: 2", "not_a_key: 1"), cc)
  base = c("--dir", d, "--out", out)
  bad = list(list(args = character(), msg = "call_scn.R: give --dir <extraction dir> (or --config + --sample)"),
             list(args = c("--out", out, "--sex", "female"), msg = "give --dir <extraction dir>"),
             list(args = c(base, "--mode", "cancer"), msg = "call_scn.R: --mode must be normal or tumour"),
             list(args = c(base, "--phasing", "random"), msg = "--phasing must be auto, chromosome, block, loo or mirrored"),
             list(args = c(base, "--sex", "unknown"), msg = "--sex: `sex` must be \"female\" or \"male\" (or \"F\" / \"M\"), not \"unknown\""),
             list(args = c(base, "--sex", "female", "--centromeres", file.path(tempdir(), "no_such_cen.tsv")),
                  msg = "centromere table not found: "),
             list(args = c(base, "--sex", "female", "--cell-meta", cm), msg = "--cell-meta needs a `cell` column"),
             list(args = c(base, "--sex", "female", "--cdna", file.path(tempdir(), "no_such.h5ad")), msg = "--cdna needs tumour mode"),
             list(args = c(base, "--sex", "female", "--mode", "tumour", "--cdna", file.path(tempdir(), "no_such.h5ad")),
                  msg = "--cdna: no cDNA allele layer at "),
             list(args = c(base, "--sex", "female", "--caller-config", file.path(tempdir(), "no_such_caller.yaml")),
                  msg = "call_scn.R: caller config not found: "),
             list(args = c(base, "--sex", "female", "--caller-config", cc), msg = "call_scn: params$null_q must be one number in (0.5, 1)"))
  for (b in bad) {
    log = run(b$args)
    expect_false(is.null(attr(log, "status")), info = b$msg)
    expect_true(any(grepl(b$msg, log, fixed = TRUE)), info = paste(b$msg, paste(log, collapse = "\n")))
  }
  # the last case, the invalid caller config, also names its unknown key (a warning; the bad value is the error)
  expect_true(any(grepl("unknown key\\(s\\) in .*: not_a_key", log)), info = paste(log, collapse = "\n"))
  expect_false(dir.exists(out))
})

test_that("plot_cells.R plots a call_scn.R output end to end and re-plots its saved tracks; bad inputs fail with usage", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("LASCO_TEST_CLI", "FALSE"))))
  skip_on_cran()                                       # ~20 s of Rscript runs
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  rs = file.path(R.home("bin"), "Rscript")
  run = function(script, ...) suppressWarnings(system2(rs, c(system.file("scripts", script, package = "lasco"), ...),
                                                       stdout = TRUE, stderr = TRUE))
  # the call_scn.R run of "call_scn.R runs on --dir / --out alone" when this file ran it, else the same run
  ro = file.path(tempdir(), "callscn_cli")
  cen = file.path(tempdir(), "cli_centromeres.tsv")
  if (!file.exists(file.path(ro, "result.rds"))) {
    fwrite(cs_centromeres(sim_norm_f$scn$bins), cen, sep = "\t")
    log = run("call_scn.R", "--dir", sim_dir("sim_norm_f"), "--out", ro, "--sex", "female", "--centromeres", cen, "--cores", "1")
    expect_null(attr(log, "status"))
  }
  cells = fread(file.path(ro, "cells.tsv"))$cell[c(1, 50, 100)]
  # no --features: the feature step is recomputed on the run's extraction directory and sex (NOTES.md)
  po = file.path(tempdir(), "callscn_cli_plots")
  unlink(po, recursive = TRUE)
  log = run("plot_cells.R", "--run", ro, "--out", po, "--cells", shQuote(paste(cells, collapse = ";")), "--cores", "1",
            "--per-page", "2", "--save-tracks")
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(any(grepl("cell_features (celltype depth) on ", log, fixed = TRUE)))
  # the centromere table of the run (its NOTES.md line), not the hg38 default
  expect_true(paste0("- centromeres: ", normalizePath(cen)) %in% readLines(file.path(ro, "NOTES.md")))
  expect_true(any(grepl(paste0("centromeres ", normalizePath(cen)), log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  idx = fread(file.path(po, "cells.tsv"))
  expect_setequal(idx$cell, cells)
  expect_identical(names(idx), c("cell", "clone", "stratum", "n_frag", "n_confirmed", "n_inherited", "file", "page"))
  expect_true(all(idx$page %in% 1:2))
  pdfs = file.path(po, unique(idx$file))
  expect_true(all(file.exists(pdfs)))
  expect_true(all(file.size(pdfs) > 0))
  expect_true(all(vapply(pdfs, function(f) readChar(f, 4L, useBytes = TRUE), "") == "%PDF"))
  tr = readRDS(file.path(po, "tracks.rds"))
  expect_s3_class(tr, "cell_tracks")
  expect_setequal(tr$meta$cell, cells)
  # --tracks: the same plots from the saved tracks, without the feature step
  po2 = file.path(tempdir(), "callscn_cli_plots2")
  unlink(po2, recursive = TRUE)
  log2 = run("plot_cells.R", "--run", ro, "--tracks", file.path(po, "tracks.rds"), "--out", po2, "--cores", "1", "--per-page", "2")
  expect_null(attr(log2, "status"), info = paste(log2, collapse = "\n"))
  expect_false(any(grepl("cell_features", log2, fixed = TRUE)))
  expect_setequal(list.files(po2), setdiff(list.files(po), "tracks.rds"))
  expect_equal(fread(file.path(po2, "cells.tsv")), idx)
  # bad inputs: non-zero exit, the reason and the usage line
  txt = file.path(tempdir(), "callscn_cli_not_rds.txt")
  writeLines("not an rds", txt)
  not_feat = file.path(tempdir(), "callscn_cli_not_features.rds")
  saveRDS(list(a = 1), not_feat)
  # copies of the run whose NOTES.md records a centromere table that cannot be read back (a table given in R, a path gone)
  ro_cen = function(name, val) {
    d = file.path(tempdir(), name)
    unlink(d, recursive = TRUE); dir.create(d)
    file.copy(list.files(ro, full.names = TRUE), d)
    writeLines(sub("^- centromeres: .*$", paste0("- centromeres: ", val), readLines(file.path(ro, "NOTES.md"))), file.path(d, "NOTES.md"))
    d
  }
  ro_tab = ro_cen("callscn_cli_cen_table", "table")
  gone = file.path(tempdir(), "no_such_recorded_cen.tsv")
  ro_gone = ro_cen("callscn_cli_cen_gone", gone)
  # --centromeres wins over the NOTES.md line: the run that recorded "table" with the table given plots the same tracks
  # as the run that took it from NOTES.md (the centromeric bins leave the depth windows, so another table changes them)
  po3 = file.path(tempdir(), "callscn_cli_plots3")
  unlink(po3, recursive = TRUE)
  log3 = run("plot_cells.R", "--run", ro_tab, "--centromeres", cen, "--out", po3, "--cells", shQuote(paste(cells, collapse = ";")),
             "--cores", "1", "--per-page", "2", "--save-tracks")
  expect_null(attr(log3, "status"), info = paste(log3, collapse = "\n"))
  expect_true(any(grepl(paste0("centromeres ", cen), log3, fixed = TRUE)), info = paste(log3, collapse = "\n"))
  expect_equal(readRDS(file.path(po3, "tracks.rds")), tr)
  bad = list(list(args = c("--run", ro, "--features", file.path(tempdir(), "no_such_features.rds")), msg = "--features file not found: "),
             list(args = c("--run", ro, "--features", txt, "--out", po2), msg = "--features is not an .rds file: "),
             list(args = c("--run", ro, "--features", not_feat, "--out", po2), msg = "--features is not an scn_features .rds: "),
             list(args = c("--run", ro, "--tracks", txt, "--out", po2), msg = "--tracks is not an .rds file: "),
             list(args = c("--run", ro, "--centromeres", file.path(tempdir(), "no_such_cen.tsv"), "--out", po2),
                  msg = "--centromeres file not found: "),
             list(args = c("--run", ro_tab, "--out", po2), msg = "was given a centromere table in R (NOTES.md: `centromeres: table`): give --centromeres"),
             list(args = c("--run", ro_gone, "--out", po2), msg = paste0("centromere table is gone (NOTES.md: `centromeres: ", gone, "`): give --centromeres")),
             list(args = c("--run", ro, "--tracks", file.path(tempdir(), "no_such_tracks.rds")), msg = "--tracks file not found: "),
             list(args = c("--run", ro, "--dir", file.path(tempdir(), "no_such_extraction"), "--out", po2),
                  msg = "no extraction directory: give --dir"),
             list(args = c("--run", ro, "--tracks", file.path(po, "tracks.rds"), "--out", po2, "--cells", shQuote("nope_1;nope_2")),
                  msg = "no cells to plot"))
  for (b in bad) {
    log = run("plot_cells.R", b$args)
    expect_false(is.null(attr(log, "status")), info = b$msg)
    expect_true(any(grepl(b$msg, log, fixed = TRUE)), info = paste(b$msg, paste(log, collapse = "\n")))
    expect_true(any(grepl("Usage: plot_cells.R --run", log, fixed = TRUE)), info = b$msg)
  }
})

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
