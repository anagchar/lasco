# test-call-scn-normal.R: the pipeline (R/call_scn.R) in normal mode: caller parameters from caller.yaml, call_scn() end
# to end on the sim_norm_f simulation written in the extraction layout (features -> embedding -> caller_normal), the
# output writer / reader and the summary, precomputed features and their run notes, the allelic masks, the phasing
# checks, the embedding, the state set; and the command line (inst/scripts/call_scn.R, plot_cells.R on its output).
# Shared definitions and the cached run of sim_norm_f: helper-call-scn.R; tumour mode and the input checks:
# test-call-scn-tumour.R; the one-copy model of the male sex chromosomes: test-call-scn-haploid.R.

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

# ---- the command line (inst/scripts/call_scn.R) on sim_norm_f --------------------------------------------------------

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

# ---- the normal-mode state set (states_normal) and the embedding's RNG state -----------------------------------------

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
