# test-call-scn-tumour.R: the pipeline (R/call_scn.R) in tumour mode and its input normalisation: the tumour-mode
# dispatch to the tumour mode on sim_tum2 written in the extraction layout, the tumour input null (flagged null cells,
# else the cells without a call on the null rows, else all cells), the phasing checks of a tumour run and of a run
# without allele votes; event strings, cell metadata and cell selection, the sample's sex, barcode files, and the output
# writer and precomputed features on fake features. Shared definitions: helper-call-scn.R; normal mode and the
# command line: test-call-scn-normal.R; the one-copy model: test-call-scn-haploid.R.

# ---- tumour mode on sim_tum2 -----------------------------------------------------------------------------------------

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

# ---- inputs: event strings, cell metadata and selection, the sex, barcodes; writer and precomputed features ----------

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
