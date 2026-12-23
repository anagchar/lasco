# helper-call-scn.R
# What: shared definitions of the call_scn() test files (test-call-scn-normal.R, test-call-scn-tumour.R,
#       test-call-scn-haploid.R):
#       - cs_centromeres(): the centromere table of sim_genome().
#       - sim_dir(), rephased_dir(): a cached simulation (helper-caller.R) written in the extraction layout, as is or
#         with its phase sets replaced.
#       - call_w(): call_scn() with its warnings collected.
#       - norm_result(), norm_features(): the default normal-mode run of sim_norm_f and its cell_features().
# Why: the three files were split from one so that CI can run them in parallel shards, and they share these results.
#      call_cache starts empty and is filled on first use: a file run on its own builds what it needs, files run in one
#      process (R CMD check, a testthat worker) build each result once.
# Inputs: none. Outputs: functions and the empty cache environment call_cache in the test environment.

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
