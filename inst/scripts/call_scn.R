#!/usr/bin/env Rscript
# call_scn.R
# What: command-line front end of the copy-number caller: lasco::call_scn() on one extraction directory (written by
#       `lasco run`), then write_lasco() into the output directory.
# Why: one command per sample; the R API stays the single place where the caller is defined.
# Usage: Rscript call_scn.R --dir <extract dir> --out <dir> --sex female|male [--mode normal|tumour] [options]
#        or, with a sample yaml (see system.file("extdata", "sample_template.yaml", package = "lasco")):
#        Rscript call_scn.R --config <sample yaml> --sample <key> [--tag <tag>] [options]
#        Caller parameters: --caller-config (default the package's caller.yaml, incl. its normal: / tumour: blocks);
#        --seed, --n-draws, --confirm-null, --split-pass and --phase-span override single values of it.
#        Lists (--cells, --null-cells, --multiplets given inline, --events) use ';' as separator (so that values
#        survive tools that split at commas, e.g. sbatch --export). RLIB (env) puts a package library first on the library path.
#        The script's path: system.file("scripts", "call_scn.R", package = "lasco").
# Inputs: the extraction directory (the bins file bins_<tag>.h5ad, by default bins_100kb.h5ad; fragments.tsv.gz + .tbi,
#         cells_qc.tsv), optional cell metadata, an optional sample yaml and caller yaml.
# Outputs: <out>/ cells.tsv, calls.tsv, pooled_calls.tsv, events.tsv, thresholds.tsv, null_fit.tsv, regions.tsv,
#          (normal: false_calls.tsv, false_events.tsv, expected_false.tsv, null_selection_check.tsv with --null-check),
#          (tumour: clones.tsv, assignments.tsv, clone_segments.tsv, clone_profiles.tsv.gz, reference_pool.txt),
#          scores.tsv.gz (--write-scores), features.tsv.gz (--write-features), result.rds, params.yaml, summary.tsv,
#          session_info.txt (R and package versions), NOTES.md (with the command line of the run);
#          tumour mode with --cdna: cdna_support.tsv (cdna_support(), one row per clone event) and a NOTES line with
#          the realised null rate.

defaults = list(sample = "", mode = "", dir = "", sex = "", events = "", config = "", caller_config = "", cell_meta = "",
                cells = "", null_cells = "auto", multiplets = "", groups = "", control_regions = "", features = "",
                centromeres = "", out = "", tag = "default", cores = 8, write_scores = FALSE, write_features = FALSE,
                no_embedding = FALSE, null_check = FALSE, seed = "", n_draws = "", confirm_null = "", split_pass = "", phasing = "auto",
                phase_span = "", cdna = "")
usage = paste(
  "Single-cell copy-number caller (lasco::call_scn) on one sample.",
  "",
  "Inputs: either --dir + --out (+ --sex), or --config + --sample.",
  "  --dir <path>            extraction directory written by `lasco run` (bins_<tag>.h5ad, by default bins_100kb.h5ad;",
  "                          fragments.tsv.gz + .tbi, cells_qc.tsv)",
  "  --out <dir>             output directory (with --config / --sample: default <outputs.root>/<sample>/caller/<tag>)",
  "  --sex female|male       sample sex (required unless the sample yaml gives it; also F / M, any case)",
  "  --config <yaml>         sample yaml (layout: system.file('extdata', 'sample_template.yaml', package = 'lasco');",
  "                          default: the LASCO_SAMPLE_CONFIG environment variable)",
  "  --sample <key>          sample of the --config yaml (extraction dir, sex, events, type)",
  "  --mode normal|tumour    default: the sample's `type` (tumour / tumor; normal when missing)",
  "  --events <list>         known events, name=region;name=region (e.g. chr5_gain=chr5;20q_gain=chr20:28000000-;",
  "                          0-based half-open, open end = chromosome end); a bare region is named after itself",
  "  --centromeres <tsv>     centromere table (default: the sample yaml's reference.centromeres, else the hg38 table",
  "                          shipped with the package)",
  "  --caller-config <yaml>  caller parameters (default: the package's caller.yaml; its normal: / tumour: blocks are",
  "                          the caller_normal() arguments / tumour-mode options clone_defaults()). Normal mode by",
  "                          default labels per-cell LOH calls by depth (normal: loh_label \"z\", loh_label_q 0.8) and",
  "                          calls per-cell gains by the window rule on chromosome-scale phasing (normal: gain_rule",
  "                          \"auto\"; top level: win_f_gain [0.667, 0.75, 0.8]); the results of earlier versions:",
  "                          loh_label \"score\" and gain_rule \"score\" in the normal: block and win_f_gain: [] in a",
  "                          copy of caller.yaml",
  "  --cell-meta <tsv>       cell + optional qc_pass/cell_type/flat/fold/group/stratum/n_frag (see make_cell_meta();",
  "                          only its cells that pass the cell QC are called, and qc_pass TRUE when it has that column;",
  "                          cell_type 'unknown' = no type)",
  "  --cells <file|list>     cells to call, without cell QC (default: QC pass, and in cell-meta when given)",
  "  --null-cells <x>        auto | features | select | a file or ';' list of null cells",
  "  --multiplets <x>        file (one cell per line, or a table with prob / multiplet / clean_singlet) or ';' list",
  "  --groups <column>       tumour mode: cell-meta column of the pseudobulk orientation groups (e.g. a spatial region)",
  "  --control-regions <tsv> tumour mode: control regions table",
  "  --phasing <x>           auto | chromosome | block | loo | mirrored: block orientation of the allele features",
  "                          (default auto: chromosome-wide phase sets as they are, else loo; normal mode:",
  "                          chromosome-scale phasing recommended, see `lasco hybrid-phase`)",
  "  --features <rds>        precomputed scn_features (skips the feature step)",
  "  --tag <tag>             output tag (with --config / --sample)",
  "  --cores <n>             data.table threads",
  "  --write-scores          also write scores.tsv.gz (large)",
  "  --write-features        also write features.tsv.gz (large)",
  "  --no-embedding          no chromatin embedding (no kNN pools)",
  "  --null-check            normal mode: also run the selection-free check of the per-cell null (null cells selected on",
  "                          odd / even autosomes, exceedances on the other half; about doubles the scoring time)",
  "  --seed <n>              RNG seed (overrides the caller config's seed)",
  "  --n-draws <n>           normal mode: null pool-regions per class for the pooled thresholds (overrides normal: n_draws)",
  "  --confirm-null <x>      tumour mode: matched | generic per-cell confirmation null (overrides tumour: confirm_null)",
  "  --split-pass <x>        tumour mode: FALSE | disagree final clone split pass (overrides tumour: split_pass)",
  "  --phase-span <bp>|auto|off  tumour mode: cap on the phase-set length (overrides the caller config's phase_span,",
  "                          default auto: 1e5 on the chromosomes with chromosome-scale phasing; a number caps every",
  "                          chromosome; off or Inf = no cap; normal mode ignores it)",
  "  --cdna <h5ad>           tumour mode: cDNA allele layer of the same nuclei (alleles_cdna.h5ad of `lasco",
  "                          merge-cdna`, on the SNP VCF of the extraction): also run cdna_support() and write",
  "                          cdna_support.tsv next to clone_segments.tsv",
  "  --version               print the package version and exit",
  "Options take their value as --key value or --key=value; a misspelt, repeated or incomplete option stops the run.",
  sep = "\n")
if (any(commandArgs(trailingOnly = TRUE) %in% c("-h", "--help"))) {
  cat(usage, "\n\noptions (defaults):\n", sep = "")
  for (k in names(defaults)) cat(sprintf("  --%s (default: %s)\n", gsub("_", "-", k), paste(format(defaults[[k]]), collapse = ",")))
  quit(save = "no", status = 0)
}

RLIB = Sys.getenv("RLIB")
if (nzchar(RLIB)) .libPaths(c(RLIB, .libPaths()))
if ("--version" %in% commandArgs(trailingOnly = TRUE)) {
  cat(sprintf("lasco %s\n", utils::packageVersion("lasco")))
  quit(save = "no", status = 0)
}
suppressPackageStartupMessages({ library(lasco); library(data.table) })
fail = function(...) { message("call_scn.R: ", ...); quit(save = "no", status = 1) }
# strict parsing: a flag without its value, a non-number for a number, a repeated or unknown flag stop here
a = tryCatch(cli_args(defaults = defaults, usage = usage, strict = TRUE), error = function(e) fail(conditionMessage(e), "; see --help"))
# options kept as strings (empty = the caller config's value) that must be numbers when given
for (k in c("seed", "n_draws")) {
  if (nzchar(a[[k]]) && !is.finite(suppressWarnings(as.numeric(a[[k]]))))
    fail(sprintf("--%s must be a number, got '%s'", gsub("_", "-", k), a[[k]]))
}
if (nzchar(a$phase_span) && !(tolower(trimws(a$phase_span)) %in% c("auto", "off") || isTRUE(suppressWarnings(as.numeric(a$phase_span)) > 0)))
  fail(sprintf("--phase-span must be a number > 0 (bp; Inf = no cap), auto or off, got '%s'", a$phase_span))
if (!is.finite(a$cores) || a$cores < 0) fail("--cores must be a non-negative number")
t0 = Sys.time()
setDTthreads(as.integer(a$cores))
split_list = function(x) if (!nzchar(x)) NULL else if (file.exists(x)) x else trimws(strsplit(x, ";", fixed = TRUE)[[1]])

# sample yaml: --config, else the LASCO_SAMPLE_CONFIG environment variable (a default yaml for batch wrappers)
cfg = NULL
cfg_file = if (nzchar(a$config)) a$config else Sys.getenv("LASCO_SAMPLE_CONFIG")
if (nzchar(cfg_file)) {
  if (!file.exists(cfg_file)) fail("sample yaml not found: ", cfg_file)
  cfg = read_config(cfg_file)
} else if (nzchar(a$sample)) fail("--sample needs --config <sample yaml>")
s = if (nzchar(a$sample)) cli_sample(cfg, a$sample) else list(name = "sample")
dir = if (nzchar(a$dir)) a$dir else s$dir
if (!length(dir) || !nzchar(dir[1])) fail("give --dir <extraction dir> (or --config + --sample)")
if (!nzchar(a$features)) invisible(tryCatch(bins_file(dir), error = function(e) fail(conditionMessage(e))))
# mode: --mode, else the sample's `type` (trimmed, any case): normal when missing or empty, tumour / tumor, else an error
stype = if (length(s$type) == 1 && !is.na(s$type)) trimws(as.character(s$type)) else ""
if (!nzchar(a$mode) && nzchar(stype) && !tolower(stype) %in% c("normal", "tumour", "tumor"))
  fail(sprintf("sample %s: type '%s' is not normal, tumour or tumor; correct the sample yaml or give --mode normal|tumour",
               s$name, stype))
mode = tolower(trimws(if (nzchar(a$mode)) a$mode else if (nzchar(stype)) stype else "normal"))
if (identical(mode, "tumor")) mode = "tumour"
if (!mode %in% c("normal", "tumour")) fail("--mode must be normal or tumour")
if (nzchar(a$cdna) && mode != "tumour") fail("--cdna needs tumour mode (cDNA support is computed for clone events only)")
if (nzchar(a$cdna) && !file.exists(a$cdna)) fail("--cdna: no cDNA allele layer at ", a$cdna)
if (!a$phasing %in% c("auto", "chromosome", "block", "loo", "mirrored")) fail("--phasing must be auto, chromosome, block, loo or mirrored")
sex = if (nzchar(a$sex)) a$sex else s$sex
if (!is.null(sex)) sex = tryCatch(lasco:::check_sex(sex, "--sex"), error = function(e) fail(conditionMessage(e)))
# events: name=region or a bare region (named after the region, e.g. chr7 -> event|chr7); 0-based half-open coordinates
events = if (nzchar(a$events)) lasco:::parse_event_arg(a$events) else if (!is.null(s$events)) unlist(s$events) else NULL
if (!is.null(events)) invisible(tryCatch(parse_region(events), error = function(e) fail(conditionMessage(e))))
cen = if (nzchar(a$centromeres)) a$centromeres else cfg$reference$centromeres
if (!is.null(cen) && !file.exists(cen)) fail("centromere table not found: ", cen)
if (nzchar(a$caller_config) && !file.exists(a$caller_config)) fail("caller config not found: ", a$caller_config)
params = caller_params(if (nzchar(a$caller_config)) a$caller_config else NULL,
                       overrides = if (nzchar(a$phase_span)) list(phase_span = a$phase_span) else list())
if (nzchar(a$seed)) params$seed = as.numeric(a$seed)
# caller arguments from the flags (over the caller config's normal: / tumour: blocks, merged in call_scn)
caller_args = if (mode == "normal") {
  if (nzchar(a$n_draws)) list(n_draws = as.numeric(a$n_draws)) else list()
} else {
  o = list()
  if (nzchar(a$confirm_null)) o$confirm_null = a$confirm_null
  if (nzchar(a$split_pass)) o$split_pass = if (toupper(a$split_pass) %in% c("TRUE", "FALSE")) as.logical(a$split_pass) else a$split_pass
  if (length(o)) list(opts = o) else list()
}
out = if (nzchar(a$out)) a$out else if (nzchar(a$sample) && length(cfg$outputs$root)) {
  file.path(cfg$outputs$root, s$name, "caller", a$tag)
} else fail("give --out <dir>")

cm = NULL
if (nzchar(a$cell_meta)) {
  cm = fread(a$cell_meta)
  if (!"cell" %in% names(cm)) fail("--cell-meta needs a `cell` column")
  if ("cell_type" %in% names(cm)) cm[cell_type %in% c("unknown", ""), cell_type := NA]
  if ("stratum" %in% names(cm)) cm[, stratum := as.character(stratum)]
  keep = intersect(c("cell", "qc_pass", "cell_type", "flat", "fold", "group", "stratum", "n_frag", a$groups), names(cm))
  cm = cm[, keep, with = FALSE]
}
# --cells bypasses the cell QC; otherwise call_scn() selects the cells of --cell-meta that pass cell_qc() on
# cells_qc.tsv and, when the table has a qc_pass column, have qc_pass TRUE, exactly as the R API does with the same table
cells = split_list(a$cells)
nc = a$null_cells
null_cells = if (nc %in% c("auto", "features", "select")) nc else split_list(nc)
mult = split_list(a$multiplets)
ctrl = if (nzchar(a$control_regions)) fread(a$control_regions) else NULL
cli_log("call_scn: sample ", s$name, ", mode ", mode, ", dir ", dir, ", out ", out)
# --cdna: the SNP tables of the DNA and cDNA allele layers must match; checked before the caller runs
if (nzchar(a$cdna)) invisible(tryCatch(lasco:::cdna_check_inputs(dir, a$cdna), error = function(e) fail(conditionMessage(e))))

# with --features the feature step is skipped: its inputs (sex, centromeres) are not passed
pre = nzchar(a$features)
res = call_scn(dir, mode = mode, cell_meta = cm, cells = cells, sex = if (pre) NULL else sex, events = events, null_cells = null_cells,
               multiplets = mult, control_regions = ctrl, groups = if (nzchar(a$groups)) a$groups else NULL, params = params,
               features = if (pre) a$features else NULL, embedding = !isTRUE(a$no_embedding),
               keep_scores = isTRUE(a$write_scores), null_check = isTRUE(a$null_check), caller_args = caller_args, phasing = a$phasing,
               centromeres = if (pre) NULL else cen)
print(res)
# the command line of the run (arguments as given; quoted where a shell would need it) goes to the run notes / NOTES.md
args = commandArgs(trailingOnly = TRUE)
args = ifelse(grepl("^[A-Za-z0-9_./:=,+@%-]+$", args), args, shQuote(args))
res$notes = c(res$notes, paste("command: Rscript call_scn.R", paste(args, collapse = " ")))
cds = NULL
cdna_err = NULL
if (nzchar(a$cdna)) {
  # a failure here keeps the caller's result: it is written with a note, then the script exits with an error
  cds = tryCatch(cdna_support(res, dir, a$cdna), error = function(e) e)
  if (inherits(cds, "error")) {
    cdna_err = conditionMessage(cds); cds = NULL
    res$notes = c(res$notes, paste("cDNA support failed:", cdna_err))
  } else print(cds)
}
if (!is.null(cds)) {
  nr = cds$null_rates
  res$notes = c(res$notes, sprintf("cDNA support (cdna_support.tsv): %s; realised null rate at alpha %g per tile class: %s",
                                   if (nrow(cds$events)) paste(sprintf("%s %d", names(table(cds$events$outcome)),
                                                                       as.integer(table(cds$events$outcome))), collapse = ", ") else "no events",
                                   cds$params$alpha,
                                   if (nrow(nr)) paste(sprintf("%g Mb %s (%d tiles%s)", nr$null_size / 1e6,
                                                               ifelse(is.na(nr$rate_tested), "NA", sprintf("%.3f", nr$rate_tested)),
                                                               nr$n_tiles, ifelse(nr$established, "", ", not established")),
                                                       collapse = "; ") else "none"))
}
files = write_lasco(res, out, write_scores = isTRUE(a$write_scores), write_features = isTRUE(a$write_features),
                         session_info = TRUE)
if (!is.null(cds)) {
  # after write_lasco() (which clears a cdna_support.tsv of an earlier result): written to a temporary name in the
  # output directory and moved into place, as write_lasco() does; a result without events gives a header-only table
  f_cds = file.path(out, "cdna_support.tsv")
  tmp_cds = file.path(out, sprintf(".cdna_support.tsv.tmp-%d", Sys.getpid()))
  fwrite(cds$events, tmp_cds, sep = "\t")
  if (!file.rename(tmp_cds, f_cds)) {
    unlink(tmp_cds)
    fail("--cdna: could not move cdna_support.tsv into ", out)
  }
  files[["cdna_support.tsv"]] = f_cds
}
if (nzchar(a$cdna) && is.null(cds)) fail("--cdna: cdna_support() failed (the caller's result is written to ", out, "): ", cdna_err)
print(lasco_summary(res))
cli_log("wrote ", length(files), " files to ", out, " (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
