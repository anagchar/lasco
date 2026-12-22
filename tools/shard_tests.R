# shard_tests.R: splits a selection of R test files into shards of about equal run time (the `r-tests` matrix).
# usage (from the repository root):
#   Rscript tools/shard_tests.R <selection> [--times FILE] [--target-min M] [--max-shards N] [--check] [--summary FILE]
# <selection> is what tools/select_tests.R prints: ALL, NONE, or a testthat filter regex such as ^(caller|event-fdr)$,
# matched against the names of the test files in tests/testthat (test-<name>.R) with grepl(), as testthat does.
# Prints one line of JSON on stdout: an array of shards {"name", "filter", "files", "est_min"}, e.g.
#   [{"name": "1-phase-span", "filter": "^(features|phase-span|simulate)$", "files": "features phase-span simulate", "est_min": 8.9}, ...]
# NONE or a selection that matches no test file prints []. name: shard index and its slowest test file; filter: an
# anchored testthat filter for exactly the shard's files (`cli` alone would also run robust-cli-io); files: the names,
# space-separated; est_min: estimated minutes.
# Packing: longest file first, each onto the shard with the least time so far (ties: the lower index). The number of
# shards is ceiling(total time / target), at most --max-shards (default 10) and the number of files, at least 1;
# --target-min defaults to 10. Times come from --times (default tests/test-times.tsv: test_file, seconds; written by
# tools/build_test_map.R --merge); a file missing from it is estimated at the table's median, so a new test file still
# runs. Every run checks that each selected file matches exactly one shard filter and no other file matches any (an
# error otherwise); --check also says so on stderr. --summary appends a Markdown table of the shards to FILE (e.g.
# $GITHUB_STEP_SUMMARY; a summary that cannot be written is only reported). Base R only. Any other error exits non-zero
# and prints nothing on stdout: a failure never reads as [] (nothing to run).

TEST_DIR = "tests/testthat"

usage = "usage: Rscript tools/shard_tests.R <selection> [--times FILE] [--target-min M] [--max-shards N] [--check] [--summary FILE]"

parse_args = function(args) {
  o = list(selection = NULL, times = "tests/test-times.tsv", target_min = 10, max_shards = 10L, check = FALSE,
           summary = NULL)
  i = 1
  while (i <= length(args)) {
    a = args[i]
    if (a %in% c("--times", "--target-min", "--max-shards", "--summary")) {
      if (i == length(args)) stop(a, " needs a value\n", usage)
      v = args[i + 1]
      if (a == "--times") o$times = v
      if (a == "--summary") o$summary = v
      if (a == "--target-min") {
        o$target_min = suppressWarnings(as.numeric(v))
        if (is.na(o$target_min) || o$target_min <= 0) stop("--target-min takes a positive number")
      }
      if (a == "--max-shards") {
        o$max_shards = suppressWarnings(as.integer(v))
        if (is.na(o$max_shards) || o$max_shards < 1) stop("--max-shards takes a positive integer")
      }
      i = i + 2
    } else if (a == "--check") {
      o$check = TRUE
      i = i + 1
    } else if (startsWith(a, "--")) {
      stop("unknown option ", a, "\n", usage)
    } else {
      if (!is.null(o$selection)) stop("more than one selection\n", usage)
      o$selection = a
      i = i + 1
    }
  }
  if (is.null(o$selection) || !nzchar(o$selection)) stop(usage)
  o
}

# test file names as testthat sees them (testthat:::find_test_scripts and context_name)
test_names = function(dir = TEST_DIR) {
  if (!dir.exists(dir)) stop("no ", dir, ": run from the repository root")
  f = list.files(dir, pattern = "^test.*\\.[rR]$")
  sort(sub("^test[-_]?", "", sub("\\.[rR]$", "", f)), method = "radix")
}

select_names = function(selection, names) {
  if (selection == "ALL") return(names)
  if (selection == "NONE") return(character())
  names[grepl(selection, names)]
}

# estimated seconds per name; unknown names get the median of the table
estimate = function(names, times_file) {
  tab = if (file.exists(times_file)) read.delim(times_file, colClasses = "character", check.names = FALSE,
                                                na.strings = character()) else NULL
  if (!is.null(tab) && !all(c("test_file", "seconds") %in% names(tab)))
    stop(times_file, " needs the columns test_file and seconds")
  known = if (is.null(tab)) numeric() else setNames(suppressWarnings(as.numeric(tab$seconds)), tab$test_file)
  known = known[!is.na(known)]
  fallback = if (length(known)) median(known) else 60
  sec = unname(known[names])
  unknown = is.na(sec)
  sec[unknown] = fallback
  list(seconds = setNames(sec, names), unknown = names[unknown], fallback = fallback, have_table = !is.null(tab))
}

re_escape = function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)

pack = function(sec, target_min, max_shards) {
  n = length(sec)
  if (!n) return(list())
  k = max(1L, min(as.integer(max_shards), n, as.integer(ceiling(sum(sec) / (target_min * 60)))))
  ord = order(-sec, names(sec), method = "radix")
  load = numeric(k)
  members = vector("list", k)
  for (j in ord) {
    s = which.min(load)  # the first of the lightest
    load[s] = load[s] + sec[[j]]
    members[[s]] = c(members[[s]], names(sec)[j])
  }
  lapply(seq_len(k), function(s) {
    m = members[[s]]  # in packing order: the first is the slowest
    files = sort(m, method = "radix")
    list(name = paste0(s, "-", m[1]), filter = paste0("^(", paste(re_escape(files), collapse = "|"), ")$"),
         files = files, est_min = round(load[s] / 60, 1))
  })
}

# each selected name matches the filter of its own shard and no other; unselected names match none
check_shards = function(shards, names, selected) {
  for (nm in names) {
    hit = which(vapply(shards, function(s) grepl(s$filter, nm), logical(1)))
    own = which(vapply(shards, function(s) nm %in% s$files, logical(1)))
    if (nm %in% selected) {
      if (length(own) != 1) stop(sprintf("test file %s is in %d shards", nm, length(own)))
      if (!identical(hit, own)) stop(sprintf("test file %s matches the filters of shards %s, it is in shard %d",
                                             nm, paste(hit, collapse = ", "), own))
    } else {
      if (length(own)) stop(sprintf("test file %s is not selected but is in shard %s", nm, paste(own, collapse = ", ")))
      if (length(hit)) stop(sprintf("test file %s is not selected but matches the filter of shard %s",
                                    nm, paste(hit, collapse = ", ")))
    }
  }
  invisible(TRUE)
}

json_str = function(x) {
  if (grepl("[[:cntrl:]]", x)) stop("control character in ", deparse(x))
  paste0("\"", gsub("\"", "\\\"", gsub("\\", "\\\\", x, fixed = TRUE), fixed = TRUE), "\"")
}

to_json = function(shards) {
  obj = vapply(shards, function(s) sprintf("{\"name\": %s, \"filter\": %s, \"files\": %s, \"est_min\": %s}",
                                            json_str(s$name), json_str(s$filter), json_str(paste(s$files, collapse = " ")),
                                            sprintf("%.1f", s$est_min)), character(1))
  paste0("[", paste(obj, collapse = ", "), "]")
}

summary_md = function(o, shards, n_all, est) {
  n_sel = sum(lengths(lapply(shards, `[[`, "files")))
  out = c("## R test shards", "")
  if (!length(shards)) {
    out = c(out, sprintf("Selection `%s`: no test file to run.", o$selection))
  } else {
    out = c(out, sprintf("Selection `%s`: %d of %d test files in %d shard%s (target %s min, at most %d shards; times from `%s`).",
                         o$selection, n_sel, n_all, length(shards), if (length(shards) == 1) "" else "s",
                         format(o$target_min), o$max_shards, o$times), "",
            "| shard | test files | est. min |", "|---|---|---:|",
            vapply(shards, function(s) sprintf("| %s | %s | %.1f |", s$name, paste(s$files, collapse = ", "), s$est_min),
                   character(1)))
    unk = intersect(est$unknown, unlist(lapply(shards, `[[`, "files")))
    if (length(unk))
      out = c(out, "", sprintf("Not in `%s`, estimated at the median (%.1f s): %s", o$times, est$fallback,
                               paste0("`", unk, "`", collapse = ", ")))
  }
  c(out, "")
}

main = function(args) {
  o = parse_args(args)
  names = test_names()
  if (any(grepl("[[:space:]]", names))) stop("a test file name contains white space: ", paste(names[grepl("[[:space:]]", names)], collapse = ", "))
  selected = select_names(o$selection, names)
  est = estimate(selected, o$times)
  if (!est$have_table) message(o$times, " not found: every test file is estimated at ", est$fallback, " s")
  if (length(est$unknown))
    message(sprintf("not in %s, estimated at the median (%.1f s): %s", o$times, est$fallback, paste(est$unknown, collapse = ", ")))
  if (o$selection != "NONE" && !length(selected)) message("the selection matches no test file: ", o$selection)
  shards = pack(est$seconds, o$target_min, o$max_shards)
  check_shards(shards, names, selected)
  if (o$check) message(sprintf("check: %d selected test files, each in exactly one of %d shard filters; the other %d match none",
                               length(selected), length(shards), length(names) - length(selected)))
  writeLines(to_json(shards))
  # the shards are printed: a summary that cannot be written is only reported
  if (!is.null(o$summary)) tryCatch(cat(summary_md(o, shards, length(names), est), file = o$summary, sep = "\n", append = TRUE),
                                    error = function(e) message("could not write the summary: ", conditionMessage(e)),
                                    warning = function(w) message("could not write the summary: ", conditionMessage(w)))
}

tryCatch(main(commandArgs(trailingOnly = TRUE)), error = function(e) {
  message("shard_tests.R: ", conditionMessage(e))
  quit(save = "no", status = 1)
})
