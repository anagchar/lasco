# select_tests.R: the R test files a pull request needs to run, from the functions it changes and tests/test-map.tsv.
# usage (from the repository root): Rscript tools/select_tests.R <base-ref> [--summary FILE]
# Compares <base-ref>...HEAD (from their merge base; the working tree is not read except tests/ and R/ for grepping)
# and prints one line on stdout: ALL, NONE, or a testthat filter regex such as ^(caller|event-fdr)$. Messages go to
# stderr, with a GitHub `::warning::` line per changed function that no test file runs. --summary appends a Markdown
# account of the decision to FILE (e.g. $GITHUB_STEP_SUMMARY). Base R and git only. Any error prints ALL.
# Rules, per changed file:
#   R/<x>.R                top-level functions whose lines a hunk touches (head side for added lines, base side for
#                          removed ones, so removed and renamed functions count): every test file the map lists for
#                          them. A hunk in top-level code outside functions: every test file the map lists for that R
#                          file, plus those of the functions that use a changed top-level name. Comment and blank
#                          lines outside functions select nothing. A changed function absent from the map that exists
#                          on the base side means the map is stale: ALL. A function no test file runs (new, or an
#                          empty test_file in the map) is reported as not covered and selects nothing.
#   tests/testthat/test-<x>.R           that test file (deleted ones are ignored)
#   tests/testthat/_snaps/<x>[.md|/]    test file <x> (its snapshots)
#   inst/scripts/<x>                    test files whose text contains "<x>" (quoted); none: ALL
#   inst/config/**, inst/extdata/**     test files whose text contains the file name, and the test files of R functions
#                                       that name it; none: ALL
#   ALL: DESCRIPTION, NAMESPACE, R/lasco-package.R, anything else under R/, tests/testthat.R, other files under
#        tests/testthat/ (helpers, setup, fixtures), tests/test-map.tsv, tools/select_tests.R, tools/shard_tests.R,
#        tools/build_test_map.R, tools/tests/** (the selector's and the sharder's own tests),
#        .github/workflows/check.yaml, src/**
#   anything else (documentation, python/, man/, vignettes/, README, tests/test-times.tsv and
#   tests/coverage-summary.tsv) selects nothing on its own: tests/test-times.tsv only changes how tools/shard_tests.R
#   packs the selected files into shards.
# A selection also runs the test files that the map does not know (added after the map was built).

MAP_FILE = "tests/test-map.tsv"
TEST_DIR = "tests/testthat"
ALL_FILES = c("DESCRIPTION", "NAMESPACE", "R/lasco-package.R", "tests/testthat.R", MAP_FILE, "tools/select_tests.R",
              "tools/shard_tests.R", "tools/build_test_map.R", ".github/workflows/check.yaml")

# ---- git and parsing -----------------------------------------------------------------------------------------------------

git = function(args) {
  err = tempfile()
  on.exit(unlink(err))
  out = suppressWarnings(system2("git", shQuote(args), stdout = TRUE, stderr = err))
  st = attr(out, "status")
  if (!is.null(st) && st != 0) stop("git ", paste(args, collapse = " "), ": ", paste(readLines(err), collapse = " "))
  out
}

# top-level expressions of an R file: name (assignments), first and last line, whether it defines a function
top_level = function(lines) {
  ex = parse(text = lines, keep.source = TRUE)
  out = data.frame(name = character(), first = integer(), last = integer(), is_fun = logical())
  if (!length(ex)) return(list(defs = out, pd = NULL))
  sr = attr(ex, "srcref")
  rows = lapply(seq_along(ex), function(i) {
    e = ex[[i]]
    name = NA_character_
    is_fun = FALSE
    if (is.call(e) && length(e) == 3 && (identical(e[[1]], as.name("=")) || identical(e[[1]], as.name("<-")))) {
      if (is.name(e[[2]]) || is.character(e[[2]])) name = as.character(e[[2]])
      is_fun = is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))
    }
    data.frame(name = name, first = sr[[i]][1], last = sr[[i]][3], is_fun = is_fun)
  })
  list(defs = do.call(rbind, c(list(out), rows)), pd = getParseData(ex))
}

# the top-level expression holding each line (row index into defs; NA: comment or blank line between expressions)
enclosing = function(defs, lines) {
  vapply(lines, function(l) {
    i = which(defs$first <= l & defs$last >= l)
    if (length(i)) i[1] else NA_integer_
  }, integer(1))
}

# hunks of `git diff -U0`: changed line numbers on the base side and on the head side
hunks = function(mb, path) {
  d = git(c("diff", "-U0", "--no-renames", "--no-color", "--no-ext-diff", mb, "HEAD", "--", path))
  h = grep("^@@ ", d, value = TRUE)
  m = regmatches(h, regexec("^@@ -([0-9]+)(,([0-9]+))? \\+([0-9]+)(,([0-9]+))? @@", h))
  side = function(start, n) {
    n = if (nzchar(n)) as.integer(n) else 1L  # an omitted count means one line; 0: no lines on this side
    if (n > 0) seq(as.integer(start), length.out = n) else integer()
  }
  list(base = unlist(lapply(m, function(x) side(x[2], x[4]))), head = unlist(lapply(m, function(x) side(x[5], x[7]))))
}

# ---- selection -----------------------------------------------------------------------------------------------------------

select_tests = function(base_ref) {
  st = new.env()
  st$all = character()        # reasons to run every test file
  st$sel = list()             # test file -> reasons
  st$uncovered = character()  # changed functions no test file runs
  st$warn = character()       # ::warning:: lines
  add = function(tests, reason) for (t in unique(tests[nzchar(tests)])) st$sel[[t]] = unique(c(st$sel[[t]], reason))
  go_all = function(reason) st$all = c(st$all, reason)

  mb = tryCatch(git(c("merge-base", base_ref, "HEAD"))[1], error = function(e) NULL)
  if (is.null(mb)) {
    go_all(sprintf("no merge base of `%s` and HEAD (shallow clone or unknown ref)", base_ref))
    return(st)
  }
  ns = git(c("diff", "--name-status", "--no-renames", mb, "HEAD"))
  ns = do.call(rbind, lapply(strsplit(ns, "\t", fixed = TRUE), function(x) data.frame(status = substr(x[1], 1, 1), path = x[2])))
  if (is.null(ns)) return(st)
  # without a map, changed R files run everything
  have_map = file.exists(MAP_FILE)
  map = if (have_map) read.delim(MAP_FILE, colClasses = "character", na.strings = character(), check.names = FALSE)
        else data.frame(r_file = character(), `function` = character(), test_file = character(), check.names = FALSE)
  if (!have_map && any(grepl("^R/[^/]+\\.R$", ns$path) & !ns$path %in% ALL_FILES))
    go_all(sprintf("an R file changed and there is no `%s`", MAP_FILE))
  head_tests = sub("^test-(.*)\\.R$", "\\1", list.files(TEST_DIR, pattern = "^test-.*\\.R$"))
  test_text = vapply(head_tests, function(t) paste(readLines(file.path(TEST_DIR, paste0("test-", t, ".R")), warn = FALSE),
                                                   collapse = "\n"), character(1))

  # parsed R files, cached: side "base" (merge base) or "head" (HEAD)
  parsed = new.env()
  parse_side = function(side, path) {
    key = paste(side, path)
    if (is.null(parsed[[key]])) {
      lines = git(c("show", paste0(if (side == "base") mb else "HEAD", ":", path)))
      parsed[[key]] = c(top_level(lines), list(lines = lines))
    }
    parsed[[key]]
  }
  r_files = function(side) grep("^R/[^/]+\\.R$", git(c("ls-tree", "-r", "--name-only", if (side == "base") mb else "HEAD", "R")),
                                value = TRUE)
  base_functions = function() {
    if (is.null(parsed$base_fns)) parsed$base_fns = c("", unlist(lapply(r_files("base"), function(f) {
      d = parse_side("base", f)$defs
      d$name[d$is_fun]
    })))
    parsed$base_fns
  }
  tests_of_function = function(fn, file, why) {
    if (!have_map) return(invisible())  # already ALL
    rows = map[map[["function"]] == fn, ]
    if (!nrow(rows)) {
      if (fn %in% base_functions()) go_all(sprintf("`%s()` (%s) is not in `%s` but exists on the base: the map is stale", fn, file, MAP_FILE))
      else note_uncovered(sprintf("`%s()` in %s (new)", fn, file), file, sprintf("%s() is new and no test file runs it", fn))
    } else if (!any(nzchar(rows$test_file))) {
      note_uncovered(sprintf("`%s()` in %s", fn, file), file, sprintf("%s() changed, but no test file runs it", fn))
    } else add(rows$test_file, why)
  }
  note_uncovered = function(entry, file, msg) {
    st$uncovered = unique(c(st$uncovered, entry))
    st$warn = unique(c(st$warn, sprintf("::warning file=%s::%s", file, msg)))
  }
  # test files of the head functions whose code uses a symbol or names a file
  users = function(match_line, what) {
    for (f in r_files("head")) {
      p = parse_side("head", f)
      ls = match_line(p)
      if (!length(ls)) next
      i = unique(enclosing(p$defs, ls))
      i = i[!is.na(i) & p$defs$is_fun[i]]
      for (fn in p$defs$name[i]) tests_of_function(fn, f, sprintf("`%s()` in %s uses %s", fn, f, what))
    }
  }

  for (k in seq_len(nrow(ns))) {
    s = ns$status[k]
    p = ns$path[k]
    b = basename(p)
    snap = sub("^tests/testthat/_snaps/([^/.]+).*$", "\\1", p)
    if (snap != p && snap %in% head_tests) {
      add(snap, "snapshot changed")
    } else if (p %in% ALL_FILES || grepl("^(src|tools/tests)/", p) || (grepl("^R/", p) && !grepl("^R/[^/]+\\.R$", p)) ||
        (grepl("^tests/testthat/", p) && !grepl("^tests/testthat/test-[^/]+\\.R$", p))) {
      go_all(sprintf("`%s` changed", p))
    } else if (grepl("^R/[^/]+\\.R$", p)) {
      h = hunks(mb, p)
      for (side in c("base", "head")) {
        ls = h[[side]]
        if (!length(ls)) next
        pr = tryCatch(parse_side(side, p), error = function(e) e)
        if (inherits(pr, "error")) {
          go_all(sprintf("`%s` does not parse on the %s side", p, side))
          next
        }
        i = enclosing(pr$defs, ls)
        i = unique(i[!is.na(i)])  # lines outside every top-level expression are comments or blank
        for (j in i[pr$defs$is_fun[i]]) tests_of_function(pr$defs$name[j], p, sprintf("`%s()` in %s", pr$defs$name[j], p))
        top = i[!pr$defs$is_fun[i]]
        if (length(top)) {
          file_tests = map$test_file[map$r_file == p]
          add(file_tests, sprintf("top-level code in %s", p))
          names_changed = setdiff(pr$defs$name[top], NA)
          for (nm in names_changed) users(function(q) q$pd$line1[q$pd$token == "SYMBOL" & q$pd$text == nm], sprintf("`%s`", nm))
          if (have_map && !any(nzchar(file_tests)) && !length(names_changed))
            note_uncovered(sprintf("top-level code in %s", p), p, "top-level code changed, but no test file runs this file")
        }
      }
    } else if (grepl("^tests/testthat/test-[^/]+\\.R$", p)) {
      if (s != "D") add(sub("^test-(.*)\\.R$", "\\1", b), "test file changed")
    } else if (grepl("^inst/scripts/", p)) {
      hit = head_tests[grepl(paste0("\"", b, "\""), test_text, fixed = TRUE)]
      if (length(hit)) add(hit, sprintf("runs `%s`", p)) else go_all(sprintf("`%s` changed and no test file names it", p))
    } else if (grepl("^inst/(config|extdata)/", p)) {
      n0 = length(st$sel)
      hit = head_tests[grepl(b, test_text, fixed = TRUE)]
      add(hit, sprintf("names `%s`", b))
      users(function(q) grep(b, q$lines, fixed = TRUE), sprintf("`%s`", b))
      if (!length(hit) && length(st$sel) == n0) go_all(sprintf("`%s` changed and no test file or tested function names it", p))
    }
  }

  # test files added after the map was built: run them with any selection
  if (length(st$sel) && have_map) {
    known = unique(map$test_file)
    for (t in setdiff(head_tests, known)) add(t, sprintf("not in `%s` (newer than the map)", MAP_FILE))
    gone = setdiff(names(st$sel), head_tests)
    st$sel[gone] = NULL
  }
  st
}

# ---- output ------------------------------------------------------------------------------------------------------------

re_escape = function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)

decide = function(st) {
  if (length(st$all)) return("ALL")
  if (!length(st$sel)) return("NONE")
  paste0("^(", paste(re_escape(sort(names(st$sel), method = "radix")), collapse = "|"), ")$")
}

summary_md = function(st, decision, n_tests) {
  out = c("## R test selection", "")
  if (decision == "ALL") {
    out = c(out, "All R test files run:", "", paste0("- ", unique(st$all)))
  } else if (decision == "NONE") {
    out = c(out, "No R test file runs: the changes touch no R code, test, script or package data.")
  } else {
    tests = sort(names(st$sel), method = "radix")
    out = c(out, sprintf("%d of %d R test files run: `%s`", length(tests), n_tests, decision), "",
            "| test file | selected because |", "|---|---|",
            vapply(tests, function(t) sprintf("| %s | %s |", t, paste(st$sel[[t]], collapse = "; ")), character(1)))
  }
  if (length(st$uncovered))
    out = c(out, "", "Changed code that no test file runs:", "", paste0("- ", sort(st$uncovered, method = "radix")))
  c(out, "")
}

main = function(args) {
  i = match("--summary", args)
  summary_file = if (!is.na(i)) args[i + 1] else NULL
  rest = if (!is.na(i)) args[-c(i, i + 1)] else args
  st = tryCatch({
    if (length(rest) != 1 || anyNA(rest)) stop("usage: Rscript tools/select_tests.R <base-ref> [--summary FILE]")
    select_tests(rest[1])
  }, error = function(e) {
    s = new.env()
    s$all = sprintf("the selection failed (%s)", conditionMessage(e))
    s$sel = list()
    s$uncovered = character()
    s$warn = character()
    s
  })
  decision = decide(st)
  for (w in st$warn) message(w)
  if (length(st$all)) message("ALL: ", paste(unique(st$all), collapse = "; "))
  writeLines(decision)
  if (!is.null(summary_file) && !is.na(summary_file)) tryCatch({
    n_tests = length(list.files(TEST_DIR, pattern = "^test-.*\\.R$"))
    cat(summary_md(st, decision, n_tests), file = summary_file, sep = "\n", append = TRUE)
  }, error = function(e) message("could not write the summary: ", conditionMessage(e)),
     warning = function(w) message("could not write the summary: ", conditionMessage(w)))
}

main(commandArgs(trailingOnly = TRUE))
