# test-clones-sims.R: tumour mode (R/clones_*.R) on the cached simulations other than sim_tum2: sim_norm_f (normal
# tissue: no over-splitting), sim_tum3 (the confirmation null refitted on the reference pool, matched null), sim_tum4
# (the disagreement split) and sim_tri (a near-triploid tumour), and the clone baseline (ploidy) fit on hand-made
# profiles. The caller input is built from a simulation by clone_sim_input() (helper-caller.R: model depth, molecule
# votes, all-cell leave-one-out orientation); results are cached in caller_test_cache (clone_cached(), helper-clones.R).
# The hand-made unit tests and sim_tum2: test-clones-tum2.R.

# ---- sim_norm_f: no over-splitting -------------------------------------------------------------------

norm_input = function() clone_cached("clones_norm_input", function() clone_sim_input(sim_norm_f, null_types = c("epi", "fib", "imm")))

test_that("normal tissue (sim_norm_f) is one clone", {
  # as caller_tumour: discovery on one half of the molecule votes, the merge test on the other half
  inp = norm_input()
  cells = inp$cells$cell
  vs = split_votes(inp$votes, 0.5, seed = 1)
  expect_equal(sum(vs$disc$nA) + sum(vs$test$nA), sum(inp$votes$nA))
  X = clone_feature_matrix(inp$features, rho = inp$null_fit$rho, votes = vs$disc, atoms = inp$atoms, regions = inp$regions,
                           cells = cells, keep_orient = character())
  disc = discover_clones(X)
  expect_gt(length(unique(disc$leaves)), 1)
  expect_true(all(table(disc$leaves) >= 20))
  cd = contrast_data(inp$features, vs$test, inp$atoms, inp$regions, cells)
  mc = merge_clones(inp$features, NULL, inp$atoms, inp$regions, disc$leaves, disc, rho = inp$null_fit$rho, cells = cells, cdata = cd)
  expect_length(unique(mc$clones), 1)
})

test_that("the split test keeps its budget on random splits of normal cells (5-run proxy)", {
  # Proxy for "< 1 false split in 20 runs": five random 60 / 60 splits of sim_norm_f singlets, each tested
  # with the full 200-permutation null (no early stop); at q = 0.999 a false split is expected 0.005 times.
  inp = norm_input()
  cd = contrast_data(inp$features, inp$votes, inp$atoms, inp$regions, inp$cells$cell)
  sing = which(!sim_norm_f$truth$cells$multiplet)
  res = rbindlist(lapply(1:5, function(r) {
    set.seed(100 + r)
    a = sample(sing, 60); b = sample(setdiff(sing, a), 60)
    split_test(cd, a, b, inp$null_fit$rho, n_perm = 200, seed = r, early = FALSE)
  }))
  expect_equal(sum(res$differ), 0)
  expect_true(all(res$n_perm == 200))
})

# ---- sim_tum3: the confirmation null refitted on the reference pool, matched null --------------------------------
# sim_tum2's clones at half the depth with an attenuated allele signal (clone a ~ 0.7). The input rho is inflated 10x,
# as in tumour samples, where call_scn fits it on copy-number-flat cells that partly carry tumour haplotypes.
# 5 Mb control pieces: sim_tum3 has two (chr2 0-10 Mb, chr8 0-15 Mb), none at the default 20 Mb. tum3_input(),
# tum3_inflated(), tum3_run(): helper-clones.R.

tum3_map = function(res) {
  a = merge(res$assignments, sim_truth(sim_tum3), by = "cell")[mult == FALSE]
  a[, .N, by = .(clone, type)][order(-N)][!duplicated(clone)]
}
tum3_conf = function(res, type_, ch) {
  x = merge(res$calls[level == "cell" & chrom == ch], sim_truth(sim_tum3), by = "cell")[type == type_ & mult == FALSE]
  mean(x$source == "confirmed")
}

test_that("sim_tum3: attenuated clone allele signal; ref_null = \"none\" keeps the input fits; the generic null has no hyp rows", {
  inp = tum3_inflated()
  res = tum3_run("generic", list(confirm_null = "generic"))                        # default is now matched
  map = tum3_map(res)
  kA = map[type == "cloneA", clone]
  expect_length(kA, 1)
  expect_gte(res$clones[clone == kA, a], 0.55)
  expect_lte(res$clones[clone == kA, a], 0.85)
  expect_equal(res$segments[clone == kA & chrom == "chr21" & start <= 10e6 & end > 10e6, state], "2:1")
  expect_equal(res$null_fit$rho_confirm, inp$null_fit$rho)
  expect_identical(res$null_fit$tpar_confirm, inp$null_fit$tpar)
  expect_null(res$null_fit$confirm_null)
  expect_false("hyp" %in% names(res$thresholds))
})

test_that("ref_null refits rho on the reference pool; the matched null confirms more clone gains within budget", {
  inp = tum3_input()
  res0 = tum3_run("generic", list(confirm_null = "generic"))
  res = tum3_run("rho_matched", list(ref_null = "rho", confirm_null = "matched"))
  # the refit is after assignment: clones and assignments are those of the default run
  expect_equal(res$assignments[, .(cell, clone, posterior)], res0$assignments[, .(cell, clone, posterior)])
  expect_equal(res$segments, res0$segments)
  # rho refitted on the pool's clone-oriented piece votes: the 10x inflation is gone (the simulator has no allelic
  # overdispersion beyond the binomial, so the clean fit, ~5e-4, and the refit are both ~0 and their ratio is noise)
  rc = res$null_fit$rho_confirm
  expect_true(is.finite(rc))
  expect_lt(rc, 2 * inp$null_fit$rho)
  expect_true(is.finite(res$null_fit$rho_pool_features))
  expect_lt(res$null_fit$rho_pool_features, 2 * inp$null_fit$rho)
  expect_true(any(grepl("confirmation rho refitted", res$notes)))
  # matched thresholds: one per clone hypothesis (x stratum), every cell call has a finite threshold
  check_thresholds(res$thresholds)
  expect_true("hyp" %in% names(res$thresholds))
  cc = res$calls[level == "cell"]
  expect_true(all(is.finite(cc$thr)))
  expect_equal(cc$called, cc$score > pmax(cc$thr, 0))              # the calling rule: above the threshold and 0
  hy = res$thresholds$hyp
  expect_setequal(sub("\\|.*", "", hy), unique(res$segments[label != "neutral", clone]))
  # chr21 2:1 (f ~ 0.61) in cloneA: more confirmed than with the generic null on the inflated rho; other events kept
  expect_gte(tum3_conf(res, "cloneA", "chr21") - tum3_conf(res0, "cloneA", "chr21"), 0.05)
  for (ch in c("chr22", "chr2", "chr1")) expect_gte(tum3_conf(res, "cloneB", ch), 0.95)
  expect_gte(tum3_conf(res, "cloneA", "chr8"), 0.95)
  # held-out (fold-CV) false confirmations of the matched null
  cn = res$null_fit$confirm_null
  expect_true(all(c("hyp", "kind", "n_null", "n_called", "per_1000") %in% names(cn)))
  expect_setequal(cn[hyp != "all", unique(hyp)], hy)
  expect_gt(cn[hyp == "all" & kind == "control", n_null], 1000)
  expect_lte(cn[hyp == "all" & kind == "all", per_1000], 3)
  expect_lte(cn[hyp == "all" & kind == "control", per_1000], 5)
  # null_fit.tsv carries the confirmation fits
  nf = null_fit_table(res$null_fit)
  expect_equal(nf[kind == "allelic_rho_confirm", rho], rc)
  expect_gt(nrow(nf[kind == "depth_t_confirm"]), 0)
})

# ---- sim_tum4: the disagreement split (split_pass = "disagree") ------------------------------------------------------
# sim_tum2's clones plus cloneC (cloneB with chr21 1:0 instead of 2:0, same haplotype: a depth-only difference: a loss
# subclone inside a CN-LOH clone) and cloneD (cloneA with chr21 3:0 instead of 2:1: an LOH gain). At the defaults the
# allele-driven discovery separates cloneD from cloneA but keeps cloneB and cloneC together.

tum4_input = function() clone_cached("clones_tum4_input", function() clone_sim_input(sim_tum4))
tum4_run = function(name, opts = list()) clone_cached(paste0("clones_tum4_", name), function()
  caller_tumour(tum4_input(), opts = opts, verbose = FALSE))
tum4_sing = function(res) merge(res$assignments, sim_truth(sim_tum4), by = "cell")[mult == FALSE]
tum4_chr21 = function(res) {
  a = tum4_sing(res)
  map = a[, .N, by = .(type, clone)][order(-N)][!duplicated(type)]
  map[, state := vapply(clone, function(k) res$segments[clone == k & chrom == "chr21" & start <= 15e6 & end > 15e6, state][1], "")]
  stats::setNames(map$state, map$type)
}

test_that("split_alt_states: one copy apart; depth-only alternatives only next to <= 2 copies", {
  expect_setequal(split_alt_states("2:0")$state, c("1:0", "3:0", "1:1", "2:1"))
  expect_true(all(c("3:0", "4:0") %in% split_alt_states("3:1")$state))
  expect_false("2:1" %in% split_alt_states("3:1")$state)             # same depth step between amplified states, f 0.67 vs 0.75
  expect_false("3:0" %in% split_alt_states("4:0")$state)             # amplicon depth: 4:0 vs 3:0 is not a subclone
  expect_true("2:0" %in% split_alt_states("1:0")$state)
  expect_equal(nrow(split_alt_states("9:9")), 0)
  expect_identical(clone_defaults()$split_pass, FALSE)
})

test_that("split_disagree splits merged clones on the chr21 state they disagree on, not on the shared amplicon", {
  inp = tum4_input()
  cells = inp$cells$cell
  tr = sim_truth(sim_tum4)[mult == FALSE]
  # truth-merged clones: K1 = cloneB + cloneC (chr21 2:0 / 1:0), K2 = cloneA + cloneD (chr21 2:1 / 3:0), N = normal
  grp = c(cloneB = "K1", cloneC = "K1", cloneA = "K2", cloneD = "K2", normal = "N")
  members = tr[, .(cell, clone = grp[type])]
  ref = members[clone == "N", cell]
  vs = split_votes(inp$votes, 0.5, seed = 1); ws = split_win(inp$win, 0.5, seed = 1)
  cd = contrast_data(half_depth_features(clone_input(inp), ws$test, c("arm", "20Mb")), vs$test, inp$atoms, inp$regions, cells)
  prof = clone_profiles(inp$win, inp$votes, inp$atoms, members, ref_cells = ref, cells = cells, rho = inp$null_fit$rho,
                        allelic_chroms = setdiff(unique(inp$regions$chrom), c("chrX", "chrY")), haploid = c("chrX", "chrY"))
  fit = fit_clone_states(prof, lasco:::tumour_grid(clone_defaults()))   # the caller's grid
  sg = segment_clone(fit)
  sp = split_disagree(members[clone != "N"], sg[clone != "N"], fit$par, inp, ws$disc, vs$disc, cd, win_test = ws$test,
                      votes_test = vs$test, ref_cells = ref, seed = 1)
  tt = sp$tests
  expect_true(all(c("clone", "region", "state", "alt", "contra", "sep", "p", "differ", "state_a", "state_b", "split", "outcome") %in% names(tt)))
  expect_equal(sort(tt[split == TRUE, clone]), c("K1", "K2"))
  expect_true(all(tt[split == TRUE, chrom] == "chr21"))
  expect_false(any(tt[chrom == "chr8", split]))                     # the shared 3:1 amplicon is never split
  # each split separates the two truth clones (the proposal is made on the discovery halves: part purity >= 0.8, the
  # caller's EM round after the pass reassigns on all molecules) and the re-fitted parts differ on chr21
  m = merge(sp$members, tr[, .(cell, type)], by = "cell")
  pur = m[clone != "N", .(purity = max(table(type)) / .N, type = names(which.max(table(type)))), by = clone]
  expect_equal(nrow(pur), 4)
  expect_true(all(pur$purity >= 0.8))
  expect_setequal(pur$type, c("cloneA", "cloneB", "cloneC", "cloneD"))
  expect_true(all(tt[split == TRUE, state_a != state_b]))
  expect_setequal(c(tt[clone == "K1" & split == TRUE, c(state_a, state_b)]), c("2:0", "1:0"))
  # ranked by contradiction: the applied candidates are the clones' most contradicted segments
  expect_true(all(tt[split == TRUE, rank] <= 2))
})

test_that("caller_tumour(split_pass = \"disagree\") separates the chr21 subclones of sim_tum4; the default is unchanged", {
  r0 = tum4_run("default")
  r1 = tum4_run("disagree", list(split_pass = "disagree"))
  # the default: cloneB and cloneC (depth-only chr21 difference) share a clone, no split pass ran
  s0 = tum4_sing(r0)
  expect_lt(clone_ari(s0$clone, s0$type), 0.9)
  expect_null(r0$null_fit$clones$split_tests)
  r0f = tum4_run("false", list(split_pass = FALSE))
  for (nm in c("assignments", "segments", "calls", "clones", "thresholds", "null_fit")) expect_identical(r0f[[nm]], r0[[nm]])
  # disagreement split: both pairs separate, with their chr21 states
  s1 = tum4_sing(r1)
  expect_gte(clone_ari(s1$clone, s1$type), 0.9)
  st = tum4_chr21(r1)
  expect_equal(unname(st[c("cloneA", "cloneB", "cloneC", "cloneD")]), c("2:1", "2:0", "1:0", "3:0"))
  expect_equal(length(unique(s1[, .N, by = .(type, clone)][order(-N)][!duplicated(type), clone])), 5)
  tt = r1$null_fit$clones$split_tests
  expect_true(any(tt$split))
  expect_true(all(tt[split == TRUE, chrom] == "chr21"))
  expect_true(all(tt[split == TRUE, separate] %in% TRUE))
  # the doublet-like rate does not rise
  expect_lte(mean(r1$assignments$doublet_like), mean(r0$assignments$doublet_like) + 0.02)
  check_segments(r1$segments)
  check_calls(r1$calls)
  check_thresholds(r1$thresholds)
})

# ---- clone baseline (ploidy) fit: fit_clone_states(baseline = "fit"), the baseline grid, sim_tri ------------------
# fake_profile_b(), tri_states(): helper-clones.R

seg_at = function(seg, ch, pos) seg[chrom == ch & start <= pos & end > pos]

test_that("cn_grid(baseline): every allelic state up to max_cn, prior centred on the baseline and normalised; diploid labels", {
  g = cn_grid(7, baseline = 3)
  expect_true(all(c("1:1", "2:1", "2:2", "3:0", "3:3", "4:2", "5:0") %in% g$state))
  expect_true(all(g$nA >= g$nB & g$cn <= 7))
  expect_equal(sum(exp(g$prior)), 1, tolerance = 1e-9)
  expect_equal(g$state[1], "1:1")
  expect_equal(g[state == "2:1", prior], max(g$prior))
  # labels stay relative to the diploid normal
  expect_equal(g[state == "1:1", label], "neutral")
  expect_equal(g[state == "2:1", label], "gain")
  expect_equal(g[state == "3:0", label], "gain_as")
  expect_equal(g[state == "2:0", label], "cnloh")
  expect_equal(g[state == "3:3", label], "amp")
  # the diploid grid is unchanged, and state_label() gives its labels
  g2 = cn_grid()
  expect_equal(g2$label, state_label(g2$nA, g2$nB, 2L))
  # baseline_grid() drops the near-balanced imbalanced states
  bg = lasco:::baseline_grid(4)
  expect_false(any(c("4:3", "5:4") %in% bg$state))
  expect_true(all(c("3:2", "2:2", "3:1") %in% bg$state))
})

test_that("fit_clone_states on the 8-copy grid keeps the parameters of the 5-copy fit and calls a 7:1 and a 5:0 amplicon", {
  # near-diploid clones, depth contrast 0.8, with a 2:1 arm, a 4:1 arm, CN-LOH and one high-level amplicon each (7:1 or
  # 5:0: 15 of 160 windows above the ten states of the parameter grid)
  s0 = rep("1:1", 160); s0[41:70] = "2:1"; s0[81:100] = "4:1"; s0[121:135] = "2:0"
  st = function(seg, p, i) seg[chrom == p$chrom[i] & start <= p$start[i] & end > p$start[i], state]
  for (amp in c("7:1", "5:0")) {
    s = s0; s[141:155] = amp
    p = fake_profile_b(s, B = 2, c_ = 0.8, a_ = 0.9, sd = 0.05)
    f5 = fit_clone_states(p, cn_grid(), refine = TRUE)
    f8 = fit_clone_states(p, cn_grid(8))
    expect_equal(f8$par$c, 0.8, info = amp); expect_equal(f8$par$a, 0.9, info = amp)
    expect_equal(f8$par[, .(c, a, rho, loglik)], f5$par[, .(c, a, rho, loglik)], info = amp)
    seg8 = segment_clone(f8, 1e-3, 3)
    seg5 = segment_clone(f5, 1e-3, 3)
    expect_equal(st(seg8, p, 148), amp, info = amp)
    expect_true(st(seg5, p, 148) %in% c("4:0", "4:1"), info = amp)   # capped at 5 copies before
    expect_equal(st(seg8, p, 90), "4:1", info = amp); expect_equal(st(seg8, p, 50), "2:1", info = amp)
    expect_equal(st(seg8, p, 128), "2:0", info = amp)
  }
  # a baseline-3 clone: the parameter grid is the earlier max(5, 2 B + 1) grid, so the baseline scan is unchanged
  g3 = lasco:::baseline_grid(3)
  expect_equal(max(lasco:::param_grid(g3, 3)$cn), 7L)
  expect_identical(lasco:::param_grid(cn_grid(8), 2, normalise = FALSE), cn_grid())
  gb = cn_grid(5, baseline = 2)                                     # another grid: its states up to 5 copies
  expect_identical(lasco:::param_grid(gb, 2, normalise = FALSE), gb[cn <= 5])
  expect_identical(lasco:::param_grid(cn_grid(), 2, normalise = FALSE), cn_grid())
  # the parameter grid of a baseline grid is the earlier baseline grid exactly (states and normalised prior), at B = 2 too
  old_bg = function(B) {
    g = cn_grid(max(5L, as.integer(ceiling(2 * B)) + 1L), baseline = B)[nA == nB | abs(f - 0.5) >= 0.1 - 1e-9]
    g[, prior := prior - (max(prior) + log(sum(exp(prior - max(prior)))))][]
  }
  for (B in c(1.5, 2, 2.5, 3, 4)) expect_equal(lasco:::param_grid(lasco:::baseline_grid(B), B), old_bg(B))
  expect_equal(max(lasco:::clone_state_grid(3, cn_grid())$cn), 7L)   # max_cn 5: the grids up to 0.2.1
})

test_that("the 8-copy grid leaves the baseline scan and the chosen baselines and parameters of the 5-copy fit unchanged", {
  s = fake_states()
  d = function(x) paste0(2L * as.integer(sub(":.*", "", x)), ":", 2L * as.integer(sub(".*:", "", x)))
  profs = list(tri = fake_profile_b(tri_states(), B = 3), dip = fake_clone_profile(s, c_ = 0.8, a_ = 0.85),
               wgd = fake_profile_b(d(s)[seq_len(120)], B = 4, a_ = 0.85))
  for (nm in names(profs)) {
    f5 = fit_clone_states(profs[[nm]], cn_grid(), baseline = "fit")
    f8 = fit_clone_states(profs[[nm]], cn_grid(8), baseline = "fit")
    expect_equal(f8$baseline_scan, f5$baseline_scan, info = nm)
    expect_equal(f8$par[, .(base, c, a, rho, loglik)], f5$par[, .(base, c, a, rho, loglik)], info = nm)
  }
})

test_that("fit_clone_states(baseline = \"fit\") finds the baseline of a near-triploid clone and its absolute states", {
  p = fake_profile_b(tri_states(), B = 3)
  fit = fit_clone_states(p, baseline = "fit")
  expect_equal(fit$par$base, 3)
  expect_equal(fit$baseline_sample, 3)
  expect_lte(abs(fit$par$c - 0.8), 0.15)
  seg = segment_clone(fit)
  check_segments(seg)
  expect_equal(seg_at(seg, "chr1", 5e6)$state, "2:1")
  expect_equal(seg_at(seg, "chr1", 20e6)$state, "2:2")
  expect_equal(seg_at(seg, "chr2", 7e6)$state, "1:1")
  expect_equal(seg_at(seg, "chr2", 32e6)$state, "2:0")
  expect_equal(seg_at(seg, "chr3", 10e6)$state, "3:0")
  expect_equal(seg_at(seg, "chr4", 35e6)$state, "4:0")
  # labels relative to the diploid normal: the 2:1 baseline is a gain, the 1:1 stretch is neutral
  expect_equal(seg_at(seg, "chr1", 5e6)$label, "gain")
  expect_equal(seg_at(seg, "chr2", 7e6)$label, "neutral")
  # the diploid fit of the same profile compresses the scale (the 0.1.x behaviour this replaces)
  seg2 = segment_clone(fit_clone_states(p, baseline = 2))
  expect_false(identical(seg_at(seg2, "chr1", 20e6)$state, "2:2") && identical(seg_at(seg2, "chr3", 10e6)$state, "3:0"))
})

test_that("fit_clone_states(baseline = \"fit\") keeps a diploid clone at 2, identical to the diploid fit", {
  p = fake_clone_profile(fake_states(), c_ = 0.8, a_ = 0.85)
  f2 = fit_clone_states(p)
  ff = fit_clone_states(p, baseline = "fit")
  expect_equal(ff$par$base, 2)
  expect_equal(ff$par[, .(c, a, rho, loglik)], f2$par[, .(c, a, rho, loglik)])
  expect_equal(ff$ll, f2$ll)
  expect_equal(segment_clone(ff), segment_clone(f2))
})

test_that("a whole-genome doubling of a diploid profile resolves to the smaller baseline", {
  # every state doubled (1:1 -> 2:2, 2:1 -> 4:2, ...) with log2 = c log2(cn / 4): the same data as the diploid profile
  s = fake_states()
  d = function(x) paste0(2L * as.integer(sub(":.*", "", x)), ":", 2L * as.integer(sub(".*:", "", x)))
  p4 = fake_profile_b(d(s)[seq_len(120)], B = 4, a_ = 0.85)
  fit = fit_clone_states(p4, baseline = "fit")
  expect_equal(fit$par$base, 2)
})

test_that("fit_clone_states(baseline = <number>) fixes the baseline; bad values stop", {
  p = fake_profile_b(tri_states(), B = 3)
  fit = fit_clone_states(p, baseline = 3)
  expect_equal(fit$par$base, 3)
  expect_null(fit$baseline_scan)
  expect_equal(seg_at(segment_clone(fit), "chr3", 10e6)$state, "3:0")
  expect_error(fit_clone_states(p, baseline = "auto"), "baseline")
  expect_error(fit_clone_states(p, baseline = -1), "baseline")
})

test_that("check_clone_opts: ploidy is \"fit\" (default) or a number in [1, 8]; ploidy_tol finite >= 0", {
  expect_identical(check_clone_opts(list())$ploidy, "fit")
  expect_equal(check_clone_opts(list(ploidy = 2))$ploidy, 2)
  expect_identical(check_clone_opts(list(ploidy = 3L))$ploidy, 3)
  for (bad in list("auto", "Fit", "fitted", "", 0, 0.5, 9, -2, NA, NA_real_, Inf, c(2, 3), TRUE, list(2)))
    expect_error(check_clone_opts(list(ploidy = bad)), "ploidy", info = paste(format(bad), collapse = " "))
  expect_error(check_clone_opts(list(ploidy_tol = -1)), "ploidy_tol")
  expect_error(check_clone_opts(list(ploidy_tol = NA_real_)), "ploidy_tol")
  expect_error(check_clone_opts(list(ploidy_tol = Inf)), "ploidy_tol")
  expect_error(check_clone_opts(list(ploidy_tol = c(0.01, 0.02))), "ploidy_tol")
  expect_equal(check_clone_opts(list(ploidy_tol = 0))$ploidy_tol, 0)
})

test_that("a config file's tumour: ploidy number reaches caller_tumour as that number", {
  # block_params() coerces a value to the type of its default ("fit", a string): `ploidy: 2` arrives as "2"
  o = lasco:::block_params(list(ploidy = 2L), clone_defaults(), "tumour")
  expect_identical(o$ploidy, "2")
  expect_identical(check_clone_opts(o)$ploidy, 2)
  expect_identical(check_clone_opts(lasco:::block_params(list(ploidy = 3.5), clone_defaults(), "tumour"))$ploidy, 3.5)
  expect_identical(check_clone_opts(lasco:::block_params(list(ploidy = "fit"), clone_defaults(), "tumour"))$ploidy, "fit")
  tf = tempfile(fileext = ".yaml")
  writeLines(c("tumour:", "  ploidy: 2", "  ploidy_tol: 0.02"), tf)
  pf = caller_params(tf)
  expect_identical(check_clone_opts(pf$tumour)$ploidy, 2)
  expect_equal(check_clone_opts(pf$tumour)$ploidy_tol, 0.02)
  unlink(tf)
})

test_that("caller_tumour on normal tissue (only the normal clone N0): no empty baseline note", {
  rn = clone_cached("clones_norm_result_fit", function() caller_tumour(norm_input(), verbose = FALSE))
  expect_true(all(rn$clones$baseline == 2))
  expect_false(any(grepl("^clone baselines", rn$notes)))
  expect_false(any(grepl("lower bound of its grid", rn$notes)))
})

test_that("fit_clone_states(baseline = \"fit\"): without allele votes a clone keeps the diploid baseline; a chromosome without votes", {
  # no votes at all: no allelic information on the scale, the attenuation stays at its floor, baseline 2
  p = fake_profile_b(tri_states(), B = 3)
  pn = copy(p)[, `:=`(nA = 0L, nB = 0L, n_hap = 0L, f = NA_real_, f_se = NA_real_)]
  fn = fit_clone_states(pn, baseline = "fit")
  expect_equal(fn$par$base, 2)
  expect_equal(fn$par$a, 0.6)
  expect_equal(fn$baseline_sample, 2)
  # votes on chr1-chr3 only: the baseline comes from them (3); chr4 (no votes) is fitted on depth alone
  pv = copy(p)[chrom == "chr4", `:=`(nA = 0L, nB = 0L, n_hap = 0L, f = NA_real_, f_se = NA_real_)]
  fv = fit_clone_states(pv, baseline = "fit")
  expect_equal(fv$par$base, 3)
  sv = segment_clone(fv)
  check_segments(sv)
  expect_equal(seg_at(sv, "chr3", 10e6)$state, "3:0")
})

# ---- sim_tri: a near-triploid tumour with normal cells --------------------------------------------------------------
# One tumour clone whose genome is near-triploid (median 3 copies: 2:1 on chr1, chr2, chr22 and chr8 0-15 Mb), with
# 2:2 (chr3), 1:1 (chr4), 2:0 (chr5), 4:0 (chr8 15 Mb-end) and 3:0 (chr21) stretches; 30 % normal cells. Male.
sim_tri_events = function() {
  data.table(chrom = c("chr1", "chr2", "chr3", "chr5", "chr8", "chr8", "chr21", "chr22"),
             start = c(0, 0, 0, 0, 0, 15e6, 0, 0), end = c(NA, NA, NA, NA, 15e6, NA, NA, NA),
             cnA = c(2L, 2L, 2L, 2L, 2L, 4L, 3L, 2L), cnB = c(1L, 1L, 2L, 0L, 1L, 0L, 0L, 1L), type = "tri")
}
lazy_cached("sim_tri", function() simulate_scn(
  n_cells = 240, sex = "male",
  genome = sim_genome(c(chr1 = 60e6, chr2 = 40e6, chr3 = 40e6, chr4 = 40e6, chr5 = 40e6, chr8 = 30e6, chr21 = 20e6,
                        chr22 = 20e6, chrX = 40e6)),
  cell_types = c(normal = 0.3, tri = 0.7), depth = c(meanlog = log(8000), sdlog = 0.35), events = sim_tri_events(),
  multiplet_rate = 0.03, phase_block_mean = 2e5, block_flip_prob = 0.5, seed = 1))

test_that("caller_tumour on a near-triploid tumour: baseline 3, absolute states, diploid labels, the normal clone at 2", {
  inp = clone_cached("clones_tri_input", function() clone_sim_input(sim_tri))
  res = clone_cached("clones_tri_result", function() caller_tumour(inp, verbose = FALSE))
  tr = sim_truth(sim_tri)
  a = merge(res$assignments, tr, by = "cell")[mult == FALSE]
  map = a[, .N, by = .(clone, type)][order(-N)][!duplicated(clone)]
  kt = map[type == "tri", clone][1]
  expect_false(is.na(kt))
  expect_equal(res$clones[clone == kt, baseline], 3)
  expect_lte(abs(res$clones[clone == kt, ploidy] - 2.9), 0.3)
  sg = res$segments
  expect_equal(seg_at(sg[clone == kt], "chr1", 30e6)$state, "2:1")
  expect_equal(seg_at(sg[clone == kt], "chr3", 20e6)$state, "2:2")
  expect_equal(seg_at(sg[clone == kt], "chr4", 20e6)$state, "1:1")
  expect_equal(seg_at(sg[clone == kt], "chr5", 20e6)$state, "2:0")
  expect_equal(seg_at(sg[clone == kt], "chr21", 10e6)$state, "3:0")
  expect_equal(seg_at(sg[clone == kt], "chr8", 25e6)$state, "4:0")
  expect_equal(seg_at(sg[clone == kt], "chr4", 20e6)$label, "neutral")
  expect_equal(seg_at(sg[clone == kt], "chr1", 30e6)$label, "gain")
  # the normal cells: a clone at the diploid baseline with only neutral segments
  kn = map[type == "normal", clone][1]
  expect_equal(res$clones[clone == kn, baseline], 2)
  expect_true(all(sg[clone == kn, label] == "neutral"))
  expect_gte(a[, mean(map$type[match(clone, map$clone)] == type)], 0.9)
  # per-cell calls: the clone's diploid events are confirmed in its cells (chr21 3:0, chr5 2:0)
  cc = res$calls[level == "cell" & cell %in% a[type == "tri", cell]]
  expect_gt(cc[chrom == "chr21", mean(called)], 0.7)
  # ... and so are the depth-led events: the null rows of the confirmation are centred on the baseline of their own
  # cell's clone (2 for the reference pool), not on that of the hypothesis clone (with the clone's baseline 3 a diploid
  # null cell looks like a one-copy gain, and 2:2 on chr3 was confirmed in < 1 % of the cells)
  expect_gt(cc[chrom == "chr3", mean(called)], 0.9)
  expect_gt(cc[chrom == "chr8" & state == "gain", mean(called)], 0.8)
  expect_gt(cc[chrom == "chr22", mean(called)], 0.8)
  # male chrX: one copy in both clones, neutral (relative to one copy) at either baseline
  expect_equal(seg_at(sg[clone == kt], "chrX", 20e6)$state, "1:0")
  expect_equal(seg_at(sg[clone == kt], "chrX", 20e6)$label, "neutral")
  expect_equal(seg_at(sg[clone == kn], "chrX", 20e6)$state, "1:0")
  expect_true(any(grepl("clone baselines", res$notes)))
  expect_false(any(grepl("lower bound of its grid", res$notes)))
  check_segments(sg)
  check_calls(res$calls)
})

test_that("caller_tumour names a clone whose depth contrast is at the grid floor: sim_tri at the diploid baseline", {
  # the near-triploid clone fitted at baseline 2 (compressed scale): c at 0.6, named in the run notes; N0 never
  inp = clone_cached("clones_tri_input", function() clone_sim_input(sim_tri))
  r2 = clone_cached("clones_tri_ploidy2", function() caller_tumour(inp, opts = list(ploidy = 2), verbose = FALSE))
  expect_true(all(r2$clones$baseline == 2))
  kt = r2$clones[clone != "N0"][which.max(n_cells), clone]
  expect_equal(r2$clones[clone == kt, c], 0.6)
  nt = grep("lower bound of its grid", r2$notes, value = TRUE)
  expect_length(nt, 1)
  expect_match(nt, paste0(kt, " \\(baseline 2\\)"))
  expect_false(grepl("N0", nt))
  # no list of baselines with ploidy = 2
  expect_false(any(grepl("^clone baselines", r2$notes)))
})

test_that("caller_tumour resumed from a checkpoint continues with the baseline candidates of the run that wrote it", {
  # sim_tri: the global round narrows the candidate baselines of ploidy "fit"; the later fits of a resumed run must
  # start from the narrowed set, as those of the run that wrote the checkpoint did (the candidates passed to every
  # fit are recorded)
  inp = clone_cached("clones_tri_input", function() clone_sim_input(sim_tri))
  ck = tempfile(fileext = ".rds")
  on.exit(unlink(ck), add = TRUE)
  seen = list()
  real_fit = fit_states_opts
  run = function() {
    seen <<- list()
    local_mocked_bindings(fit_states_opts = function(profile, grid, opts, baselines = eval(formals(fit_clone_states)$baselines)) {
      seen[[length(seen) + 1L]] <<- baselines
      real_fit(profile, grid, opts, baselines)
    })
    list(res = caller_tumour(inp, opts = list(checkpoint = ck), verbose = FALSE), seen = seen)
  }
  fresh = run()
  expect_true(file.exists(ck))
  resumed = run()
  n = length(resumed$seen)
  expect_gt(length(fresh$seen), n)                                   # the global round's fits are not re-run
  expect_identical(resumed$seen, utils::tail(fresh$seen, n))
  expect_lt(length(resumed$seen[[1]]), length(fresh$seen[[1]]))     # the narrowed set
  expect_identical(resumed$res, fresh$res)
  # a checkpoint written without the candidates (and notes): rebuilt from the global round's fit, the same fits
  x = readRDS(ck); x$b_cand = NULL; x$notes = NULL; saveRDS(x, ck)
  old = run()
  expect_identical(old$seen, resumed$seen)
  expect_identical(old$res[setdiff(names(old$res), "notes")], fresh$res[setdiff(names(fresh$res), "notes")])
})

test_that("baseline candidates are narrowed only after a fit with an informative clone, never after the provisional fit", {
  full = c(1.5, 2, 2.5, 3, 3.25, 3.5, 4, 4.5, 5)
  nxt = lasco:::next_baselines
  # a near-triploid profile: informative, sample baseline 3
  p = fake_profile_b(tri_states(), B = 3)
  ff = fit_clone_states(p, baseline = "fit", baselines = full)
  expect_true(ff$baseline_informative)
  expect_equal(nxt(full, ff), c(2, 2.75, 3, 3.25))
  expect_equal(nxt(full, ff, provisional = TRUE), full)
  expect_equal(nxt(c(2, 2.75, 3, 3.25), ff), c(2, 2.75, 3, 3.25))      # once narrowed, kept
  # no votes: no clone informative, the sample baseline is the default 2 and must not narrow the candidates to 1.75-2.25
  pn = copy(p)[, `:=`(nA = 0L, nB = 0L, n_hap = 0L, f = NA_real_, f_se = NA_real_)]
  fn = fit_clone_states(pn, baseline = "fit", baselines = full)
  expect_false(fn$baseline_informative)
  expect_equal(fn$baseline_sample, 2)
  expect_equal(nxt(full, fn), full)
  # a fixed baseline: no scan, nothing to narrow
  f3 = fit_clone_states(p, baseline = 3)
  expect_null(f3$baseline_informative)
  expect_equal(nxt(full, f3), full)
  # an informative fit at baseline 2: narrowed around 2
  fd = fit_clone_states(fake_clone_profile(fake_states(), c_ = 0.8, a_ = 0.85), baseline = "fit", baselines = full)
  expect_true(fd$baseline_informative)
  expect_equal(nxt(full, fd), c(1.75, 2, 2.25))
})

# ---- the matched null on sim_tri -------------------------------------------------------------------------------------

test_that("matched_null_confirm (one hypothesis at a time) equals the whole-table matched null", {
  # the confirmation inputs of caller_tumour() rebuilt on sim_tri (near-triploid clone, several hypotheses)
  inp = clone_input(clone_cached("clones_tri_input", function() clone_sim_input(sim_tri)))
  r0 = clone_cached("clones_tri_result", function() caller_tumour(clone_cached("clones_tri_input", function() clone_sim_input(sim_tri)),
                                                                verbose = FALSE))
  params = caller_defaults()
  sg = copy(r0$segments); asg = copy(r0$assignments); par = as.data.table(r0$null_fit$clones$par)
  members = asg[confident == TRUE, .(cell, clone)]
  ev = sg[label != "neutral"]
  ev_reg = lasco:::seg_regions(ev[, .(clone, chrom, start, end)], inp$regions)
  ev[, region := ev_reg$region]
  rows = asg[, .(cell, clone)][ev[, .(clone, region, cn, ploidy, f_state = fifelse(cn > 0, lasco:::nA_of(state) / cn, 0.5), label)],
                               on = "clone", allow.cartesian = TRUE, nomatch = NULL]
  rows[par, `:=`(c = i.c, a = i.a), on = "clone"]
  rows[, `:=`(base_b = lasco:::clone_baseline(par, clone), oclone = clone)]
  pieces = segment_pieces(sg, inp$regions)
  ref = asg[ref_pool == TRUE, cell]
  nr = lasco:::confirm_null_rows(ref, pieces, asg, members, par, intersect(unique(ev$clone), members$clone), TRUE,
                                      inp$haploid)
  nr[, kind := "pool"]
  nx = lasco:::cell_state_scores(inp, pieces, nr, members, inp$tpar, inp$rho, params, ref)
  nsc = unique(nx[, intersect(c("cell", "region", "stratum", "kind", "oclone", "sd_class", "z", "sd_null", "shift0_", "nA_o", "n_o"),
                              names(nx)), with = FALSE], by = c("cell", "region", "oclone"))
  sc0 = lasco:::cell_state_scores(inp, ev_reg, rows, members, inp$tpar, inp$rho, params, ref)
  bs = lasco:::b_score(sc0, inp$tpar, inp$rho, params)
  sc0[bs, score := i.s_comb, on = .(cell, region)]
  # the whole table (the code up to this version)
  sc1 = copy(sc0)
  mn = lasco:::b_matched_null(sc1, copy(nsc), inp$tpar, inp$rho, params)
  nb = mn$nb
  nb[, class := hyp]
  bt1 = budget_thresholds(nb, scores = "s_comb", by = c("class", "stratum"), cv = FALSE, params = params, null = rep(TRUE, nrow(nb)))
  bw1 = budget_thresholds(nb, scores = "s_comb", by = "class", cv = FALSE, params = params, null = rep(TRUE, nrow(nb)))
  nb[, fold := assign_folds(cell, seed = params$seed)]
  btc = budget_thresholds(nb, scores = "s_comb", by = c("class", "stratum"), cv = TRUE, params = params, null = rep(TRUE, nrow(nb)))
  nbc = apply_thresholds(nb, btc, "s_comb")
  rt = function(x) x[, .(n_null = sum(!is.na(call_s_comb)), n_called = sum(call_s_comb, na.rm = TRUE))]
  nc1 = rbind(nbc[, rt(.SD), by = .(hyp, kind)], nbc[, rt(.SD), by = kind][, hyp := "all"],
              rt(nbc)[, `:=`(hyp = "all", kind = "all")], use.names = TRUE)
  # one hypothesis at a time
  sc2 = copy(sc0)
  mc = lasco:::matched_null_confirm(sc2, copy(nsc), inp$tpar, inp$rho, params)
  expect_gt(uniqueN(nb$hyp), 2)
  expect_identical(mc$sc, mn$sc)
  expect_identical(mc$bt, bt1)
  expect_identical(mc$bw, bw1)
  expect_identical(mc$null_confirm, nc1)
  tb = table(factor(nb$hyp, levels = unique(nb$hyp)))
  expect_identical(mc$n_null, stats::setNames(as.integer(tb), names(tb)))
  # no hypothesis with null rows: NULL (the caller then takes the whole-table path)
  expect_null(lasco:::matched_null_confirm(copy(sc0), copy(nsc)[0], inp$tpar, inp$rho, params))
})
