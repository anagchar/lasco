# test-clones.R: tumour mode (R/clones_*.R) on hand-made tables, fake_votes and the cached
# simulations sim_tum2 (two clones + normal, unoriented short phase blocks) and sim_norm_f (normal tissue).
# The caller input is built from a simulation by clone_sim_input() (helper-caller.R: model depth, molecule votes,
# all-cell leave-one-out orientation); results are cached in caller_test_cache.

clone_cached = function(name, build) {
  if (is.null(caller_test_cache[[name]])) caller_test_cache[[name]] = build()
  caller_test_cache[[name]]
}

# fake clone profile: windows of 1 Mb on chr1-chr3 (40 windows each) with given states; depth c * log2(cn / 2) +
# N(0, sd); votes Binomial(n_hap, 0.5 + a (f - 0.5)) on the major haplotype (clone_profiles' split-half orientation is
# one-sided: a block's major haplotype in one half is its major haplotype in the other; `flip = TRUE` flips windows at
# random). `mix`: a list of two state vectors averaged 50:50 (a doublet profile).
fake_clone_profile = function(states, clone = "K1", c_ = 0.8, a_ = 0.85, sd = 0.05, n_hap = 400, seed = 1, mix = NULL, flip = FALSE) {
  set.seed(seed)
  w = data.table(chrom = rep(c("chr1", "chr2", "chr3"), each = 40), start = rep((0:39) * 1e6, 3))
  w[, end := start + 1e6]
  w[, window := paste0(chrom, ":", format(start, scientific = FALSE, trim = TRUE))]
  if (is.null(mix)) {
    nA_ = as.integer(sub(":.*", "", states)); nB_ = as.integer(sub(".*:", "", states))
    cn = nA_ + nB_; fs = ifelse(cn > 0, nA_ / cn, 0.5)
  } else {
    a1 = as.integer(sub(":.*", "", mix[[1]])); b1 = as.integer(sub(".*:", "", mix[[1]]))
    a2 = as.integer(sub(":.*", "", mix[[2]])); b2 = as.integer(sub(".*:", "", mix[[2]]))
    cn = (a1 + b1 + a2 + b2) / 2; fs = (a1 + a2) / (a1 + b1 + a2 + b2)
  }
  w[, `:=`(clone = clone, ploidy = 2L, base = 2L, n_cells = 100L, log2 = c_ * log2(pmax(cn, 0.2) / 2) + rnorm(.N, 0, sd), log2_se = sd)]
  fe = 0.5 + a_ * (fs - 0.5)
  x = rbinom(nrow(w), n_hap, fe)
  fl = runif(nrow(w)) < 0.5 & flip
  w[, `:=`(nA = ifelse(fl, n_hap - x, x), n_hap = n_hap)]
  w[, `:=`(nB = n_hap - nA, f = nA / n_hap, f_se = sqrt(0.25 / n_hap), n_blocks = 20, ref = "pool", size = 1e6)]
  w[]
}
fake_states = function() {
  s = rep("1:1", 120)
  s[11:25] = "1:0"          # chr1 10-25 Mb loss
  s[40 + 21:40] = "2:1"     # chr2 20-40 Mb gain
  s[80 + 1:15] = "3:0"      # chr3 0-15 Mb allele-specific gain
  s[80 + 31:40] = "2:0"     # chr3 30-40 Mb CN-LOH
  s
}

# ---- unit tests on hand-made inputs ---------------------------------------------------------------

test_that("cn_grid has the states and labels of the tumour model", {
  g = cn_grid()
  expect_setequal(g$state, c("1:1", "1:0", "2:0", "2:1", "3:0", "3:1", "2:2", "4:1", "4:0", "0:0"))
  expect_equal(g[state == "3:0", label], "gain_as")
  expect_equal(g[state == "2:0", label], "cnloh")
  expect_equal(g[state == "2:1", f], 2 / 3)
  expect_true(all(g[state %in% c("3:1", "2:2", "4:1", "4:0"), label] == "amp"))
  expect_false("4:1" %in% cn_grid(4)$state)
})

test_that("cn_grid(8) adds the amplified states of 5 to 8 copies; the tumour grids reach 8 copies", {
  g5 = cn_grid(); g8 = cn_grid(8)
  # the ten states of the 5-copy grid are unchanged (states, labels, priors, order); 0:0 stays last
  expect_equal(g8[state %in% g5$state], g5)
  expect_equal(g8[.N, state], "0:0")
  expect_true(all(c("5:0", "3:2", "3:3", "4:2", "5:1", "6:0", "6:1", "7:1", "8:0", "4:4", "5:3") %in% g8$state))
  expect_equal(sort(g8[cn == 5, state]), c("3:2", "4:1", "5:0"))      # no gap at 5 copies
  expect_equal(g8[state == "5:0", prior], log(0.02))
  expect_false(any(c("4:3", "5:4") %in% g8$state))       # near-balanced imbalanced states left out
  expect_equal(max(g8$cn), 8L)
  expect_true(all(g8[cn > 5, label] == "amp"))
  expect_equal(g8$label, state_label(g8$nA, g8$nB, 2L))
  expect_equal(g8[state == "6:1", f], 6 / 7)
  expect_equal(g8[state == "6:0", prior], log(0.015))
  expect_equal(g8[state == "7:1", prior], log(0.015 / 4))
  expect_true(all(g8[!state %in% g5$state, prior] < min(g5[cn > 0, prior])))
  expect_identical(cn_grid(7)$state, g8[cn <= 7, state])
  # the tumour caller's grids reach 8 copies (max_cn); the exported functions keep the 5-copy default
  expect_equal(clone_defaults()$max_cn, 8)
  tg = lasco:::tumour_grid(check_clone_opts(list()))
  expect_identical(lasco:::clone_state_grid(2, tg)$state, g8$state)
  expect_equal(eval(formals(fit_clone_states)$grid), g5)
  expect_equal(max(lasco:::clone_state_grid(3, tg)$cn), 8L)
  expect_equal(max(lasco:::clone_state_grid(4, tg)$cn), 9L)        # 2 B + 1 above the cap
  expect_equal(max(lasco:::baseline_grid(3)$cn), 7L)
  expect_equal(max(lasco:::clone_state_grid(1.5, cn_grid(4))$cn), 5L)   # the 5-copy floor of 0.2.1
})

test_that("clone_ari is 1 for identical partitions and ~0 for unrelated ones", {
  x = rep(1:3, each = 50)
  expect_equal(clone_ari(x, paste0("k", x)), 1)
  set.seed(1)
  expect_lt(abs(clone_ari(x, sample(x))), 0.05)
})

test_that("fit_clone_states recovers the depth contrast and attenuation of a fake profile", {
  p = fake_clone_profile(fake_states(), c_ = 0.8, a_ = 0.85)
  fit = fit_clone_states(p)
  expect_lte(abs(fit$par$c - 0.8), 0.1)
  expect_lte(abs(fit$par$a - 0.85), 0.1)
  seg = segment_clone(fit)
  check_segments(seg)
  get = function(ch, pos) seg[chrom == ch & start <= pos & end > pos, state]
  expect_equal(get("chr1", 17e6), "1:0")
  expect_equal(get("chr2", 30e6), "2:1")
  expect_equal(get("chr3", 7e6), "3:0")
  expect_equal(get("chr3", 35e6), "2:0")
  expect_equal(get("chr1", 35e6), "1:1")
})

test_that("clone_ami is 1 for identical partitions and ~0 for unrelated ones", {
  x = rep(1:4, each = 40)
  expect_equal(clone_ami(x, paste0("k", x)), 1)
  set.seed(2)
  expect_lt(abs(clone_ami(x, sample(x))), 0.05)
  expect_true(is.na(clone_ami(1, 2)))
  y = x; y[1:20] = 2                      # half of cluster 1 merged into cluster 2
  expect_gt(clone_ami(x, y), 0.6); expect_lt(clone_ami(x, y), 1)
})

test_that("split_win thins the window counts into two halves", {
  win = list(windows = data.table(window = c("chr1:0", "chr1:1000000"), chrom = "chr1", start = c(0, 1e6), end = c(1e6, 2e6)),
             x = matrix(c(10, 20, 30, 40), 2, dimnames = list(NULL, c("a", "b"))), e = matrix(c(12, 18, 33, 37), 2, dimnames = list(NULL, c("a", "b"))))
  s = split_win(win, 0.5, seed = 3)
  expect_equal(s$disc$x + s$test$x, win$x)
  expect_equal(s$disc$e + s$test$e, win$e)
  expect_true(all(s$disc$x >= 0 & s$test$x >= 0))
})

test_that("two_means separates a bimodal vector and finds little in a unimodal one", {
  set.seed(4)
  x = c(rnorm(100, -3), rnorm(60, 0))
  tm = two_means(x)
  expect_gt(tm$sep, 2.5)
  expect_lte(abs(sum(tm$g == tm$g[1]) - 100), 5)                  # the first group: the 100 draws around -3, within 5
  expect_lt(two_means(rnorm(200))$sep, 3)
})

test_that("clone_state_distance and clone_trunks group clones that share their allelic events", {
  seg = function(k, ch, s, e, st) data.table(clone = k, chrom = ch, start = s, end = e, state = st)
  base = function(k) rbind(seg(k, "chr1", 0, 100e6, "1:1"), seg(k, "chr2", 0, 100e6, "1:1"), seg(k, "chr3", 0, 100e6, "1:1"))
  sg = rbind(base("N"),
             base("R1")[chrom == "chr1", state := "1:0"], base("R2")[chrom == "chr1", state := "1:0"][chrom == "chr3", state := "4:0"],
             base("R3")[chrom == "chr1", state := "1:0"][chrom == "chr3", state := "3:0"],
             base("L1")[chrom == "chr2", state := "2:1"])
  sg[, cn := as.integer(nA_of(state) + nB_of(state))]
  sg[, `:=`(ploidy = 2L, label = state_label(nA_of(state), nB_of(state), 2L))]
  d = clone_state_distance(sg)
  expect_equal(d["R1", "N"], 100e6)
  expect_equal(d["R2", "R3"], 0)                 # 4:0 vs 3:0: depth only, both f = 1
  expect_equal(d["R1", "R2"], 100e6)             # 1:1 vs 4:0
  expect_equal(d["R1", "L1"], 200e6)
  expect_equal(clone_state_distance(sg, min_df = 0.01, min_dcn = 1)["R2", "R3"], 100e6)
  tr = clone_trunks(sg, max_dist = 150e6)
  expect_equal(tr[["R1"]], tr[["R2"]]); expect_equal(tr[["R2"]], tr[["R3"]])
  expect_false(tr[["L1"]] == tr[["R1"]])
})

test_that("segment_clone reproduces a hand-made 3-segment chromosome", {
  g = cn_grid()
  truth = c(rep("1:1", 10), rep("1:0", 10), rep("2:1", 10))
  ll = CJ(w = 1:30, state = g$state)
  ll[, `:=`(clone = "K", chrom = "chr5", start = (w - 1) * 1e6, end = w * 1e6)]
  ll[, ll := ifelse(state == truth[w], 0, -5)]
  ll[w == 15 & state == "2:1", ll := 1]       # one noisy window does not open a segment (min_win 3)
  seg = segment_clone(ll)
  expect_equal(nrow(seg), 3)
  expect_equal(seg$start, c(0, 10e6, 20e6))
  expect_equal(seg$end, c(10e6, 20e6, 30e6))
  expect_equal(seg$state, c("1:1", "1:0", "2:1"))
  expect_equal(seg$label, c("neutral", "loss", "gain"))
  expect_equal(seg$cn, c(2L, 1L, 3L))
})

test_that("gain_support: a clone mixing LOH and heterozygous cells on a region with a depth offset gets no gain", {
  # issue #4: a regional depth offset shared by all clones (+0.12 log2 on chr2 20-40 Mb) and a clone whose cells are
  # half 2:0 there (oriented fraction between the pure states) -> without the rule a gain state can win
  s = fake_states()
  pn = fake_clone_profile(rep("1:1", 120), clone = "N", seed = 2)
  pt = fake_clone_profile(s, clone = "T", seed = 3)
  sm = rep("1:1", 120); sm[40 + 21:40] = "2:0"
  pm = fake_clone_profile(NULL, clone = "M", seed = 6, mix = list(rep("1:1", 120), sm))
  p = rbind(pn, pt, pm)
  p[chrom == "chr2" & start >= 20e6, log2 := log2 + 0.12]
  fit = fit_clone_states(p)
  s0 = segment_clone(fit, gain_support = 0)
  s1 = segment_clone(fit, gain_support = 0.3)
  expect_false("depth_ok" %in% names(s0))                       # off: the table of earlier versions
  expect_true("depth_ok" %in% names(s1))
  at = function(seg, k) seg[clone == k & chrom == "chr2" & start <= 30e6 & end > 30e6]
  m0 = s0[clone == "M" & chrom == "chr2" & state != "1:1"]
  expect_true(any(m0$label %in% c("gain", "gain_as", "amp")))     # the failure: a gain at a depth ~ the offset
  # the true gain keeps its state and depth support
  expect_equal(at(s1, "T")$state, "2:1"); expect_true(at(s1, "T")$depth_ok)
  expect_equal(at(s1, "N")$state, "1:1")
  # the mixture clone: CN-LOH, or its imbalanced state flagged without depth support; never a supported gain
  m1 = s1[clone == "M" & chrom == "chr2" & state != "1:1"]
  expect_true(nrow(m1) > 0)
  expect_true(all(m1$state == "2:0" | (m1$label == "imbalance" & !m1$depth_ok)))
  expect_false(any(m1$label %in% c("gain", "gain_as", "amp") & m1$depth_ok))
  # everything outside the tested runs is unchanged
  key = c("clone", "chrom", "start", "end", "state")
  expect_equal(s1[!(clone == "M" & chrom == "chr2"), ..key], s0[!(clone == "M" & chrom == "chr2"), ..key])
})

test_that("gain_support flags an imbalanced gain without depth when CN-LOH is not supported", {
  # hand-made windows: one clone with a 2:1 run at f ~ 0.6 and no depth shift, a 1:1 reference clone
  g = cn_grid()
  mk = function(k, st_true, lg, fo) {
    w = data.table(clone = k, chrom = "chr4", start = (0:29) * 1e6)
    w[, `:=`(end = start + 1e6, window = paste0("chr4:", format(start, scientific = FALSE, trim = TRUE)), ploidy = 2L,
             base = 2L, n_cells = 200L, log2 = lg, n_hap = 400L)]
    w[, nA := as.integer(round(fo * n_hap))]
    w
  }
  wa = mk("A", "2:1", 0.01, 0.6); wb = mk("B", "1:1", 0, 0.5)
  ll = rbind(CJ(clone = "A", w = 1:30, state = g$state), CJ(clone = "B", w = 1:30, state = g$state))
  ll[, `:=`(chrom = "chr4", start = (w - 1) * 1e6, end = w * 1e6)]
  ll[, ll := fifelse(clone == "A", fifelse(state == "2:1", 0, -5), fifelse(state == "1:1", 0, -5))]
  ll[, ll_a := ll]                            # the allele channel supports the 2:1 run of A
  cs = structure(list(ll = ll[, !"w"], windows = rbind(wa, wb), par = data.table(clone = c("A", "B"), c = 0.8, a = 0.9),
                      grid = g), class = "clone_states")
  s1 = segment_clone(cs, min_excess = 0.5, gain_support = 0.3)
  a = s1[clone == "A"]
  expect_equal(a$state, "2:1")
  expect_equal(a$label, "imbalance")
  expect_false(a$depth_ok)
  expect_true(s1[clone == "B", depth_ok])
  # with depth support the same run is a gain
  cs$windows[clone == "A", log2 := 0.45]
  expect_equal(segment_clone(cs, min_excess = 0.5, gain_support = 0.3)[clone == "A", label], "gain")
})

test_that("cl_orient (orient_blocks) orients blocks by the group pseudobulk with the cell left out", {
  atoms = fake_atoms()
  cl = rep(c("A", "B"), each = 30)
  ev = data.table(clone = "A", chrom = "chr22", start = 0, end = NA, cnA = 1L, cnB = 0L)
  v = fake_votes(60, atoms, cl, ev, mol_per_atom = 1, seed = 3)
  rg = fake_regions()[region %in% c("chr22", "chr21")]
  ob = cl_orient(v, rg, atoms, groups = cl)
  ob[, `:=`(clone = cl[cell], f = nA / (nA + nB))]
  expect_gt(ob[clone == "A" & region == "chr22", median(f)], 0.9)
  expect_lt(ob[clone == "B" & region == "chr22", abs(mean(f) - 0.5)], 0.05)
  expect_lt(ob[region == "chr21", abs(mean(f) - 0.5)], 0.05)       # leave-one-out: no self-orientation bias
  # without groups the all-cell pseudobulk still orients clone A's loss (it is the only imbalance)
  o2 = cl_orient(v, rg, atoms, groups = NULL)
  o2[, `:=`(clone = cl[cell], f = nA / (nA + nB))]
  expect_gt(o2[clone == "A" & region == "chr22", median(f)], 0.8)
  expect_named(ob[, 1:5], c("cell", "region", "nA", "nB", "n_blocks"))
})

test_that("flag_doublet_clones dissolves a clone explained by a 50:50 mixture of two others", {
  s = fake_states()
  pn = fake_clone_profile(rep("1:1", 120), clone = "N", seed = 2)
  pt = fake_clone_profile(s, clone = "T", seed = 3)
  pm = fake_clone_profile(NULL, clone = "M", seed = 4, mix = list(rep("1:1", 120), s))
  fit = fit_clone_states(rbind(pn, pt, pm))
  seg = segment_clone(fit)
  dc = flag_doublet_clones(data.table(clone = c("N", "T", "M"), n_cells = c(300L, 200L, 25L)), seg, fit$windows, fit)
  expect_true(dc[clone == "M", doublet])
  expect_false(any(dc[clone != "M", doublet]))
  expect_equal(dc[clone == "M", best_pair], "N+T")
})

# ---- sim_tum2: the full tumour mode ----------------------------------------------------------------

tum2_input = function() clone_cached("clones_tum2_input", function() clone_sim_input(sim_tum2))
tum2_result = function() clone_cached("clones_tum2_result", function() caller_tumour(tum2_input(), verbose = FALSE))

test_that("clone_feature_matrix orients unoriented input by the all-cell pseudobulk", {
  inp = tum2_input()
  X1 = clone_feature_matrix(inp$features, rho = inp$null_fit$rho)
  f0 = copy(inp$features)[, `:=`(orient = "none", nA = nB, nB = nA)]    # scrambled, unoriented
  X0 = clone_feature_matrix(f0, rho = inp$null_fit$rho, votes = inp$votes, atoms = inp$atoms, regions = inp$regions,
                            cells = inp$cells$cell)
  expect_equal(dim(X0), dim(X1))
  expect_equal(X0[, colnames(X1)], X1)
  expect_true(all(abs(X1) <= 6))
})

test_that("caller_tumour finds the clones of sim_tum2 and their states", {
  res = tum2_result()
  tr = sim_truth(sim_tum2)
  expect_s3_class(res, "lasco")
  expect_equal(res$mode, "tumour")
  check_segments(res$segments)
  check_calls(res$calls)
  a = merge(res$assignments, tr, by = "cell")
  sing = a[mult == FALSE]
  expect_gte(clone_ari(sing$clone, sing$type), 0.9)
  map = sing[, .N, by = .(clone, type)][order(-N)][!duplicated(clone)]
  cl = function(type_) map[type == type_, clone]
  expect_length(unique(map$type), 3)
  sg = res$segments
  at = function(k, ch, pos) sg[clone == k & chrom == ch & start <= pos & end > pos]
  expect_equal(at(cl("cloneB"), "chr22", 10e6)$state, "1:0")
  expect_equal(at(cl("cloneA"), "chr21", 10e6)$state, "2:1")
  expect_equal(at(cl("cloneB"), "chr1", 30e6)$state, "2:0")
  for (k in c(cl("cloneA"), cl("cloneB"))) {
    s8 = at(k, "chr8", 22e6)
    expect_equal(s8$label, "amp")
    expect_lte(abs(s8$start - 15e6), 2e6)
  }
  s2 = at(cl("cloneB"), "chr2", 17e6)
  expect_equal(s2$label, "loss")
  expect_lte(abs(s2$start - 10e6), 2e6)
  expect_lte(abs(s2$end - 25e6), 2e6)
  expect_true(all(sg[clone == cl("normal"), label] == "neutral"))
  expect_true(res$clones[clone == cl("normal"), normal])
  # assignment, doublets, reference pool
  expect_gte(sing[, mean(map$type[match(clone, map$clone)] == type)], 0.95)
  ab = a[grepl("cloneA", types) & grepl("cloneB", types)]
  expect_gt(nrow(ab), 0)
  expect_gte(mean(ab$doublet_like), 0.5)
  pool = a[ref_pool == TRUE]
  expect_gt(nrow(pool), 10)
  expect_gte(mean(pool$type == "normal" & !pool$mult), 0.98)
  # per-cell calls: inherited from the clone segments, mostly confirmed on the cells' own evidence
  cc = res$calls[level == "cell"]
  expect_true(all(cc$source %in% c("inherited", "confirmed")))
  expect_equal(cc$called, cc$score > cc$thr)
  expect_gt(cc[grepl("chr22", region), mean(source == "confirmed")], 0.8)
  expect_true(all(res$calls[level == "clone", called]))
  expect_true(any(grepl("the scorer", res$notes)))
  check_thresholds(res$thresholds)
})

test_that("caller_tumour: per-cell confirmation needs a positive score when the confirmation threshold is negative", {
  # a low null quantile makes the confirmation thresholds negative; rows scoring between the threshold and 0 stay
  # inherited, rows above 0 are confirmed, and the thresholds table keeps the quantiles
  p = modifyList(caller_defaults(), list(null_q = 0.05))
  res = caller_tumour(tum2_input(), params = p, verbose = FALSE)
  cc = res$calls[level == "cell"]
  expect_gt(sum(res$thresholds$thr < 0), 0)
  expect_gt(nrow(cc[thr < score & score <= 0]), 0)
  expect_false(any(cc[score <= 0, called]))
  expect_true(all(cc[score <= 0, source] == "inherited"))
  expect_identical(cc$called, cc$score > pmax(cc$thr, 0))
  expect_identical(cc$source == "confirmed", cc$called)
})

test_that("caller_tumour: the defaults of confirm_sided and perm_decision are today's code paths", {
  # all-default results equal the run with the two options spelled out at their pre-option behaviour (the run before
  # these options existed is bit-identical: assignments, segments, calls; checked against the previous release)
  d = clone_defaults()
  expect_identical(d[c("confirm_sided", "perm_decision")], list(confirm_sided = "two", perm_decision = "quantile"))
  r0 = tum2_result()
  r1 = caller_tumour(tum2_input(), opts = list(confirm_sided = "two", perm_decision = "quantile"), verbose = FALSE)
  for (nm in c("assignments", "segments", "calls", "clones", "thresholds", "profiles", "events", "null_fit", "notes")) expect_identical(r1[[nm]], r0[[nm]])
  expect_false("p" %in% names(r0$null_fit$clones$tests))
})

test_that("caller_tumour stops on unknown or invalid tumour options before any work", {
  inp = tum2_input()
  expect_error(caller_tumour(inp, opts = list(split_pass = TRUE), verbose = FALSE), "split_pass")
  expect_error(caller_tumour(inp, opts = list(ref_null = "x"), verbose = FALSE), "ref_null")
  expect_error(caller_tumour(inp, opts = list(confirm_null = "x"), verbose = FALSE), "should be one of")
  expect_error(caller_tumour(inp, opts = list(confirm_sided = "x"), verbose = FALSE), "should be one of")
  expect_error(caller_tumour(inp, opts = list(perm_decision = "x"), verbose = FALSE), "should be one of")
  expect_error(caller_tumour(inp, opts = list(bogus = 1), verbose = FALSE), "unknown option")
  expect_error(caller_tumour(inp, opts = list(profile_orient = "window"), verbose = FALSE), "unknown option")
  expect_identical(lasco:::check_clone_opts(list()), clone_defaults())
  expect_identical(lasco:::check_clone_opts(list(split_pass = "disagree"))$split_pass, "disagree")
  # segment_clone() rules: clone_defaults() keys with segment_clone()'s defaults, checked as numbers >= 0
  rules = c("min_excess", "max_contra", "bal_frac", "min_bal_len", "gain_support")
  expect_equal(clone_defaults()[rules], lapply(formals(segment_clone)[rules], eval))
  expect_identical(lasco:::check_clone_opts(list(max_contra = Inf, min_excess = 0, gain_support = 0.5))[rules],
                   list(min_excess = 0, max_contra = Inf, bal_frac = 0.75, min_bal_len = 2e7, gain_support = 0.5))
  expect_error(caller_tumour(inp, opts = list(gain_support = -0.1), verbose = FALSE), "gain_support")
  expect_error(caller_tumour(inp, opts = list(bal_frac = -1), verbose = FALSE), "bal_frac")
  expect_error(caller_tumour(inp, opts = list(min_bal_len = "x"), verbose = FALSE), "min_bal_len")
})

test_that("check_clone_opts rejects out-of-range tumour options with a clear error; the defaults pass", {
  chk = lasco:::check_clone_opts
  expect_identical(chk(list()), clone_defaults())
  bad = list(em_rounds = 0, em_rounds = 1.5, q = 1, q = 0, p_switch = -0.1, min_post = 1, mix_w = c(0.5, 1), mix_prior = 1,
             multiplet_prob = 1.2, min_size = 0, n_perm = NA_real_, min_win = "3", size_small = 0, trunk_dist = -1,
             depth_delta = -0.1, same_dist = -1, split_depth = NA, repass = "yes", classes = "bogus", classes = character())
  for (i in seq_along(bad)) {
    k = names(bad)[i]
    expect_error(chk(stats::setNames(list(bad[[i]]), k)), paste0("opts\\$", k, " must be"), info = k)
  }
  ok = chk(list(em_rounds = 1, q = 0.99, mix_w = 0.5, mix_prior = 0, multiplet_prob = 1, n_nb_trunk = Inf, allelic_exclude = character()))
  expect_equal(ok$em_rounds, 1)
  expect_identical(ok$allelic_exclude, character())
})

test_that("caller_tumour without allele votes stops with a clear error", {
  inp = tum2_input()
  i1 = inp
  i1$votes = i1$votes[0]
  expect_error(caller_tumour(i1, verbose = FALSE), "caller_tumour: no allele votes")
  i2 = inp
  i2$rho = NA_real_
  i2$features = copy(i2$features)[, `:=`(nA = 0, nB = 0, n_hap = 0)]
  expect_error(caller_tumour(i2, verbose = FALSE), "caller_tumour: no allele votes")
})

test_that("caller_tumour notes degenerate nulls: no control rows for the reference cleaning, no or few confirmation null rows", {
  # the notes themselves
  cn = lasco:::confirm_null_notes
  expect_identical(cn(ref_thr = 2.5, n_null = c(a = 20000, b = 15000), q = 0.999), character())
  expect_identical(cn(ref_thr = NA_real_), character())
  expect_match(cn(ref_thr = Inf), "no control rows to calibrate the allelic threshold \\(Inf\\), so no cell was removed")
  expect_match(cn(n_null = c(segment = 0)), "no null rows .* every threshold is Inf and no cell call is confirmed")
  few = cn(n_null = c(h1 = 20000, h2 = 900, h3 = 0), q = 0.999)
  expect_length(few, 1)
  expect_match(few, "2 of 3 hypotheses have fewer than 10000 null rows .*: h2 900, h3 0;")
  # in the run: control regions that are all filtered out leave the reference cleaning without control rows
  inp = tum2_input()
  ctl0 = data.table(region = character(), chrom = character(), start = numeric(), end = numeric())
  res = caller_tumour(inp, control_regions = ctl0, verbose = FALSE)
  expect_true(any(grepl("reference pool cleaning: no control rows", res$notes)))
  expect_true(is.infinite(res$null_fit$ref_thr))
  expect_false(any(grepl("reference pool cleaning", tum2_result()$notes)))
})

test_that("check_clone_opts accepts the values the options allow: no cap, zero lengths and sizes", {
  chk = lasco:::check_clone_opts
  for (o in list(list(max_cells = Inf), list(max_leaves = Inf), list(max_leaves_trunk = Inf), list(trunk_dist = 0),
                 list(small_clone = 0), list(control_min_len = 0), list(member_post = 0), list(member_post = 1)))
    expect_no_error(chk(o))
  for (k in c("max_cells", "trunk_dist", "small_clone", "control_min_len", "member_post"))
    for (bad in list(-1, NA_real_, c(1, 2), numeric()))
      expect_error(chk(stats::setNames(list(bad), k)), paste0("opts\\$", k, " must be"), info = k)
  expect_error(chk(list(max_cells = 2.5)), "opts\\$max_cells must be one whole number >= 1 or Inf")
  expect_error(chk(list(small_clone = 1.5)), "opts\\$small_clone must be one whole number >= 0")
  expect_error(chk(list(member_post = 1.5)), "opts\\$member_post must be one number in \\[0, 1\\]")
  expect_error(chk(list(min_size = 0)), "opts\\$min_size must be one whole number >= 1, not 0")
  expect_error(chk(list(mix_w = c(0.5, 1))), "opts\\$mix_w must be numbers strictly between 0 and 1")
})

test_that("assign_cells keeps the normal clone N0 as a hypothesis when no cell is labelled N0", {
  res = tum2_result()
  inp = tum2_input()
  tr = sim_truth(sim_tum2)
  # N0 replaces the event-free clone(s); no member is labelled N0 (as when no fitted clone was replaced)
  sg0 = as.data.table(res$segments)[clone != "N0"]
  K0 = unique(sg0$clone)
  nn = add_normal_clone(list(segments = sg0, fit = list(par = data.table(clone = K0, c = 0.9, a = 0.9, rho = 0.01, s_sys = 0))), 1e7)
  expect_true("N0" %in% nn$st$segments$clone)
  members = as.data.table(res$assignments)[assigned == TRUE & !clone %in% c(nn$replaced, "N0"), .(cell, clone)]
  expect_false("N0" %in% members$clone)
  pieces = segment_pieces(nn$st$segments, inp$regions)
  fp = list(features = region_features(inp, pieces), pieces = pieces, votes = inp$votes, atoms = inp$atoms, cells = inp$cells$cell)
  par = as.data.table(nn$st$fit$par)[clone != "N0"]                      # no N0 row: c = median c, a = 1
  asg = assign_cells(fp, members, nn$st$segments, inp$null_fit$tpar, inp$null_fit$rho, par = par, mixtures = FALSE)
  expect_true("N0" %in% colnames(attr(asg, "ll")))
  a = merge(asg, tr, by = "cell")
  expect_gte(a[type == "normal" & mult == FALSE, mean(clone == "N0")], 0.9)
  expect_lte(a[type != "normal" & mult == FALSE, mean(clone == "N0")], 0.05)
})

test_that("control_regions and segment_pieces partition the clone breakpoints", {
  res = tum2_result()
  pcs = segment_pieces(res$segments, tum2_input()$regions)
  check_regions(pcs)
  expect_true(all(grepl("^seg\\|all\\|", pcs$region)))
  expect_equal(pcs[chrom == "chr2", sort(unique(c(start, end)))], c(0, 10e6, 25e6, 40e6))
  ctl = control_regions(res$segments, min_len = 5e6)
  expect_true(all(ctl$end - ctl$start >= 5e6))
  expect_true(all(c("seg|control|chr2:0-10000000", "seg|control|chr8:0-15000000") %in% ctl$region))
  expect_false(any(ctl$chrom %in% c("chr1", "chr21", "chr22")))
})

test_that("region_features sums the 1 Mb windows inside each region and scales by the cell's class sd_null", {
  inp = clone_input(tum2_input())
  rg = inp$regions[class %in% c("5Mb", "20Mb", "arm")]
  cc = inp$cells$cell[c(1, 50, 120)]
  d = region_features(inp, rg, cells = cc, sd_floor = 0.1)
  expect_equal(nrow(d), nrow(rg) * length(cc))
  expect_setequal(names(d), c("cell", "region", "x", "e", "class", "sd_class", "chrom", "log2ratio", "sd_null", "z", "n_frag", "stratum"))
  # windows fully inside the region, by hand
  wt = inp$win$windows
  r = rg[class == "20Mb"][2]
  w = wt[chrom == r$chrom & start >= r$start & end <= r$end, window]
  expect_equal(d[cell == cc[2] & region == r$region, x], sum(inp$win$x[w, cc[2]]))
  expect_equal(d[cell == cc[2] & region == r$region, e], sum(inp$win$e[w, cc[2]]))
  # Mb-aligned tiles: the same counts as the bin-level feature table, the cell's sd_null of the class
  f = inp$features[cell %in% cc & class == "5Mb", .(cell, region, x0 = x, e0 = e, sd0 = sd_null)]
  m = merge(d, f, by = c("cell", "region"))
  expect_equal(nrow(m), nrow(f))
  expect_equal(m$x, m$x0)
  expect_equal(m$e, m$e0)
  expect_equal(m$sd_null, m$sd0)
  expect_equal(d$z, d$log2ratio / pmax(d$sd_null, 0.1))
  expect_equal(d$log2ratio, log2((d$x + 0.5) / (d$e + 0.5)))
  # a class missing from the features takes a nearest available class's sd_null (50Mb: arm and 20Mb are one step away)
  r2 = copy(r)[, `:=`(region = "x|1", class = "50Mb", sd_class = "50Mb")]
  d2 = region_features(inp, r2, cells = cc[1])
  expect_true(d2$sd_null %in% inp$features[cell == cc[1] & sd_class %in% c("arm", "20Mb"), unique(sd_null)])
  expect_error(region_features(within(unclass(inp), win <- NULL), rg), "lacks the 1 Mb window depth")
})

test_that("region_block_votes sums the votes of overlapping regions as the feature step's per-layer layer_blocks", {
  inp = clone_input(tum2_input())
  rg = inp$regions[class %in% c("arm", "20Mb")]
  rb = lasco:::region_block_votes(inp$votes, inp$atoms, rg)
  m = lasco:::atom_region_map(inp$atoms, rg)
  expect_gt(max(m$layer), 1L)                     # arms and 20 Mb tiles overlap
  lb = rbindlist(lapply(sort(unique(m$layer)), function(l) lasco:::layer_blocks(inp$votes, m, l)))
  lb[, region := rg$region[ri]]
  x = merge(rb, lb, by = c("cell", "region", "ps"))
  expect_equal(nrow(x), nrow(rb))
  expect_equal(nrow(x), nrow(lb))
  expect_equal(x$nA.x, x$nA.y)
  expect_equal(x$nB.x, x$nB.y)
  # one block id per region x phase set, numbered in order of first appearance
  expect_equal(uniqueN(rb[, .(region, ps)]), max(rb$blk))
  expect_equal(unique(rb$blk), seq_len(max(rb$blk)))
})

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

# ---- perm_decision: the merge / split test's decision rule ---------------------------------------------------------

test_that("perm_decide: false-different rate on exchangeable groups ~6 / 1,000 (quantile of 200) vs <= 1 / 1,000 (p-value)", {
  # exchangeable groups: |difference of means| of two random halves of 40 iid values, the null by permuting the labels
  n_rep = 20000
  run = function(dec, seed) {
    set.seed(seed)
    rbindlist(lapply(seq_len(n_rep), function(r) {
      x = stats::rnorm(40)
      st = function(g) abs(sum(x[g]) - sum(x[-g]))
      d = lasco:::perm_decide(st(1:20), function() st(sample.int(40, 20)), q = 0.999, n_perm = 200, perm_decision = dec)
      list(differ = d$differ, n_perm = d$n_perm, p = d$p)
    }))
  }
  rq = run("quantile", 21); rp = run("pvalue", 22)
  ci = function(k) signif(1000 * stats::binom.test(k, n_rep)$conf.int, 3)
  message(sprintf("exchangeable groups, %d tests: quantile (n_perm 200, q 0.999) %d false differ = %.2f / 1,000 (95%% CI %s); ",
                  n_rep, sum(rq$differ), 1000 * mean(rq$differ), paste(ci(sum(rq$differ)), collapse = "-")),
          sprintf("pvalue %d = %.2f / 1,000 (95%% CI %s); mean permutations %.1f / %.1f",
                  sum(rp$differ), 1000 * mean(rp$differ), paste(ci(sum(rp$differ)), collapse = "-"), mean(rq$n_perm), mean(rp$n_perm)))
  # the quantile of 200 permutations: (n + 1 - h) / (n + 1) = 1.199 / 201 ~ 6 / 1,000, outside a binomial CI around 1 / 1,000
  expect_gt(mean(rq$differ), 0.0035); expect_lt(mean(rq$differ), 0.0085)
  expect_lt(stats::binom.test(sum(rq$differ), n_rep, 0.001, alternative = "greater")$p.value, 1e-6)
  # the p-value decision keeps 1 / 1,000 (exact under exchangeability)
  expect_gt(stats::binom.test(sum(rp$differ), n_rep, 0.001, alternative = "greater")$p.value, 0.001)
  expect_lte(mean(rp$differ), 0.002)
  # every "different" ran all 999 permutations at p = 1 / 1,000; "same" stops early (mean ~ log(999) permutations)
  expect_true(all(rp[differ == TRUE, n_perm] == 999))
  expect_true(all(abs(rp[differ == TRUE, p] - 0.001) < 1e-12))
  expect_true(all(rp[differ == FALSE, p] > 0.001))
  expect_lt(mean(rp$n_perm), 30)
  expect_identical(lasco:::perm_min(0.999), 999L)
  expect_identical(lasco:::perm_min(0.99), 99L)
  expect_identical(lasco:::perm_min(0.95), 19L)
})

test_that("perm_decide: the p-value early stop is exact (same verdict as the full run) and the quantile path is unchanged", {
  for (r in 1:200) {
    set.seed(r)
    obs = stats::rnorm(1, 2.5)
    nul = stats::rnorm(1200)
    i = 0; draw = function() { i <<- i + 1; nul[i] }
    e = lasco:::perm_decide(obs, draw, 0.999, 200, TRUE, "pvalue")
    i = 0
    f = lasco:::perm_decide(obs, draw, 0.999, 200, FALSE, "pvalue")
    expect_identical(e$differ, f$differ)
    expect_equal(f$n_perm, 999)
    expect_equal(f$p, (1 + sum(nul[1:999] >= obs)) / 1000)
    expect_identical(f$differ, f$p <= 0.001)
    # n_perm above the minimum: up to max(n_perm, 999) permutations, p <= 1 - q
    i = 0
    g = lasco:::perm_decide(obs, draw, 0.999, 1200, FALSE, "pvalue")
    expect_equal(g$n_perm, 1200)
    expect_identical(g$differ, (1 + sum(nul >= obs)) / 1201 <= 0.001)
  }
  # quantile: the loop of split_test before perm_decision (type-7 quantile of the draws, early stops)
  set.seed(5); nul = stats::rexp(200); obs = 4
  i = 0; draw = function() { i <<- i + 1; nul[i] }
  d = lasco:::perm_decide(obs, draw, 0.999, 200, FALSE, "quantile")
  expect_equal(d$thr, unname(stats::quantile(nul, 0.999, type = 7)))
  expect_identical(d$differ, obs > d$thr)
})

test_that("split_test(perm_decision = \"pvalue\") separates sim_tum2's clones and keeps one clone together", {
  inp = tum2_input()
  cells = inp$cells$cell
  tr = sim_truth(sim_tum2)[mult == FALSE]
  cd = contrast_data(inp$features, inp$votes, inp$atoms, inp$regions, cells)
  ia = match(tr[type == "cloneA", cell], cells); ib = match(tr[type == "cloneB", cell], cells)
  t0 = Sys.time()
  dd = split_test(cd, ia, ib, inp$null_fit$rho, perm_decision = "pvalue")
  tm = as.numeric(difftime(Sys.time(), t0, units = "secs"))
  expect_true(dd$differ)
  expect_equal(dd$n_perm, 999)
  expect_equal(dd$p, 1 / 1000)
  set.seed(3); sa = sample(ia, 30); sb = sample(setdiff(ia, sa), 30)
  ss = split_test(cd, sa, sb, inp$null_fit$rho, perm_decision = "pvalue")
  expect_false(ss$differ)
  expect_lt(ss$n_perm, 999)
  expect_gt(ss$p, 0.001)
  message(sprintf("split_test pvalue: cloneA vs cloneB %d permutations in %.1f s; a random split of cloneA stops after %d", dd$n_perm, tm, ss$n_perm))
  # the default is the quantile decision without a p column
  dq = split_test(cd, ia, ib, inp$null_fit$rho)
  expect_false("p" %in% names(dq))
  expect_identical(dq, split_test(cd, ia, ib, inp$null_fit$rho, perm_decision = "quantile"))
})

test_that("caller_tumour(perm_decision = \"pvalue\") on sim_tum2: same clones, p in the tests, the run notes count the tests", {
  r0 = tum2_result()
  t0 = Sys.time()
  r1 = clone_cached("clones_tum2_pvalue", function() caller_tumour(tum2_input(), opts = list(perm_decision = "pvalue"), verbose = FALSE))
  tm = as.numeric(difftime(Sys.time(), t0, units = "secs"))
  tr = sim_truth(sim_tum2)
  a = merge(r1$assignments, tr, by = "cell")[mult == FALSE]
  expect_gte(clone_ari(a$clone, a$type), 0.9)
  tt = r1$null_fit$clones$tests
  expect_true("p" %in% names(tt))
  expect_true(all(tt[differ == TRUE, n_perm] >= 999))
  expect_true(all(tt$differ == (tt$p <= 0.001)))
  expect_false("p" %in% names(r0$null_fit$clones$tests))
  nt = grep("^split tests", r1$notes, value = TRUE)
  expect_length(nt, 1)
  expect_match(nt, "perm_decision pvalue")
  expect_match(grep("^split tests", r0$notes, value = TRUE), "perm_decision quantile.*6.0 / 1,000")
  message("sim_tum2 perm_decision pvalue: ", round(tm), " s; ", nt, "\n  default: ", grep("^split tests", r0$notes, value = TRUE),
          "\n  global tests (pvalue): ", nrow(tt), ", permutations ", sum(tt$n_perm), " (quantile: ", nrow(r0$null_fit$clones$tests), ", ",
          sum(r0$null_fit$clones$tests$n_perm), ")")
})

# ---- sim_tum3: the confirmation null refitted on the reference pool, matched null --------------------------------
# sim_tum2's clones at half the depth with an attenuated allele signal (clone a ~ 0.7). The input rho is inflated 10x,
# as in tumour samples, where call_scn fits it on copy-number-flat cells that partly carry tumour haplotypes.
# 5 Mb control pieces: sim_tum3 has two (chr2 0-10 Mb, chr8 0-15 Mb), none at the default 20 Mb.

tum3_input = function() clone_cached("clones_tum3_input", function() clone_sim_input(sim_tum3))
tum3_inflated = function() clone_cached("clones_tum3_inflated", function() {
  x = tum3_input()
  x$null_fit$rho = 10 * x$null_fit$rho
  x
})
tum3_run = function(name, opts = list()) clone_cached(paste0("clones_tum3_", name), function()
  caller_tumour(tum3_inflated(), opts = c(list(control_min_len = 5e6), opts), verbose = FALSE))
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

# ---- confirm_sided: one-sided per-cell confirmation (clone-oriented votes) ---------------------------------------------

test_that("b_score_hyp: two-sided confirms a cell whose opposite homologue is imbalanced; confirm_sided \"one\" does not", {
  # votes oriented by the clone (haplotype A = the clone's major haplotype): 40 / 40 vs 0 / 40, depth at the loss shift
  x = data.table(cell = c("same", "opposite"), region = "r", class = "arm", stratum = "x", z = -5, sd_null = 0.2,
                 nA = c(40, 0), n_hap = 40)
  p = caller_defaults()
  s2 = lasco:::b_score_hyp(x, "loss", -1, 0.95, NULL, 0.01, p, cn = 1L)
  s1 = lasco:::b_score_hyp(x, "loss", -1, 0.95, NULL, 0.01, p, cn = 1L, sided = "one")
  expect_identical(lasco:::b_score_hyp(x, "loss", -1, 0.95, NULL, 0.01, p, cn = 1L, sided = "two"), s2)
  expect_equal(s2$s_comb[1], s2$s_comb[2])
  expect_gt(s2$s_comb[2], 15)
  expect_equal(s1$s_comb[1], s2$s_comb[1])
  expect_lt(s1$s_comb[2], -20)
  # b_score (cell_state_scores rows) passes it through
  rows = data.table(cell = c("same", "opposite"), region = "r", sd_class = "arm", stratum = "x", z = -5, sd_null = 0.2,
                    nA_o = c(40, 0), n_o = 40, label = "loss", cn = 1L, c = 1, a = 1, f_state = 0.95, base_ = 2L)
  b1 = lasco:::b_score(rows, NULL, 0.01, p, sided = "one")
  expect_equal(b1$s_comb, s1$s_comb)
  expect_equal(lasco:::b_score(rows, NULL, 0.01, p)$s_comb, s2$s_comb)
  expect_identical(lasco:::check_clone_opts(list())$confirm_sided, "two")
  expect_error(lasco:::check_clone_opts(list(confirm_sided = "both")), "should be one of")
})

# per-event confirmed rate of the tumour cells (singlets of the truth type) and false confirmations: confirmed calls on
# singlets whose truth type does not carry the event (normal cells, the other clone)
tum_conf_table = function(res, sim) {
  tr = sim_truth(sim)
  x = merge(res$calls[level == "cell"], tr, by = "cell")[mult == FALSE]
  ev = data.table(chrom = c("chr8", "chr21", "chr22", "chr2", "chr1"), carrier = c("cloneA|cloneB", "cloneA", "cloneB", "cloneB", "cloneB"))
  x = merge(x, ev, by = "chrom")
  x[, carries := mapply(grepl, carrier, type)]
  x[, .(n_true = sum(carries), conf_true = mean(source[carries] == "confirmed"), n_false = sum(!carries),
        conf_false = sum(source[!carries] == "confirmed")), by = chrom][order(chrom)]
}

test_that("confirm_sided \"one\": assignments and segments unchanged, events still confirmed, control false confirmations at the null rate", {
  for (nm in c("tum2", "tum3")) {
    r0 = if (nm == "tum2") tum2_result() else tum3_run("matched")
    r1 = if (nm == "tum2") clone_cached("clones_tum2_one", function() caller_tumour(tum2_input(), opts = list(confirm_sided = "one"), verbose = FALSE)) else
      tum3_run("one", list(confirm_sided = "one"))
    sim = if (nm == "tum2") sim_tum2 else sim_tum3
    # confirmation is after assignment: clones, assignments and segments are those of the default run
    expect_identical(r1$assignments, r0$assignments)
    expect_identical(r1$segments, r0$segments)
    expect_identical(r1$clones, r0$clones)
    expect_identical(r1$params$tumour$confirm_sided, "one")
    expect_true(any(grepl("one-sided", r1$notes)))
    c0 = tum_conf_table(r0, sim); c1 = tum_conf_table(r1, sim)
    message(nm, " confirmed rate per event (two-sided / one-sided):\n",
            paste(capture.output(print(merge(c0, c1, by = c("chrom", "n_true", "n_false"), suffixes = c(".two", ".one")))), collapse = "\n"))
    # true events stay confirmed (within 10 points of the two-sided rate) ...
    m = merge(c0, c1, by = "chrom", suffixes = c(".two", ".one"))
    expect_true(all(m$conf_true.one >= m$conf_true.two - 0.1))
    # ... and the held-out false confirmations of the matched null stay at the budget
    cn = r1$null_fit$confirm_null
    if (!is.null(cn) && nrow(cn[hyp == "all" & kind == "control"])) {
      message(nm, " held-out false confirmations per 1,000 (two / one): control ",
              signif(r0$null_fit$confirm_null[hyp == "all" & kind == "control", per_1000], 3), " / ",
              signif(cn[hyp == "all" & kind == "control", per_1000], 3), ", pool ",
              signif(r0$null_fit$confirm_null[hyp == "all" & kind == "pool", per_1000], 3), " / ",
              signif(cn[hyp == "all" & kind == "pool", per_1000], 3))
      expect_lte(cn[hyp == "all" & kind == "control", per_1000], 5)
      expect_lte(cn[hyp == "all" & kind == "all", per_1000], 3)
    }
    cc = r1$calls[level == "cell"]
    expect_equal(cc$called, cc$score > pmax(cc$thr, 0))            # the calling rule: above the threshold and 0
    check_calls(r1$calls)
  }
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

# ---- coverage-free allele scale, same-state posteriors, drift-aware split test -------------------------------------

# contrast data by hand: per cell x phase block counts nA / nB (cells x blocks matrices), blocks -> regions; depth L = 0
fake_cdata = function(nA, nB, blk_region, regions) {
  nc = nrow(nA)
  ii = which(nA + nB > 0, arr.ind = TRUE)
  trip = data.table(ci = ii[, 1], blk = ii[, 2], nA = as.numeric(nA[ii]), nB = as.numeric(nB[ii]))
  cells = paste0("c", seq_len(nc))
  structure(list(L = matrix(0, nc, length(regions), dimnames = list(cells, regions)), regions = regions, cells = cells,
                 MA = Matrix::sparseMatrix(i = trip$ci, j = trip$blk, x = trip$nA, dims = dim(nA)),
                 MB = Matrix::sparseMatrix(i = trip$ci, j = trip$blk, x = trip$nB, dims = dim(nA)),
                 blk_region = blk_region, trip = trip), class = "contrast_data")
}

# votes of cells with latent haplotype-A shares p (one per cell) and depth n per block, in blocks of random orientation
fake_block_votes = function(p, n, n_blk = 6, seed = 1) {
  set.seed(seed)
  flip = stats::runif(n_blk) < 0.5
  nn = matrix(stats::rpois(length(p) * n_blk, rep(n, n_blk)), length(p))
  a = matrix(stats::rbinom(length(nn), as.vector(nn), rep(p, n_blk)), length(p))
  nA = a; nA[, flip] = (nn - a)[, flip]
  list(nA = nA, nB = nn - nA)
}

test_that("clone_feature_matrix(allele = \"fraction\"): deep and shallow cells of one clone get the same allelic value", {
  set.seed(1)
  n = c(rep(20, 60), rep(200, 60), 2)
  nA = stats::rbinom(length(n), n, 0.75)
  f = data.table(cell = paste0("c", seq_along(n)), region = rep(c("r1", "r2"), each = length(n)), class = "arm", eligible = TRUE,
                 z = 0, nA = c(nA, stats::rbinom(length(n), n, 0.5)), nB = 0, orient = "pseudobulk")
  f[, nB := c(n, n) - nA]
  dif = function(X) mean(X[61:120, "a|r1"]) - mean(X[1:60, "a|r1"])
  Xz = clone_feature_matrix(f, "arm", rho = 0.01)
  expect_identical(clone_feature_matrix(f, "arm", rho = 0.01, allele = "z"), Xz)
  Xf = clone_feature_matrix(f, "arm", rho = 0.01, allele = "fraction")
  expect_gt(dif(Xz), 1.5)                            # z: deep cells ~2x further from 0 (sqrt(n) growth)
  expect_lt(abs(dif(Xf)), 0.6)                       # fraction: same expectation at any depth
  # same scale as z for a cell at the region's median depth; a cell below min_n gets the region's mean, not 0
  expect_equal(mean(Xf[1:120, "a|r1"]), 0.25 / sqrt(0.25 * (1 + 109 * 0.01) / 110), tolerance = 0.1)
  expect_equal(Xf[121, "a|r1"], mean(Xf[1:120, "a|r1"]))
  expect_equal(Xz[121, "a|r1"], 0)
  expect_error(clone_feature_matrix(f, "arm", rho = 0.01, allele = "x"), "should be one of")
})

test_that("contrast_stat(allele = \"fraction\" / \"centred\"): no allelic difference between deep and shallow cells of one clone", {
  # 40 deep (8 votes per block) and 40 shallow (1 per block) cells, all at haplotype share 0.8, one region of 6 blocks
  v = fake_block_votes(rep(0.8, 80), rep(c(8, 1), each = 40), seed = 2)
  cd = fake_cdata(v$nA, v$nB, rep(1L, 6), "r1")
  deep = 1:40; shallow = 41:80
  al = function(allele, a = deep, b = shallow) contrast_stat(cd, a, b, rho = 0.01, allele = allele)$by_region$allelic
  expect_identical(contrast_stat(cd, deep, shallow, rho = 0.01)$by_region, contrast_stat(cd, deep, shallow, rho = 0.01, allele = "z")$by_region)
  expect_gt(al("z"), 8)                              # z: the depth strata differ
  expect_lt(al("fraction"), 4)
  expect_lt(al("centred"), 4)
  # a real difference of the share (0.8 vs 0.6 at the same depth) stays large under every scale
  w = fake_block_votes(rep(c(0.85, 0.55), each = 40), rep(4, 80), seed = 3)
  cd2 = fake_cdata(w$nA, w$nB, rep(1L, 6), "r1")
  for (s in c("z", "fraction", "centred")) expect_gt(contrast_stat(cd2, 1:40, 41:80, rho = 0.01, allele = s)$by_region$allelic, 8)
})

test_that("pop_modes: a skewed drifting population has one mode, a 15 % subclone adds a second one", {
  set.seed(4)
  n = round(stats::rlnorm(400, log(12), 0.4)) + 2                  # votes per block (6 blocks)
  # one clone at share 0.7 with a skewed cell-level drift (beta, rho 0.1); the same plus 60 cells at 0.97
  p1 = stats::rbeta(400, 0.7 * 9, 0.3 * 9)
  p2 = c(stats::rbeta(340, 0.5 * 30, 0.5 * 30), stats::rbeta(60, 0.97 * 60, 0.03 * 60))
  v1 = fake_block_votes(p1, n, seed = 5); v2 = fake_block_votes(p2, n, seed = 6)
  cd1 = fake_cdata(v1$nA, v1$nB, rep(1L, 6), "r1"); cd2 = fake_cdata(v2$nA, v2$nB, rep(1L, 6), "r1")
  set.seed(7); m1 = lasco:::pop_modes(cd1, 1:400, 1L)
  set.seed(7); m2 = lasco:::pop_modes(cd2, 1:400, 1L)
  expect_false(m1$multimodal)
  expect_gt(m1$p, 0.01)
  expect_true(m2$multimodal)
  expect_lte(m2$p, 0.01)
  # the antimode separates the subclone from the rest
  expect_gt(m2$cut, 0.6); expect_lt(m2$cut, 0.92)
  expect_gt(mean(m2$x[341:400] > m2$cut, na.rm = TRUE), 0.9)
  expect_lt(mean(m2$x[1:340] > m2$cut, na.rm = TRUE), 0.1)
  expect_equal(length(m2$x), 400)
  expect_true(all(is.na(lasco:::pop_modes(cd2, 1:200, 1L)$x[201:400])))   # only the population's cells
})

test_that("split_test(drift_test = \"modes\"): leaves cut from a continuous drift merge, a real subclone stays", {
  set.seed(8)
  # one clone whose cells' shares drift continuously (beta, rho 0.1) on one region: a = the cells above the median share,
  # b = the rest (what a discovery on drift-sharing halves produces); the permutation contrast calls them different
  p = stats::rbeta(300, 0.7 * 9, 0.3 * 9)
  v = fake_block_votes(p, rep(6, 300), seed = 9)
  cd = fake_cdata(v$nA, v$nB, rep(1L, 6), "r1")
  a = which(p > stats::median(p)); b = which(p <= stats::median(p))
  t0 = split_test(cd, a, b, rho = 0.01, seed = 1)
  t1 = split_test(cd, a, b, rho = 0.01, seed = 1, drift_test = "modes", pop = list(idx = seq_len(300)))
  expect_true(t0$differ)
  expect_true(t1$differ_contrast)
  expect_false(t1$by_depth)
  expect_false(t1$discrete)
  expect_false(t1$differ)
  expect_identical(t1[, names(t0), with = FALSE][, differ := TRUE], t0)       # the contrast's columns are unchanged
  # a real subclone: 60 cells at share 0.97 among 240 at 0.5, both drifting
  q = c(stats::rbeta(60, 0.97 * 60, 0.03 * 60), stats::rbeta(240, 0.5 * 30, 0.5 * 30))
  w = fake_block_votes(q, rep(6, 300), seed = 10)
  cd2 = fake_cdata(w$nA, w$nB, rep(1L, 6), "r1")
  t2 = split_test(cd2, 1:60, 61:300, rho = 0.01, seed = 1, drift_test = "modes")
  expect_true(t2$discrete)
  expect_true(t2$differ)
  expect_gte(t2$mode_sep, 0.5)
})

test_that("split_test(drift_test = \"modes_event\"): an event in one set only stays different; a drift cut still merges", {
  set.seed(11)
  # 170 balanced cells (normal) and a set of 30 in which 22 carry LOH-like imbalances on two chromosomes (tumour cells
  # with a few normal ones), 9 votes per cell and chromosome, no drift
  p = c(rep(0.5, 170), rep(c(0.92, 0.5), c(22, 8)))
  v = fake_block_votes(p, rep(3, 200), seed = 12)
  cd = fake_cdata(v$nA, v$nB, rep(1:2, each = 3), c("chr1p", "chr2p"))
  a = 1:170; b = 171:200
  t0 = split_test(cd, a, b, rho = 0.01, seed = 1)
  tm = split_test(cd, a, b, rho = 0.01, seed = 1, drift_test = "modes")
  te = split_test(cd, a, b, rho = 0.01, seed = 1, drift_test = "modes_event")
  expect_true(t0$differ)
  expect_false(tm$differ)                         # no mode of its own in the population: "modes" merges
  expect_true(te$by_event)
  expect_true(te$differ)
  # the rule: the other set balanced on >= 75 % and >= 2 of the chromosomes where one set is imbalanced
  br = data.table(region = c("chr1p", "chr1q", "chr2p", "chr3p"), imbalance_a = c(0, 0.5, 1, 30), imbalance_b = c(20, 25, 15, 0),
                  share_a = c(0.5, 0.51, 0.49, 0.8), share_b = c(0.8, 0.85, 0.7, 0.5))
  expect_true(lasco:::event_absent(br, thr = 10))
  expect_false(lasco:::event_absent(br[1:2][, `:=`(imbalance_a = c(0, 12), share_a = c(0.5, 0.65))][], thr = 10))   # one chromosome, a has an event
  expect_true(lasco:::event_absent(br[1:2], thr = 10))                      # one chromosome, a event-free
  # a significant imbalance of only 0.02 (e.g. a few contaminating cells in a large set) is not an event
  expect_true(lasco:::event_absent(br[1:2][, `:=`(imbalance_a = c(0, 12), share_a = c(0.5, 0.52))][], thr = 10))
  br2 = copy(br)[, `:=`(imbalance_a = c(0, 5, 1, 30), share_a = c(0.5, 0.6, 0.49, 0.8))]   # chr1q: a imbalanced too
  expect_false(lasco:::event_absent(br2, thr = 10))                         # 1 of 2 chromosomes absent
  expect_false("by_event" %in% names(tm))
  expect_identical(tm[, names(t0), with = FALSE][, differ := TRUE], t0)
  # leaves cut from one drifting imbalanced clone: both sets imbalanced, so no event bypass; merged as with "modes"
  q = stats::rbeta(300, 0.7 * 9, 0.3 * 9)
  w = fake_block_votes(q, rep(6, 300), seed = 9)
  cd2 = fake_cdata(w$nA, w$nB, rep(1L, 6), "r1")
  a2 = which(q > stats::median(q)); b2 = which(q <= stats::median(q))
  t2 = split_test(cd2, a2, b2, rho = 0.01, seed = 1, drift_test = "modes_event", pop = list(idx = seq_len(300)))
  expect_true(t2$differ_contrast)
  expect_false(t2$by_event)
  expect_false(t2$differ)
})

test_that("assign_cells(same_groups): two clones with the same states no longer split each cell's posterior", {
  inp0 = tum2_input(); inp = clone_input(inp0)
  r0 = tum2_result()
  sg = copy(r0$segments); cl_ = copy(r0$clones); par0 = copy(r0$null_fit$clones$par)
  k = cl_[normal == FALSE & doublet == FALSE][order(-n_members), clone][1]
  sg2 = rbind(sg, copy(sg[clone == k])[, clone := "Kdup"])
  m = copy(r0$assignments)[confident == TRUE, .(cell, clone)]
  set.seed(1)
  half = m[clone == k, sample(cell, floor(.N / 2))]
  m[cell %in% half, clone := "Kdup"]
  par = rbind(par0, copy(par0[clone == k])[, clone := "Kdup"])
  tr = stats::setNames(rep("T1", length(unique(sg2$clone))), unique(sg2$clone))
  grp = stats::setNames(names(tr), names(tr)); grp["Kdup"] = k      # the twins form one group
  pieces = segment_pieces(sg2, inp$regions)
  fp = list(features = region_features(inp, pieces), pieces = pieces, votes = inp$votes, atoms = inp$atoms, cells = inp$cells$cell)
  a0 = assign_cells(fp, m, sg2, inp$tpar, inp$rho, par = par, params = caller_defaults(), trunks = tr)
  a1 = assign_cells(fp, m, sg2, inp$tpar, inp$rho, par = par, params = caller_defaults(), trunks = tr, same_groups = grp)
  kc = a0[clone %in% c(k, "Kdup"), cell]
  expect_lt(mean(a0[cell %in% kc, posterior] >= 0.9), 0.2)        # the posterior is split between the twins
  expect_gt(mean(a1[cell %in% kc, posterior] >= 0.9), 0.8)        # summed over the same-state group
  expect_equal(a1$post_clone, a0$posterior)
  expect_identical(a1$clone, a0$clone)
  expect_false("post_clone" %in% names(a0))
})

test_that("caller_tumour: coarse-clone defaults; the 0.1.1 values remain the old code paths; checked", {
  d = clone_defaults()
  expect_identical(d[c("disc_allele", "test_allele", "same_post", "drift_test", "gain_support")],
                   list(disc_allele = "fraction", test_allele = "centred", same_post = "group", drift_test = "modes_event",
                        gain_support = 0.3))
  r0 = tum2_result()
  r1 = caller_tumour(tum2_input(), opts = list(disc_allele = "z", test_allele = "z", same_post = "clone", drift_test = "none",
                                               gain_support = 0), verbose = FALSE)
  # the defaults run the drift test, the group posterior and the gain-support rule; the 0.1.1 values none of them
  expect_true("discrete" %in% names(r0$null_fit$clones$tests))
  expect_true("post_clone" %in% names(r0$assignments))
  expect_true("depth_ok" %in% names(r0$segments))
  expect_false(any(c("discrete", "post_clone") %in% c(names(r1$null_fit$clones$tests), names(r1$assignments))))
  expect_false("depth_ok" %in% names(r1$segments))
  check_segments(r1$segments)
  inp = tum2_input()
  for (k in c("disc_allele", "test_allele", "same_post", "drift_test"))
    expect_error(caller_tumour(inp, opts = stats::setNames(list("x"), k), verbose = FALSE), "should be one of")
  expect_identical(lasco:::check_clone_opts(list(drift_test = "modes_event"))$drift_test, "modes_event")
  expect_error(caller_tumour(inp, opts = list(disc_allele = "centred"), verbose = FALSE), "should be one of")
})

test_that("same_state_groups: the clones the same-state merge joins (one trunk, same states)", {
  sg = copy(tum2_result()$segments)
  k = sg[label != "neutral", .N, by = clone][order(-N), clone][1]
  sg2 = rbind(sg, copy(sg[clone == k])[, clone := "Kdup"])
  K = unique(sg2$clone)
  g1 = lasco:::same_state_groups(sg2, stats::setNames(rep("T1", length(K)), K), 5e6)
  expect_identical(unname(g1[c(k, "Kdup")]), rep(g1[[k]], 2))
  expect_equal(uniqueN(g1), uniqueN(sg$clone))
  expect_true(all(g1[setdiff(K, c(k, "Kdup"))] == setdiff(K, c(k, "Kdup"))))
  # different trunks are never grouped
  g2 = lasco:::same_state_groups(sg2, stats::setNames(ifelse(K == "Kdup", "T2", "T1"), K), 5e6)
  expect_identical(unname(g2["Kdup"]), "Kdup")
})

test_that("caller_tumour with the coverage-free / drift-aware opt-ins finds sim_tum2's clones and states", {
  r0 = tum2_result()
  r1 = clone_cached("clones_tum2_c2", function() caller_tumour(tum2_input(), opts = list(disc_allele = "fraction", test_allele = "centred",
                                                                                      same_post = "group", drift_test = "modes"), verbose = FALSE))
  tr = sim_truth(sim_tum2)[mult == FALSE]
  s0 = r0$assignments[tr, on = "cell", nomatch = NULL][doublet_like == FALSE]
  s1 = r1$assignments[tr, on = "cell", nomatch = NULL][doublet_like == FALSE]
  expect_gte(clone_ari(s1$clone, s1$type), clone_ari(s0$clone, s0$type) - 0.02)
  expect_equal(sum(!r1$clones$doublet), sum(!r0$clones$doublet))
  key = function(r) r$segments[label != "neutral", .(n = .N), by = .(chrom, state)][order(chrom, state)]
  expect_equal(key(r1), key(r0))
  tt = r1$null_fit$clones$tests
  expect_true(all(c("discrete", "differ_contrast", "by_depth", "mode_p", "mode_sep") %in% names(tt)))
  expect_true(all(tt$differ <= tt$differ_contrast))
  expect_true("post_clone" %in% names(r1$assignments))
  expect_identical(r1$params$tumour[c("disc_allele", "test_allele", "same_post", "drift_test")],
                   list(disc_allele = "fraction", test_allele = "centred", same_post = "group", drift_test = "modes"))
})

# ---- clone baseline (ploidy) fit: fit_clone_states(baseline = "fit"), the baseline grid, sim_tri ------------------

# fake clone profile with a clone baseline B: windows of 1 Mb on chr1-chr4 (40 each), log2 = c log2(cn / B) + noise
# (the profile is centred on its median window, whose copy number is B), votes Binomial(n_hap, 0.5 + a (f - 0.5))
fake_profile_b = function(states, B, clone = "K1", c_ = 0.8, a_ = 0.9, sd = 0.05, n_hap = 400, seed = 1) {
  set.seed(seed)
  n = length(states)
  w = data.table(chrom = rep(paste0("chr", 1:4), each = 40)[seq_len(n)], start = rep((0:39) * 1e6, 4)[seq_len(n)])
  w[, end := start + 1e6]
  w[, window := paste0(chrom, ":", format(start, scientific = FALSE, trim = TRUE))]
  nA_ = as.integer(sub(":.*", "", states)); nB_ = as.integer(sub(".*:", "", states))
  cn = nA_ + nB_; fs = ifelse(cn > 0, nA_ / cn, 0.5)
  w[, `:=`(clone = clone, ploidy = 2L, base = 2L, n_cells = 100L, log2 = c_ * log2(pmax(cn, 0.2) / B) + rnorm(.N, 0, sd),
           log2_se = sd)]
  x = rbinom(n, n_hap, 0.5 + a_ * (fs - 0.5))
  w[, `:=`(nA = x, n_hap = n_hap)]
  w[, `:=`(nB = n_hap - nA, f = nA / n_hap, f_se = sqrt(0.25 / n_hap), n_blocks = 20, ref = "median", size = 1e6)]
  w[]
}
# near-triploid genome: baseline 2:1, with 2:2, 1:1, 2:0, 3:0 and 4:0 stretches (median window: 3 copies)
tri_states = function() {
  s = rep("2:1", 160)
  s[11:30] = "2:2"          # chr1 10-30 Mb
  s[40 + 1:15] = "1:1"      # chr2 0-15 Mb
  s[40 + 26:40] = "2:0"     # chr2 25-40 Mb
  s[80 + 1:20] = "3:0"      # chr3 0-20 Mb
  s[120 + 31:40] = "4:0"    # chr4 30-40 Mb
  s
}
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

test_that("check_clone_opts: max_cn is a whole number in [5, 20]; a config file's max_cn reaches the caller's grid", {
  expect_equal(check_clone_opts(list())$max_cn, 8)
  expect_equal(check_clone_opts(list(max_cn = 5L))$max_cn, 5)
  for (bad in list(4, 21, 5.5, NA, NA_real_, Inf, c(5, 8), "8", TRUE))
    expect_error(check_clone_opts(list(max_cn = bad)), "max_cn", info = paste(format(bad), collapse = " "))
  tf = tempfile(fileext = ".yaml")
  writeLines(c("tumour:", "  max_cn: 5"), tf)
  o = check_clone_opts(caller_params(tf)$tumour)
  unlink(tf)
  expect_equal(o$max_cn, 5)
  expect_identical(lasco:::tumour_grid(o), cn_grid())                 # the grids of 0.2.1
  expect_identical(lasco:::tumour_grid(check_clone_opts(list())), cn_grid(8))
  expect_equal(lasco:::clone_state_grid(3, lasco:::tumour_grid(o)), lasco:::baseline_grid(3, max_cn = 5))
  expect_equal(max(lasco:::clone_state_grid(3, lasco:::tumour_grid(o))$cn), 7L)
  # caller_tumour() takes its grid from opts$max_cn (stopped at the grid, before any fit)
  testthat::local_mocked_bindings(tumour_grid = function(opts) stop("tumour_grid max_cn ", opts$max_cn), .package = "lasco")
  expect_error(caller_tumour(tum2_input(), opts = list(max_cn = 5), verbose = FALSE), "tumour_grid max_cn 5")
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

test_that("contrast_floor_note names the clones whose depth contrast is at the lower bound of its grid", {
  note = lasco:::contrast_floor_note
  # a near-triploid profile fitted at the diploid baseline: compressed scale, c at its floor 0.6
  p = fake_profile_b(tri_states(), B = 3)
  f2 = fit_clone_states(p, baseline = 2)
  expect_equal(f2$contrast_floor, 0.6)
  expect_equal(f2$par$c, 0.6)
  n2 = note(f2$par, f2$contrast_floor)
  expect_length(n2, 1)
  expect_match(n2, "lower bound of its grid \\(c = 0.6\\): K1 \\(baseline 2\\)")
  expect_match(n2, "off by one copy")
  # the same profile with the baseline fitted: c away from the floor, no note
  ff = fit_clone_states(p, baseline = "fit")
  expect_gt(ff$par$c, ff$contrast_floor)
  expect_length(note(ff$par, ff$contrast_floor), 0)
  # several clones, the normal clone N0 (c = a median, not fitted) is never named, the floor of a custom grid is used
  par = data.table(clone = c("C1", "C2", "C3", "N0"), c = c(0.6, 0.75, 0.6, 0.6), base = c(3, 2, 2, 2))
  expect_match(note(par, 0.6), "C1 \\(baseline 3\\), C3 \\(baseline 2\\);")
  expect_false(grepl("N0", note(par, 0.6)))
  expect_length(note(par, 0.5), 0)
  expect_match(note(par[, .(clone, c)], 0.75), "C2 \\(baseline 2\\)")   # no base column: diploid
  expect_length(note(par, NULL), 0)
  # the caller adds the note: none on sim_tum2 (every clone's c above 0.6)
  expect_true(all(tum2_result()$clones[clone != "N0", c] > 0.6))
  expect_false(any(grepl("lower bound of its grid", tum2_result()$notes)))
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

test_that("caller_tumour on a diploid tumour: ploidy \"fit\" and ploidy = 2 give identical results", {
  # every clone of sim_tum2 fits baseline 2, so the default run must be the ploidy = 2 run (the diploid code path of
  # 0.1.x): clone states, assignments and calls bit for bit
  r0 = tum2_result()
  expect_true(all(r0$clones$baseline == 2))
  r2 = clone_cached("clones_tum2_ploidy2", function() caller_tumour(tum2_input(), opts = list(ploidy = 2), verbose = FALSE))
  for (nm in c("clones", "segments", "assignments", "calls", "events", "profiles", "thresholds"))
    expect_identical(r2[[nm]], r0[[nm]], info = nm)
  expect_identical(setdiff(r0$notes, r2$notes), grep("^clone baselines", r0$notes, value = TRUE))
  expect_identical(setdiff(r2$notes, r0$notes), character())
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

test_that("confirmation null rows carry their own clone's baseline and contrast; cell_state_scores centres on them", {
  # two tumour clones at baseline 3 with different c, and the normal clone
  par = data.table(clone = c("C1", "C2", "N0"), c = c(0.9, 0.7, 0.8), a = c(0.95, 0.9, 1), base = c(3, 3, 2))
  asg = data.table(cell = c("a1", "a2", "b1", "n1", "u1"), clone = c("C1", "C1", "C2", "N0", "C9"))
  members = asg[clone != "C9"]
  regs = data.table(region = c("r1", "rx"), chrom = c("chr1", "chrX"))
  rows = lasco:::confirm_null_rows(asg$cell, regs, asg, members, par, c("C1", "C2"), matched = TRUE, haploid = "chrX")
  expect_setequal(unique(rows$region), "r1")              # haploid chromosomes left out
  expect_false("u1" %in% rows$cell)                       # a cell whose clone has no members
  expect_equal(nrow(rows), 4 * 2)                         # 4 cells x 2 event clones
  b1 = rows[cell == "b1" & oclone == "C1"]                # a C2 cell under C1's hypothesis
  expect_equal(b1[, .(c, a, base_b, c_own, cn)], data.table(c = 0.9, a = 0.95, base_b = 3, c_own = 0.7, cn = 3L))
  n1 = rows[cell == "n1" & oclone == "C2"]
  expect_equal(n1[, .(c, base_b, c_own)], data.table(c = 0.7, base_b = 2, c_own = 0.8))
  g = lasco:::confirm_null_rows(asg$cell, regs, asg, members, par, c("C1", "C2"), matched = FALSE, haploid = "chrX")
  expect_equal(nrow(g), 4 * 4)                            # 4 cells x 4 generic states
  expect_true(all(g$c == 0.8))                            # the median c
  expect_equal(unique(g[cell == "a1", .(base_b, c_own, oclone)]), data.table(base_b = 3, c_own = 0.9, oclone = "C1"))
  # cell_state_scores: the neutral of a null row sits at c_own log2(2 / B), its hypothesis uses the row's c
  inp = clone_input(tum2_input()); r0 = tum2_result()
  m = r0$assignments[confident == TRUE, .(cell, clone)]
  k = m[, .N, by = clone][order(-N), clone][1]
  reg = inp$regions[class == "chrom" & chrom == "chr1"][1]
  cc = m[clone == k, cell][1:5]
  rr = data.table(cell = cc, region = reg$region, cn = 3L, ploidy = 2L, f_state = 2 / 3, c = 0.75, a = 0.9, oclone = k,
                  base_b = 3, c_own = c(0.9, 0.9, 0.6, NA, 0.75))
  sc = lasco:::cell_state_scores(inp, reg, rr, m, inp$tpar, inp$rho, caller_defaults())
  sc = sc[match(cc, cell)]
  expect_equal(sc$shift0_, c(0.9, 0.9, 0.6, 0.75, 0.75) * log2(2 / 3))
  # without c_own the row's own c is the cell's (the cells of the hypothesis clone)
  sc2 = lasco:::cell_state_scores(inp, reg, rr[, !"c_own"], m, inp$tpar, inp$rho, caller_defaults())
  expect_equal(sc2$shift0_, rep(0.75 * log2(2 / 3), 5))
})

test_that("cell_state_scores: the neutral of a haploid row is one copy (male chrX without a reference pool)", {
  inp = clone_input(tum2_input()); r0 = tum2_result()
  m = r0$assignments[confident == TRUE, .(cell, clone)]
  reg = inp$regions[class == "chrom" & chrom == "chrX"][1]
  n0 = m[clone == "N0", cell]
  # the premise: without a reference pool a male cell's chrX depth is relative to its autosomal median (one copy of
  # two, log2 ~ -1), so the neutral 1:0 of a haploid row sits at c log2(1 / B)
  rf = region_features(inp, reg, cells = n0)
  expect_lt(stats::median(rf$log2ratio), -0.7)
  k = m[clone != "N0", .N, by = clone][order(-N), clone][1]
  cc = m[clone == k, cell][1:4]
  rr = data.table(cell = cc, region = reg$region, cn = 2L, ploidy = 1L, f_state = 1, c = 0.8, a = 0.9, oclone = k,
                  base_b = c(2, 2, 3, 3))
  sc = lasco:::cell_state_scores(inp, reg, rr, m, inp$tpar, inp$rho, caller_defaults())[match(cc, cell)]
  expect_equal(sc$shift0_, 0.8 * log2(1 / c(2, 2, 3, 3)))
  # a haploid 2:0 sits one copy above the neutral (it scored 0 when the neutral was taken at 2 copies)
  expect_equal(unique(sc[, signif(c * log2(pmax(cn, 0.2) / base_) - shift0_, 6)]), signif(0.8, 6))
  # relative to a reference pool the neutral is c log2(2 / B) on haploid rows too
  sr = lasco:::cell_state_scores(inp, reg, rr, m, inp$tpar, inp$rho, caller_defaults(), ref_cells = n0)[match(cc, cell)]
  expect_equal(sr$shift0_, 0.8 * log2(2 / c(2, 2, 3, 3)))
  # diploid rows are unchanged: c log2(2 / B) with or without the pool
  ra = copy(rr)[, `:=`(region = inp$regions[class == "chrom" & chrom == "chr1"][1]$region, ploidy = 2L, cn = 3L, f_state = 2 / 3)]
  sa = lasco:::cell_state_scores(inp, inp$regions[class == "chrom" & chrom == "chr1"][1], ra, m, inp$tpar, inp$rho,
                                      caller_defaults())[match(cc, cell)]
  expect_equal(sa$shift0_, 0.8 * log2(2 / c(2, 2, 3, 3)))
})

test_that("a reference pool of any size is a pool: cell_state_scores and assign_cells with fewer than 10 pool cells", {
  # the caller's pool (st$ref) has at least min_ref cells or none, and its clone profiles are pool-relative exactly
  # then: with a user min_ref below 10 the scores and the assignment are pool-relative as well
  inp = clone_input(tum2_input()); r0 = tum2_result()
  m = r0$assignments[confident == TRUE, .(cell, clone)]
  reg = inp$regions[class == "chrom" & chrom == "chrX"][1]
  n6 = m[clone == "N0", cell][1:6]
  k = m[clone != "N0", .N, by = clone][order(-N), clone][1]
  cc = m[clone == k, cell][1:4]
  rr = data.table(cell = cc, region = reg$region, cn = 2L, ploidy = 1L, f_state = 1, c = 0.8, a = 0.9, oclone = k,
                  base_b = c(2, 2, 3, 3))
  s6 = lasco:::cell_state_scores(inp, reg, rr, m, inp$tpar, inp$rho, caller_defaults(), ref_cells = n6)[match(cc, cell)]
  expect_equal(s6$shift0_, 0.8 * log2(2 / c(2, 2, 3, 3)))
  # the depth is relative to the 6 cells' mean
  rf = region_features(inp, reg, cells = c(cc, n6))
  expect_equal(s6$log2ratio, rf[match(cc, cell), log2ratio] - mean(rf[cell %in% n6, log2ratio], na.rm = TRUE))
  # assign_cells: the 6-cell pool centres the depth (it was ignored below 10 cells)
  sg = r0$segments
  pieces = segment_pieces(sg, inp$regions)
  fp = list(features = region_features(inp, pieces), pieces = pieces, votes = inp$votes, atoms = inp$atoms, cells = inp$cells$cell)
  par = r0$null_fit$clones$par
  a0 = assign_cells(fp, m, sg, inp$tpar, inp$rho, par = par)
  a6 = assign_cells(fp, m, sg, inp$tpar, inp$rho, par = par, ref_cells = n6)
  expect_false(isTRUE(all.equal(attr(a6, "ll"), attr(a0, "ll"))))
  # ... as a pool-centred feature table without the pool argument would at baseline 2 on diploid pieces
  fc = copy(fp$features)
  fc[fc[cell %in% n6, .(rmean = mean(log2ratio, na.rm = TRUE)), by = region], log2ratio := log2ratio - i.rmean, on = "region"]
  auto = !pieces$chrom %in% c("chrX", "chrY")
  fpa = fp; fpa$pieces = pieces[auto]; fpa$features = fp$features[region %in% pieces$region[auto]]
  fca = fpa; fca$features = fc[region %in% pieces$region[auto]]
  par2 = copy(as.data.table(par))[, base := 2]
  expect_equal(attr(assign_cells(fpa, m, sg, inp$tpar, inp$rho, par = par2, ref_cells = n6), "ll"),
               attr(assign_cells(fca, m, sg, inp$tpar, inp$rho, par = par2), "ll"))
})

test_that("assign_cells: a piece without a state of a clone is taken at the clone's baseline", {
  inp = clone_input(tum2_input()); r0 = tum2_result()
  sg = copy(r0$segments); par = copy(r0$null_fit$clones$par)
  k = r0$clones[normal == FALSE & doublet == FALSE][order(-n_members), clone][1]
  par[clone == k, base := 4]
  # clone k without its chr2 segment(s) vs the same with a balanced 4-copy state (2:2, f 0.5) there
  sg_full = rbind(sg[!(clone == k & chrom == "chr2")],
                  sg[clone == k & chrom == "chr2"][, `:=`(state = "2:2", cn = 4L, label = "amp")])
  sg_miss = sg[!(clone == k & chrom == "chr2")]
  pieces = segment_pieces(sg_full, inp$regions)
  fp = list(features = region_features(inp, pieces), pieces = pieces, votes = inp$votes, atoms = inp$atoms, cells = inp$cells$cell)
  m = r0$assignments[confident == TRUE, .(cell, clone)]
  a_full = assign_cells(fp, m, sg_full, inp$tpar, inp$rho, par = par, params = caller_defaults())
  a_miss = assign_cells(fp, m, sg_miss, inp$tpar, inp$rho, par = par, params = caller_defaults())
  expect_true(any(grepl(k, colnames(attr(a_full, "ll")), fixed = TRUE)))
  expect_equal(attr(a_miss, "ll"), attr(a_full, "ll"))
  # at the diploid baseline a missing piece is 1:1, as before
  par[clone == k, base := 2]
  sg_11 = rbind(sg[!(clone == k & chrom == "chr2")], sg[clone == k & chrom == "chr2"][, `:=`(state = "1:1", cn = 2L, label = "neutral")])
  expect_equal(attr(assign_cells(fp, m, sg_miss, inp$tpar, inp$rho, par = par, params = caller_defaults()), "ll"),
               attr(assign_cells(fp, m, sg_11, inp$tpar, inp$rho, par = par, params = caller_defaults()), "ll"))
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


# ---- RNG state, input validation, doublet bookkeeping ------------------------------------------------------------

test_that("the seeded clone functions leave the caller's RNG state as they found it", {
  inp = tum2_input()
  cells = inp$cells$cell
  same_rng = function(expr, what) {
    set.seed(42)
    s0 = .Random.seed
    force(expr)
    expect_identical(.Random.seed, s0, info = what)
  }
  same_rng(split_votes(inp$votes, 0.5, seed = 3), "split_votes")
  same_rng(split_win(inp$win, 0.5, seed = 3), "split_win")
  set.seed(1)
  X = matrix(stats::rnorm(120 * 6), 120, dimnames = list(paste0("c", 1:120), NULL))
  X[1:60, 1] = X[1:60, 1] + 4
  same_rng(dc <- discover_clones(X, n_pc = 3, k = 5, max_leaves = 4, min_size = 10, seed = 3), "discover_clones")
  fv = fake_block_votes(rep(c(0.5, 0.8), each = 60), n = 20)
  cd = fake_cdata(fv$nA, fv$nB, rep(1L, 6), "r1")
  same_rng(merge_clones(NULL, NULL, NULL, NULL, dc$leaves, dc$smooth, n_perm = 5, cdata = cd, cells = cd$cells), "merge_clones")
  m = data.table(cell = cells[1:40], clone = rep(c("K1", "K2"), each = 20))
  same_rng(clone_profiles(inp$win, inp$votes, inp$atoms, m, seed = 3, cells = cells), "clone_profiles")
  lf = inp$features[cell %in% cells[1:80]]
  same_rng(tumour_null_fit(lf, select = TRUE, n_iter = 2), "tumour_null_fit")
  cdt = contrast_data(inp$features, inp$votes, inp$atoms, inp$regions, cells)
  nfr = stats::setNames(inp$cells$n_frag, cells)
  same_rng(discover_within(clone_input(inp), cells[1:100], inp$votes, inp$features, cdt, nfr,
                           opts = modifyList(clone_defaults(), list(min_size = 10, n_perm = 5)), seed = 3), "discover_within")
})

test_that("the caller and split_disagree() fit and segment clone states through one helper that honours the options", {
  p = fake_profile_b(tri_states(), B = 3)
  o = modifyList(clone_defaults(), list(ploidy = 3, p_switch = 1e-4, min_win = 2, gain_support = 0, max_contra = Inf))
  f = lasco:::fit_states_opts(p, cn_grid(), o)
  expect_identical(f, fit_clone_states(p, cn_grid(), p_switch = 1e-4, min_win = 2, baseline = 3, ploidy_tol = o$ploidy_tol))
  expect_equal(unique(f$par$base), 3)
  expect_identical(lasco:::segment_states_opts(f, cn_grid(), o),
                   segment_clone(f, 1e-4, 2, cn_grid(), o$min_llr, o$min_excess, o$bal_frac, o$min_bal_len, Inf, 0))
})

test_that("split_disagree tests the segments of a clone at baseline 3 on its own state grid (3:2 is not in the 0.2.1 diploid grid)", {
  inp = tum2_input()
  tr = sim_truth(sim_tum2)[mult == FALSE]
  mk = tr[type == "cloneA", cell]
  members = data.table(cell = mk, clone = "K3")
  ch = inp$regions[class == "chrom" & chrom == "chr2"]
  sg = data.table(clone = "K3", chrom = "chr2", start = ch$start, end = ch$end, n_win = 10L, nA = NA_integer_, nB = NA_integer_,
                  cn = 5L, state = "3:2", log2 = 0, f = NA_real_, llr = 50, confident = TRUE, label = "amp", ploidy = 2L)
  par = data.table(clone = "K3", c = 0.8, a = 0.9, rho = 0.01, base = 3)
  expect_equal(nrow(split_alt_states("3:2", cn_grid())), 0)
  expect_gt(nrow(split_alt_states("3:2", baseline_grid(3))), 0)
  set.seed(42); s0 = .Random.seed
  sp = split_disagree(members, sg, par, inp, inp$win, inp$votes, cdata = NULL, opts = list(min_size = 10), seed = 1)
  expect_identical(.Random.seed, s0)                                  # T6: the caller's RNG state is restored
  expect_false(is.null(sp$tests))
  expect_equal(sp$tests$state, "3:2")
  expect_true(sp$tests$alt %in% baseline_grid(3)$state)
  # the same clone at the diploid baseline with the grid of 0.2.1 (max_cn 5): no 3:2 on it, nothing tested; with the
  # default max_cn 8 the diploid grid holds 3:2 and the segment is tested (split_disagree() honours max_cn)
  sp2 = split_disagree(members, sg, copy(par)[, base := 2], inp, inp$win, inp$votes, cdata = NULL,
                       opts = list(min_size = 10, max_cn = 5), seed = 1)
  expect_null(sp2$tests)
  sp3 = split_disagree(members, sg, copy(par)[, base := 2], inp, inp$win, inp$votes, cdata = NULL, opts = list(min_size = 10), seed = 1)
  expect_equal(sp3$tests$state, "3:2")
  expect_true(sp3$tests$alt %in% cn_grid(8)$state)
})

test_that("clone_state_distance / clone_trunks take numeric clone ids (columns by name, not by position)", {
  seg = function(clone, states) data.table(clone = clone, chrom = "chr1", start = c(0, 30e6), end = c(30e6, 60e6), state = states,
                                           ploidy = 2L)
  sg = rbind(seg("K2", c("1:1", "1:0")), seg("K5", c("1:1", "2:1")), seg("K9", c("1:1", "1:0")))
  sg[, `:=`(cn = nA_of(state) + nB_of(state), label = state_label(nA_of(state), nB_of(state), 2L))]
  sn = copy(sg)[, clone := as.numeric(sub("K", "", clone))]
  sn_in = copy(sn)
  dc = clone_state_distance(sg)
  dn = clone_state_distance(sn)
  expect_identical(sn, sn_in)
  expect_equal(unname(dn), unname(dc))
  expect_identical(rownames(dn), c("2", "5", "9"))
  expect_equal(dn["2", "9"], 0)
  expect_equal(dn["2", "5"], 30e6)
  expect_identical(unname(clone_trunks(sn, max_dist = 1e7)), unname(clone_trunks(sg, max_dist = 1e7)))
})

test_that("contrast_data maps blocks to regions by block id and has no allelic part without votes", {
  regions = data.table(region = c("r1", "r2"), class = "arm", chrom = c("chr1", "chr2"), start = 0, end = 10e6, eligible = TRUE,
                       allelic_ok = TRUE)
  atoms = data.table(atom = 1:2, chrom = c("chr1", "chr2"), start = 1e6, end = 1e6 + 100)
  feat = data.table(cell = rep(c("a", "b"), each = 2), region = rep(c("r1", "r2"), 2), class = "arm", eligible = TRUE, log2ratio = 0)
  # block 2 (r1, phase set 2) has votes of cell 3 only, which is not one of the cells: block ids 1 and 3 remain
  votes = data.table(cell = c(1L, 3L, 2L), atom = c(1L, 1L, 2L), ps = c(1, 2, 3), nA = c(3L, 2L, 1L), nB = c(1L, 2L, 4L))
  cd = contrast_data(feat, votes, atoms, regions, c("a", "b"))
  expect_equal(ncol(cd$MA), 3L)
  expect_equal(cd$blk_region[c(1, 3)], c(1L, 2L))
  expect_true(is.na(cd$blk_region[2]))
  agg = lasco:::contrast_agg(cd)
  expect_equal(sum(agg$XN), 9)
  # votes only on chr1, allelic channel only on chr2: no votes on the allelic regions, the depth part only
  cd1 = contrast_data(feat, votes[atom == 1L], atoms, regions, c("a", "b"), allelic_chroms = "chr2")
  expect_null(cd1$trip)
  expect_null(cd1$blk_region)
  expect_equal(dim(cd1$L), c(2L, 2L))
  expect_equal(lasco:::contrast_stat(cd1, 1, 2, rho = 0.01)$stat, 0)
})

test_that("caller_tumour stops with a clear error when allelic_exclude removes every vote", {
  inp = tum2_input()
  ex = unique(c(inp$regions$chrom, "chrX", "chrY"))
  expect_error(caller_tumour(inp, opts = list(allelic_exclude = ex), verbose = FALSE),
               "caller_tumour: no allele votes outside opts\\$allelic_exclude")
})

test_that("caller_tumour reads every multiplet_table() form and, without an input null, fits it with its params and multiplets", {
  inp = tum2_input()
  cells = inp$cells$cell
  mc = cells[1:3]
  # clone_input(): the input null of features without one follows the caller's params and excludes the given cells
  f0 = inp; f0$null_fit = NULL
  f0$features = copy(f0$features)[, null_cell := FALSE]               # no flagged cells: the selection runs
  p = modifyList(caller_defaults(), list(seed = 7))
  ci = clone_input(f0, params = p, exclude = mc)
  nf = tumour_null_fit(f0$features, params = p, exclude = mc)
  expect_identical(ci$rho, nf$rho)
  expect_identical(ci$tpar, nf$tpar)
  expect_identical(ci$null_note, nf$note)
  expect_false(any(mc %in% nf$null_cells))
  expect_null(clone_input(inp)$null_note)                               # an input null: nothing fitted
  expect_true(is.na(clone_input(f0, null_fit = FALSE)$rho))
  # a vector of cells is a multiplet table (prob 1): flagged and left out of discovery; the input null's note is a run note
  res = caller_tumour(f0, params = p, multiplets = mc, verbose = FALSE)
  a = res$assignments
  expect_true(all(a[cell %in% mc, multiplet]))
  expect_false(any(a[!cell %in% mc, multiplet]))
  expect_identical(res$notes[1], nf$note)
  expect_identical(res$null_fit$rho, nf$rho)
})

test_that("caller_tumour: a doublet clone flagged before the split pass renumbers does not name or remove another clone", {
  # round 1 flags its first tumour clone as a doublet (mock); the split pass (mock: splits the largest clone in two,
  # tumour clones first) renumbers the clones, so the flagged id is reused by a tumour clone afterwards
  real_flag = flag_doublet_clones
  n_flag = 0L; flagged = NA_character_
  local_mocked_bindings(
    flag_doublet_clones = function(clones, segments, profiles, fit = NULL, ...) {
      n_flag <<- n_flag + 1L
      dc = real_flag(clones, segments, profiles, fit, ...)
      if (n_flag == 2L) {
        flagged <<- sort(setdiff(dc$clone, "N0"))[1]
        dc[clone == flagged, `:=`(doublet = TRUE, best_pair = "X+Y")]
      }
      dc
    },
    split_disagree = function(members, ...) {
      m = copy(members)
      k = m[clone != "N0", .N, by = clone][order(-N)]$clone[1]
      cc = m[clone == k, cell]
      b = cc[seq(2, length(cc), by = 2)]
      m[clone == k & cell %in% b, clone := paste0(k, "b")]
      m[clone == k, clone := paste0(k, "a")]
      m = m[order(clone == "N0")]
      tt = data.table(clone = k, region = "r", chrom = "chr1", start = 0, end = 1, state = "2:1", alt = "3:0", contra = 0.5,
                      n_a = length(cc) - length(b), n_b = length(b), state_a = "2:1", state_b = "3:0", differ = TRUE, split = TRUE)
      list(members = m, tests = tt, cells_b = stats::setNames(list(b), paste0(k, "b")), sets = list())
    })
  res = caller_tumour(tum2_input(), opts = list(split_pass = "disagree"), verbose = FALSE)
  ct = res$clones
  # the collision this test is about: the id flagged in round 1 names a real clone at the end
  expect_true(flagged %in% ct[doublet == FALSE, clone])
  expect_true(flagged %in% res$segments$clone)
  # the defect: that id has one row (no doublet row for it), and no doublet row names a clone of the other tables
  expect_equal(anyDuplicated(ct$clone), 0L)
  expect_false(any(ct[doublet == TRUE, clone] %in% c(res$segments$clone, res$assignments$clone)))
  expect_true(all(ct[doublet == FALSE, clone] %in% res$segments$clone))
  # the log keeps the flag with the id it had then
  lg = res$null_fit$clones$doublet_log
  expect_equal(lg[round == "round 1", .(clone, best_pair, ids)], data.table(clone = flagged, best_pair = "X+Y", ids = "trunk"))
  expect_identical(res$null_fit$clones$doublet_clones, ct[doublet == TRUE, clone])
})

test_that("gain_support_pass at a half-integer baseline: a gain is above the integer baseline, never replaced by itself", {
  g = baseline_grid(2.5)
  st = g$state
  W = 10L
  item = function(state, nA, E_best) {
    wn = data.table(window = paste0("w", seq_len(W)), start = (seq_len(W) - 1) * 1e6, end = seq_len(W) * 1e6, ploidy = 2L)
    E = matrix(-10, W, length(st)); E[, match(state, st)] = -2; E[, match(E_best, st)] = -1
    list(k = "K", ch = "chr1", wn = wn, E = E, path = rep(match(state, st), W),
         wk = data.table(window = wn$window, log2 = 0, n_cells = 100, base = 2.5, n_hap = 100, nA = nA),
         pk = data.table(clone = "K", c = 1, a = 1, base = 2.5), nodepth = logical(W), st = st, g = g, nb = 3L)
  }
  gsp = lasco:::gain_support_pass
  # B = 2.5, nb = 3: a 2:1 run without depth support is copy-neutral (3 copies), not swapped for 3:0 (same depth)
  o1 = gsp(list(item("2:1", 90, "3:0")), 0.3, 0.5)[[1]]
  expect_true(all(st[o1$path] == "2:1"))
  expect_false(any(o1$nodepth))
  # a 3:1 run (4 copies) without depth support: replaced by a supported copy-neutral imbalanced state ...
  o2 = gsp(list(item("3:1", 90, "3:0")), 0.3, 0.5)[[1]]
  expect_true(all(st[o2$path] == "3:0"))
  # ... or, without allelic support for one, flagged (label "imbalance", depth_ok FALSE)
  o3 = gsp(list(item("3:1", 50, "3:0")), 0.3, 0.5)[[1]]
  expect_true(all(st[o3$path] == "3:1"))
  expect_true(all(o3$nodepth))
})

test_that("clean_reference: a negative threshold does not remove cells without positive evidence (score <= 0)", {
  r = tum2_result()
  inp = tum2_input()
  m = r$assignments[assigned == TRUE, .(cell, clone)]
  cr = clean_reference(inp, r$assignments, r$segments, thr = -1, par = r$null_fit$clones$par, members = m)
  tb = cr$table
  expect_gt(nrow(tb[score <= 0 & score > -1]), 0)
  expect_false(any(tb[score <= 0, flag]))
  expect_identical(tb$flag, tb$score > 0)
  # a positive threshold: unchanged rule
  c2 = clean_reference(inp, r$assignments, r$segments, thr = 2, par = r$null_fit$clones$par, members = m)
  expect_identical(c2$table$flag, c2$table$score > 2)
  expect_setequal(c2$pool, c2$table[score <= 2, cell])
})

test_that("clean_reference: without votes on any clone's regions the whole candidate pool is kept (threshold Inf)", {
  r = tum2_result()
  inp = clone_input(tum2_input())
  inp$votes = inp$votes[0, ]
  m = r$assignments[assigned == TRUE, .(cell, clone)]
  cr = clean_reference(inp, r$assignments, r$segments, par = r$null_fit$clones$par, members = m)
  expect_identical(cr$thr, Inf)
  expect_gt(nrow(cr$table), 0)
  expect_true(all(cr$table$score == 0 & cr$table$n_ev == 0L & cr$table$n_ctl == 0L))
  expect_false(any(cr$table$flag))
  expect_setequal(cr$pool, cr$table$cell)
})

test_that("assign_cells: a piece without a state of a clone on a haploid chromosome is scored as the neutral 1:0", {
  # sim_tum2 (male): a tumour clone without its chrX segment scores every hypothesis (single clones and mixtures) as
  # with an explicit neutral 1:0 there, without and with a reference pool, at baseline 2 and 3; no votes (depth only)
  r = tum2_result()
  inp = clone_input(tum2_input())
  sg = as.data.table(r$segments)
  k = setdiff(sort(unique(sg$clone)), "N0")[1]
  x1 = copy(sg)[clone == k & chrom == "chrX", `:=`(state = "1:0", cn = 1L, nA = 1L, nB = 0L, label = "neutral", ploidy = 1L)]
  x0 = sg[!(clone == k & chrom == "chrX")]
  expect_true(all(sg[chrom == "chrX", ploidy] == 1L))
  pieces = segment_pieces(sg, inp$regions)
  fp = list(features = region_features(inp, pieces), pieces = pieces, votes = inp$votes[0, ], atoms = inp$atoms,
            cells = inp$cells$cell)
  members = r$assignments[confident == TRUE, .(cell, clone)]
  pool = r$assignments[ref_pool == TRUE, cell]
  expect_gte(length(pool), 30)
  par2 = as.data.table(r$null_fit$clones$par)
  par3 = copy(par2)[clone == k, base := 3]
  ll = function(seg, ref, par) attr(assign_cells(fp, members, seg, inp$tpar, inp$rho, par = par, ref_cells = ref), "ll")
  for (ref in list(NULL, pool)) for (par in list(par2, par3)) {
    l1 = ll(x1, ref, par)
    expect_gt(ncol(l1), length(unique(members$clone)))                # mixture hypotheses included
    expect_equal(ll(x0, ref, par), l1, info = sprintf("pool %s, baseline %s", length(ref) > 0, par[clone == k, base]))
  }
})

test_that("split_disagree (direct call): checks its options, fits a missing input null with its params, re-fits the parts at the parent's baseline", {
  inp = tum2_input()
  tr = sim_truth(sim_tum2)[mult == FALSE]
  members = data.table(cell = tr[type %in% c("cloneA", "cloneB"), cell], clone = "K3")
  ch = inp$regions[class == "chrom" & chrom == "chr22"]
  sg = data.table(clone = "K3", chrom = "chr22", start = ch$start, end = ch$end, n_win = 10L, nA = NA_integer_, nB = NA_integer_,
                  cn = 1L, state = "1:0", log2 = 0, f = NA_real_, llr = 50, confident = TRUE, label = "loss", ploidy = 2L)
  par = data.table(clone = "K3", c = 0.8, a = 0.9, rho = 0.01, base = 2)
  # a config-style ploidy ("3") is checked and converted as by caller_tumour(); mocks: every other member prefers the
  # alternative (a clear candidate) and the split test says "different", so the default re-fit of the two parts runs
  o = list(min_size = 10, small_clone = 0, ploidy = "3")
  real_fit = fit_states_opts; real_nf = tumour_null_fit
  seen = numeric(); nf_seed = NULL
  local_mocked_bindings(
    disagree_ll = function(l, sdh, oA, oN, st, ...) {
      n = length(l); L = matrix(0, n, nrow(st)); L[, 2] = rep_len(c(5, -5), n)
      list(L = L, alt = 2L, contra = 0.5, contra_null = 0, by_state = rep(0.5, nrow(st)), by_state_null = rep(0, nrow(st)),
           a_eff = 1, infl = 1)
    },
    split_test = function(...) data.table(stat = 10, thr = 1, n_perm = 1L, p = 0.001, differ = TRUE),
    fit_states_opts = function(profile, grid, opts, ...) { seen <<- c(seen, opts$ploidy); real_fit(profile, grid, opts, ...) },
    tumour_null_fit = function(long, params = caller_defaults(), ...) { nf_seed <<- params$seed; real_nf(long, params = params, ...) })
  f0 = inp; f0$null_fit = NULL
  cd = list(regions = inp$regions[chrom == "chr22", region], cells = inp$cells$cell)
  sp = split_disagree(members, sg, par, f0, inp$win, inp$votes, cd, opts = o, params = modifyList(caller_defaults(), list(seed = 11)),
                      seed = 1)
  expect_equal(nf_seed, 11)                                           # the input null of `inp` with the given params
  expect_equal(sp$tests$outcome[1] != "candidate", TRUE)              # the candidate was tested (outcome replaced)
  expect_gt(length(seen), 0)                                          # the default re-fit ran (fit_states_opts) ...
  expect_true(all(seen == 2))                                         # ... at the parent clone's baseline, not opts$ploidy (3)
  expect_error(split_disagree(members, sg, par, inp, inp$win, inp$votes, cd, opts = list(bogus = 1)), "unknown option")
})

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

test_that("cell_state_scores: clones scored on their own regions (a vote table per clone) as each clone alone", {
  inp = clone_input(tum2_input()); r0 = tum2_result()
  sg = copy(r0$segments); asg = copy(r0$assignments); par = as.data.table(r0$null_fit$clones$par)
  members = asg[confident == TRUE, .(cell, clone)]
  ev = sg[label != "neutral" & clone != "N0"]
  expect_gte(uniqueN(ev$clone), 2)
  ev_reg = lasco:::seg_regions(ev[, .(clone, chrom, start, end)], inp$regions)
  ev[, region := ev_reg$region]
  rows = asg[, .(cell, clone)][ev[, .(clone, region, cn, ploidy, f_state = fifelse(cn > 0, lasco:::nA_of(state) / cn, 0.5), label)],
                               on = "clone", allow.cartesian = TRUE, nomatch = NULL]
  rows[par, `:=`(c = i.c, a = i.a), on = "clone"]
  rows[, `:=`(base_b = lasco:::clone_baseline(par, clone), oclone = clone)]
  ref = asg[ref_pool == TRUE, cell]
  both = lasco:::cell_state_scores(inp, ev_reg, rows, members, inp$tpar, inp$rho, caller_defaults(), ref)
  one = rbindlist(lapply(unique(rows$clone), function(k)
    lasco:::cell_state_scores(inp, ev_reg[region %in% ev[clone == k, region]], rows[clone == k], members, inp$tpar, inp$rho,
                                   caller_defaults(), ref)))
  setkey(both, cell, region); setkey(one, cell, region)
  expect_true(any(both$n_o > 0))
  expect_identical(both[, .(cell, region, nA_o, n_o, s_allele, s_depth, score)], one[, .(cell, region, nA_o, n_o, s_allele, s_depth, score)])
})


test_that("clone_allelic_distance: arm length x (|f_k - f_l| - floor) summed over arms; thin arms and single clones give 0", {
  arms = data.table(region = c("chr1p", "chr1q", "chr2p"), start = c(0, 4e6, 0), end = c(4e6, 1e7, 5e6))
  # K1 (c1, c2): chr1p all-A (f 1); K2 (c3, c4): balanced everywhere; K3 (c5): chr1p f 0.75, chr2p f 0.6
  oc = data.table(cell = rep(paste0("c", 1:5), each = 3), region = rep(arms$region, 5),
                  nA = c(500, 250, 300, 500, 250, 300, 250, 250, 150, 250, 250, 150, 750, 500, 600),
                  nB = c(0, 250, 300, 0, 250, 300, 250, 250, 150, 250, 250, 150, 250, 500, 400))
  mem = data.table(cell = paste0("c", 1:5), clone = c("K1", "K1", "K2", "K2", "K3"))
  D = clone_allelic_distance(oc, mem, arms)
  expect_identical(dimnames(D), list(c("K1", "K2", "K3"), c("K1", "K2", "K3")))
  expect_equal(D, t(D))
  expect_equal(unname(diag(D)), c(0, 0, 0))
  expect_equal(D["K1", "K2"], 4e6 * (0.5 - 0.03))
  expect_equal(D["K2", "K3"], 4e6 * (0.25 - 0.03) + 5e6 * (0.1 - 0.03))
  expect_equal(D["K1", "K3"], 4e6 * (0.25 - 0.03) + 5e6 * (0.1 - 0.03))
  # differences under the floor count nothing
  expect_equal(clone_allelic_distance(oc, mem, arms, floor = 0.11)["K2", "K3"], 4e6 * (0.25 - 0.11))
  # an arm with fewer pooled molecules than min_mol in a clone is left out of that clone's pairs
  D2 = clone_allelic_distance(oc, mem, arms, min_mol = 1100)   # K1 / K2 chr1p hold 1000, K3 chr2p 1000
  expect_equal(D2["K1", "K2"], 0)
  expect_equal(D2["K2", "K3"], 0)
  # members without votes and arms outside `arms` do not matter; one clone gives a 1 x 1 zero matrix
  oc2 = rbind(oc, data.table(cell = "c1", region = "chr9p", nA = 1000, nB = 0))
  expect_equal(clone_allelic_distance(oc2, rbind(mem, data.table(cell = "c9", clone = "K2")), arms), D)
  expect_equal(clone_allelic_distance(oc, mem[clone == "K1"], arms), matrix(0, 1, 1, dimnames = list("K1", "K1")))
})
