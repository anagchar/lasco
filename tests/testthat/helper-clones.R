# helper-clones.R
# What: shared definitions of the tumour-mode test files (test-clones-tum2.R, test-clones-sims.R):
#       - clone_cached(): a result built once and kept in caller_test_cache (helper-caller.R).
#       - fake_clone_profile(), fake_states(), fake_profile_b(), tri_states(): hand-made clone profiles with known
#         states (diploid, or at a clone baseline B).
#       - tum3_input(), tum3_inflated(), tum3_run(): the caller input of sim_tum3 (helper-caller.R) with its input rho
#         inflated 10x, and cached caller_tumour() runs on it.
# Why: the two files were split from one so that CI can run them in parallel shards, and they share these definitions
#      and cached results. Nothing is built at load time: a file run on its own builds what it needs, files run in one
#      process (R CMD check, a testthat worker) build each result once.
# Inputs: none. Outputs: functions in the test environment.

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

# sim_tum3 (sim_tum2's clones at half the depth with an attenuated allele signal) with the input rho inflated 10x, and
# caller_tumour() runs on it with 5 Mb control pieces (sim_tum3 has two, chr2 0-10 Mb and chr8 0-15 Mb; none at the
# default 20 Mb), cached by name (test-clones-sims.R; confirm_sided in test-clones-tum2.R)
tum3_input = function() clone_cached("clones_tum3_input", function() clone_sim_input(sim_tum3))
tum3_inflated = function() clone_cached("clones_tum3_inflated", function() {
  x = tum3_input()
  x$null_fit$rho = 10 * x$null_fit$rho
  x
})
tum3_run = function(name, opts = list()) clone_cached(paste0("clones_tum3_", name), function()
  caller_tumour(tum3_inflated(), opts = c(list(control_min_len = 5e6), opts), verbose = FALSE))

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
