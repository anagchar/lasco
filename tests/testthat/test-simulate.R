# test-simulate.R: the simulator's seeding (seed controls the data, the genome its own seed, the caller's stream kept)
#                  and its het-SNP positions (one SNP per position).

# integer-valued fingerprint of a simulation: fragments, depth counts and truth (drawn before the SNPs), then the SNPs
# and the allele / haplotype counts
sim_fingerprint = function(s) {
  fr = s$fragments
  cs = Matrix::summary(as(s$scn$counts, "CsparseMatrix"))
  sp = s$snps
  c(n_frag = nrow(fr), frag_start = sum(as.numeric(fr$start)), frag_end = sum(as.numeric(fr$end)),
    frag_mix = sum((fr$start %% 1009) * (seq_len(nrow(fr)) %% 1013)),
    counts = sum(cs$x), counts_ij = sum(as.numeric(cs$i) * cs$j * cs$x), cn = sum(s$truth$cn_nucleus),
    n_snp = nrow(sp), snp_pos = sum(as.numeric(sp$pos)), snp_hap = sum((sp$hap_of_alt == "A") * (seq_len(nrow(sp)) %% 1013)),
    dp = sum(s$scn$alleles$DP), ad = sum(s$scn$alleles$AD), hapA = sum(s$scn$layers$hapA), hapB = sum(s$scn$layers$hapB))
}
pre_snp = c("n_frag", "frag_start", "frag_end", "frag_mix", "counts", "counts_ij", "cn")

test_that("simulate_scn: seed controls the data with the default genome; the genome does not depend on seed", {
  a = simulate_scn(n_cells = 20, seed = 1)
  b = simulate_scn(n_cells = 20, seed = 2)
  expect_false(identical(a$scn$counts, b$scn$counts))
  expect_false(identical(a$fragments$start, b$fragments$start))
  # the genome is sim_genome() (its own seed 1) whatever the simulation seed
  expect_identical(a$scn$bins, b$scn$bins)
  expect_equal(a$scn$bins, sim_genome(), ignore_attr = TRUE)
  # the same genome value gives the same data, passed precomputed or evaluated in the call
  g = sim_genome()
  expect_identical(simulate_scn(n_cells = 20, genome = g, seed = 2)$scn$counts, b$scn$counts)
  # seed 1 with the default genome: the data it gave before the fix, for the part drawn before the SNPs (the SNP
  # part moved the former duplicate SNPs, which can shift the allele-error draws; see the last test)
  expect_equal(sim_fingerprint(a)[pre_snp],
               c(n_frag = 73358, frag_start = 1550714655678, frag_end = 1550776049591, frag_mix = 18653385374,
                 counts = 73358, counts_ij = 725615605, cn = 106800))
})

test_that("sim_genome / simulate_scn leave the caller's random stream alone; an inline genome uses its own seed", {
  set.seed(5); x = runif(3)
  set.seed(5); g2 = sim_genome(seed = 2); expect_identical(runif(3), x)
  set.seed(5); invisible(simulate_scn(n_cells = 5, seed = 3)); expect_identical(runif(3), x)
  s = simulate_scn(n_cells = 5, genome = sim_genome(seed = 2), seed = 3)
  expect_equal(s$scn$bins, g2, ignore_attr = TRUE)
  expect_false(isTRUE(all.equal(g2$gc, sim_genome()$gc)))
})

test_that("unique_positions: draws without collisions unchanged; collisions moved to the next free position", {
  up = lasco:::unique_positions
  expect_identical(up(c(0, 5, 9), 10), c(0, 5, 9))
  expect_identical(up(c(3, 3, 3, 4, 8), 100), c(3, 4, 5, 6, 8))
  expect_identical(up(c(0, 7, 9, 9), 10), c(0, 7, 8, 9))      # past the end: moved down from size - 1
  expect_identical(up(c(9, 9, 9), 3), c(0, 1, 2))
  expect_identical(up(numeric(0), 10), numeric(0))
  expect_identical(up(4, 10), 4)
  expect_error(up(c(1, 1, 1), 2), "do not fit")
  set.seed(1)
  p = sort(floor(runif(3000) * 60000))
  expect_true(anyDuplicated(p) > 0)
  q = up(p, 60000)
  expect_false(anyDuplicated(q) > 0)
  expect_true(all(diff(q) > 0) && min(q) >= 0 && max(q) <= 59999)
  expect_true(all(q >= p))                                    # moved up only (no collision near the end here)
  expect_lte(sum(q != p), 2 * sum(duplicated(p)))             # only the collisions (and rarely a neighbour) move
})

test_that("simulate_scn: one SNP per position (unique chrom:pos ids); a draw without duplicates is unchanged", {
  a = simulate_scn(n_cells = 20, seed = 1)
  expect_false(anyDuplicated(a$snps$id) > 0)
  expect_false(anyDuplicated(a$scn$alleles$snps$snp) > 0)
  expect_true(a$snps[, all(diff(pos) > 0), by = chrom][, all(V1)])
  # at a low SNP density the seed-1 draw has no duplicate: the whole simulation is the one from before the change
  b = simulate_scn(n_cells = 20, seed = 1, snp_density = 1 / 2e5)
  expect_equal(sim_fingerprint(b),
               c(n_frag = 73358, frag_start = 1550714655678, frag_end = 1550776049591, frag_mix = 18653385374,
                 counts = 73358, counts_ij = 725615605, cn = 106800, n_snp = 995, snp_pos = 20166708141,
                 snp_hap = 258894, dp = 322, ad = 172, hapA = 186, hapB = 136))
})

test_that("simulate_scn: a genome expression that draws random numbers leaves the caller's stream as it was", {
  set.seed(7); x = runif(3)
  set.seed(7)
  u = NULL
  s = simulate_scn(n_cells = 5, genome = { u = runif(2); sim_genome() }, seed = 3)
  expect_identical(runif(3), x)
  # the expression drew from the caller's stream as it was at the call
  set.seed(7); expect_identical(u, runif(2))
  # the data are those of the same genome table given precomputed
  p = simulate_scn(n_cells = 5, genome = sim_genome(), seed = 3)
  expect_identical(s$scn$counts, p$scn$counts)
  expect_identical(s$fragments, p$fragments)
})

test_that("sim_events_tumour: the default clonal events of simulate_scn (8q-like 3:1 amplicon, trisomy 21, monosomy 22)", {
  ev = sim_events_tumour()
  expect_s3_class(ev, "data.table")
  expect_identical(names(ev), c("chrom", "start", "end", "cnA", "cnB", "type"))
  expect_identical(ev$chrom, c("chr8", "chr21", "chr22"))
  expect_equal(ev$start, c(15e6, 0, 0))
  expect_true(all(is.na(ev$end)))                                       # to the chromosome end
  expect_identical(ev$cnA, c(3L, 2L, 1L))
  expect_identical(ev$cnB, c(1L, 1L, 0L))
  expect_identical(unique(ev$type), "tumour")
  expect_equal(eval(formals(simulate_scn)$events), ev)
  # carried by the tumour cells of a default simulation: higher depth on chr8 distal, lower on chr22
  s = simulate_scn(n_cells = 40, multiplet_rate = 0, seed = 2)
  tum = s$scn$cells$cell_type == "tumour"
  X = as.matrix(s$scn$counts); X = sweep(X, 2, colSums(X), "/")
  b = s$scn$bins
  rel = function(rows) mean(colSums(X[rows, tum, drop = FALSE])) / mean(colSums(X[rows, !tum, drop = FALSE]))
  expect_gt(rel(b$chrom == "chr8" & b$start >= 15e6), 1.3)
  expect_lt(rel(b$chrom == "chr22"), 0.75)
})

test_that("build_layers_from_fragments: counts, spans, length classes, haplotype layers and histograms by start bin and cell", {
  bins = make_bins(c(chr1 = 3e5, chr2 = 2e5), 1e5)
  fr = data.table(chrom = c("chr1", "chr1", "chr1", "chr2", "chr3"), start = c(10, 150000, 299990, 5, 1),
                  end = c(110, 151500, 300500, 20005, 100), cell = c(1L, 1L, 2L, 2L, 1L),
                  hap = c("A", "B", "N", "U", "A"), mapq = c(60L, 0L, 45L, 10L, 60L))
  L = build_layers_from_fragments(fr, bins, n_cells = 3)
  expect_named(L, c("counts", "layers", "obsm"))
  expect_setequal(names(L$layers), c("span", "frag_short", "frag_long", "hapA", "hapB", "hap_ambig"))
  dense3 = function(m) { m = as.matrix(m); dimnames(m) = NULL; m }
  cnt = matrix(0, 5, 3); cnt[1, 1] = cnt[2, 1] = cnt[3, 2] = cnt[4, 2] = 1   # chr3 (no bins) dropped; a fragment counts in its start bin
  expect_identical(dim(L$counts), c(5L, 3L))
  expect_equal(dense3(L$counts), cnt)
  sp = matrix(0, 5, 3); sp[1, 1] = 100; sp[2, 1] = 1500; sp[3, 2] = 510; sp[4, 2] = 20000
  expect_equal(dense3(L$layers$span), sp)
  one = function(i, j) { m = matrix(0, 5, 3); m[cbind(i, j)] = 1; m }
  expect_equal(dense3(L$layers$frag_short), one(1, 1))               # < 300 bp
  expect_equal(dense3(L$layers$frag_long), one(c(2, 4), c(1, 2)))    # >= 1000 bp
  expect_equal(dense3(L$layers$hapA), one(1, 1))
  expect_equal(dense3(L$layers$hapB), one(2, 1))
  expect_equal(dense3(L$layers$hap_ambig), one(3, 2))
  expect_identical(colnames(L$obsm$fraglen_hist), c("lt200", "200_300", "300_500", "500_750", "750_1000", "1k_2k", "2k_5k", "5k_10k", "ge10k"))
  expect_equal(unname(L$obsm$fraglen_hist[1, ]), c(1, 0, 0, 0, 0, 1, 0, 0, 0))
  expect_equal(unname(L$obsm$fraglen_hist[2, ]), c(0, 0, 0, 1, 0, 0, 0, 0, 1))
  expect_equal(unname(L$obsm$mapq_hist), rbind(c(1, 0, 0, 1), c(0, 1, 1, 0), c(0, 0, 0, 0)))
  expect_identical(colnames(L$obsm$mapq_hist), c("mapq0", "mapq1_29", "mapq30_59", "mapq60"))
  # integer haplotype codes as labels; no mapq column = MAPQ 60; a given `bin` column is used as it is
  L2 = build_layers_from_fragments(copy(fr)[, hap := hap_code(hap)][, mapq := NULL], bins, n_cells = 3)
  expect_equal(dense3(L2$layers$hapA), dense3(L$layers$hapA))
  expect_equal(dense3(L2$layers$hap_ambig), dense3(L$layers$hap_ambig))
  expect_equal(unname(L2$obsm$mapq_hist[, "mapq60"]), c(2, 2, 0))
  L3 = build_layers_from_fragments(copy(fr)[, bin := c(5L, 5L, 5L, 5L, NA)], bins, n_cells = 3)
  expect_equal(unname(colSums(as.matrix(L3$counts))), c(2, 2, 0))
  expect_equal(sum(L3$counts[1:4, ]), 0)
  # no fragments: empty layers of the right shape
  L0 = build_layers_from_fragments(fr[0], bins, n_cells = 2)
  expect_identical(dim(L0$counts), c(5L, 2L))
  expect_equal(sum(L0$counts), 0)
  expect_equal(sum(L0$obsm$fraglen_hist), 0)
  # the simulator's layers are these: counts and haplotype layers of a simulation from its fragments
  s = sim_small
  b2 = build_layers_from_fragments(s$fragments, s$scn$bins, n_cells = nrow(s$scn$cells))
  expect_equal(dense3(b2$counts), dense3(s$scn$counts))
  expect_equal(dense3(b2$layers$hapA), dense3(s$scn$layers$hapA))
})
