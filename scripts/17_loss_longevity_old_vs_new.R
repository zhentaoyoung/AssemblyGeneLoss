# Does the choice of old vs new assembly change gene-loss / phenotype associations? Demonstration with longevity.
#
# Usage: Rscript 17_loss_longevity_old_vs_new.R RAW_DIR DERIVED_DIR
# Inputs : DERIVED_DIR/toga2_batch/<species>.genes.tsv (04), DERIVED_DIR/toga2_batch_table.tsv (06),
#          DERIVED_DIR/pgls_tree_68.nwk (14b), RAW_DIR/external/anage/anage_data.txt (AnAge build of 2023-07-03)
# Outputs: DERIVED_DIR/longevity_species_level.tsv, DERIVED_DIR/longevity_gene_scan.tsv.gz,
#          DERIVED_DIR/longevity_scan_summary.tsv
# Phenotype: longevity quotient residual = residual of log10 max longevity on log10 body mass (OLS across species).
# Species level: number of loss-like genes (L or UL) per species, old vs new, modelled with phylolm (Pagel's lambda)
#   against the longevity residual and against log10 old-assembly contig N50.
# Gene level: for each gene with >= 3 loss-like species, a rank-sum (Mann-Whitney, normal approximation) test of the
#   longevity residual between loss-like and intact (FI/I) species; other statuses (M, PI, PG, N) excluded per gene.
#   Run separately with old and new statuses. Expected hits under the null from 200 phylogenetic permutations
#   (BM simulation on the tree, observed values assigned by rank, i.e. permulations; seed 1); plain shuffles (both
#   status matrices) reported for comparison. Rank-sum z uses the normal approximation without a tie correction.
suppressMessages({ library(data.table); library(ape); library(phylolm) })
a <- commandArgs(trailingOnly = TRUE); raw <- a[1]; der <- a[2]

b <- fread(file.path(der, "toga2_batch_table.tsv"))
an <- fread(file.path(raw, "external", "anage", "anage_data.txt"), encoding = "Latin-1")
an[, key := paste(Genus, Species)]
# adult body mass first; the "Body mass" column belongs to the metabolic-rate record
an[, mass := fifelse(is.na(`Adult weight (g)`), `Body mass (g)`, `Adult weight (g)`)]
syn <- c("Carlito syrichta" = "Tarsius syrichta", "Alexandromys fortis" = "Microtus fortis", "Alexandromys oeconomus" = "Microtus oeconomus",
         "Urocitellus parryii" = "Spermophilus parryii", "Giraffa tippelskirchi" = "Giraffa camelopardalis",
         # the two below are in 14b's tree map and in this AnAge build
         "Leucopleurus acutus" = "Lagenorhynchus acutus", "Lyroderma lyra" = "Megaderma lyra")
b[, key := fifelse(species %in% an$key, species, fifelse(species %in% names(syn), syn[species], species))]
d <- merge(b, an[, .(key, longevity = `Maximum longevity (yrs)`, mass)], by = "key")
# keep only species that 14b placed on the tree, BEFORE de-duplicating AnAge names, so the same giraffe is kept as in
# 14b
tm <- fread(file.path(der, "pgls_tree_map.tsv")); d <- merge(d, tm, by = "species")
d <- d[!is.na(longevity) & !is.na(mass) & !duplicated(key)]
d[, lq := resid(lm(log10(longevity) ~ log10(mass)))]
cat("species with longevity and mass:", nrow(d), "\n")

# statuses
st <- rbindlist(lapply(d$species, function(s) {
  g <- fread(file.path(der, "toga2_batch", paste0(gsub(" ", "_", s), ".genes.tsv")), select = c("ref_gene", "status_old", "status_new"))
  g[, species := s]
}))
code <- function(x) fifelse(x %in% c("L", "UL"), 1L, fifelse(x %in% c("FI", "I"), 0L, NA_integer_))
st[, `:=`(o = code(status_old), n = code(status_new))]
cnt <- st[, .(loss_old = sum(o == 1, na.rm = TRUE), loss_new = sum(n == 1, na.rm = TRUE)), by = species]
d <- merge(d, cnt, by = "species")

# species-level phylogenetic models
tr <- read.tree(file.path(der, "pgls_tree_68.nwk"))
# reuse the species -> tree tip map written by 14b so both analyses keep/drop the same species
dd <- as.data.frame(d[tip %in% tr$tip.label]); rownames(dd) <- dd$tip; t2 <- keep.tip(tr, dd$tip)
dd$z_lq <- as.numeric(scale(dd$lq)); dd$z_n50 <- as.numeric(scale(log10(dd$old_contig_n50)))
dd$log_loss_old <- log10(dd$loss_old); dd$log_loss_new <- log10(dd$loss_new)
sp_res <- rbindlist(lapply(list(c("log_loss_old", "z_lq"), c("log_loss_new", "z_lq"), c("log_loss_old", "z_n50"),
                                c("log_loss_new", "z_n50"), c("log_loss_old", "z_lq + z_n50"), c("log_loss_new", "z_lq + z_n50")), function(v) {
  m <- suppressWarnings(phylolm(as.formula(paste(v[1], "~", v[2])), data = dd, phy = t2, model = "lambda"))
  s <- summary(m)$coefficients; s <- s[rownames(s) != "(Intercept)", , drop = FALSE]
  data.table(response = v[1], model = v[2], term = rownames(s), estimate = s[, 1], se = s[, 2], p = s[, 4], lambda = m$optpar, n = nrow(dd))
}))
fwrite(sp_res, file.path(der, "longevity_species_level.tsv"), sep = "\t"); print(sp_res)

# gene-level rank-sum scan
sp <- dd$species; ph <- setNames(dd$lq, sp)
prep <- function(col) {
  w <- dcast(st[species %in% sp], ref_gene ~ species, value.var = col)
  M <- as.matrix(w[, -1]); rownames(M) <- w$ref_gene; M <- M[, sp]
  n1 <- rowSums(M == 1, na.rm = TRUE); n0 <- rowSums(M == 0, na.rm = TRUE)
  keep <- n1 >= 3 & n0 >= 3
  list(M = M[keep, , drop = FALSE], ok = !is.na(M[keep, , drop = FALSE]), n1 = n1[keep], n0 = n0[keep], genes = rownames(M)[keep])
}
rk <- function(P, p) {   # Mann-Whitney z of the phenotype, ranks within the species usable for each gene
  R <- t(apply(P$ok, 1, function(o) { r <- rep(NA_real_, length(p)); r[o] <- rank(p[o]); r }))
  s1 <- rowSums(R * (P$M == 1), na.rm = TRUE); N <- P$n1 + P$n0
  z <- (s1 - P$n1 * (N + 1) / 2) / sqrt(P$n1 * P$n0 * (N + 1) / 12)
  list(z = z, p = 2 * pnorm(-abs(z)))
}
Po <- prep("o"); Pn <- prep("n")
oo <- rk(Po, ph); on <- rk(Pn, ph)
hit_o <- Po$genes[oo$p < 0.01]; hit_n <- Pn$genes[on$p < 0.01]
obs_overlap <- length(intersect(hit_o, hit_n)) / length(hit_o)
# Joint phylogenetic null: the SAME simulated phenotype (BM on the tree, observed values assigned by
# rank) is scanned with old and new statuses, giving nulls for the hit counts AND for the old/new overlap.
set.seed(1); sp_tips <- dd$tip[match(names(ph), dd$species)]
nul <- t(replicate(200, {
  sim <- rTraitCont(t2, model = "BM")[sp_tips]; pp <- setNames(sort(ph)[rank(sim, ties.method = "first")], names(ph))
  ro <- rk(Po, pp); rn <- rk(Pn, pp); ho <- Po$genes[ro$p < 0.01]; hn <- Pn$genes[rn$p < 0.01]
  c(ho = length(ho), hn = length(hn), ov = if (length(ho)) length(intersect(ho, hn)) / length(ho) else NA,
    ho3 = sum(ro$p < 0.001), hn3 = sum(rn$p < 0.001))
}))
# plain shuffle, scored with both status matrices
shuf <- t(replicate(200, { pp <- setNames(sample(ph), names(ph)); c(o = sum(rk(Po, pp)$p < 0.01), n = sum(rk(Pn, pp)$p < 0.01)) }))
g <- merge(data.table(ref_gene = Po$genes, n_loss_old = Po$n1, z_old = oo$z, p_old = oo$p),
           data.table(ref_gene = Pn$genes, n_loss_new = Pn$n1, z_new = on$z, p_new = on$p), by = "ref_gene", all = TRUE)
fwrite(g, file.path(der, "longevity_gene_scan.tsv.gz"), sep = "\t")
summ <- data.table(
  n_species = nrow(dd), genes_tested_old = length(Po$genes), genes_tested_new = length(Pn$genes),
  hits01_old = length(hit_o), hits01_new = length(hit_n),
  expected01_old = mean(nul[, "ho"]), expected01_new = mean(nul[, "hn"]),
  null01_q95_old = quantile(nul[, "ho"], 0.95), null01_q95_new = quantile(nul[, "hn"], 0.95),
  shuffle_expected01_old = mean(shuf[, "o"]), shuffle_expected01_new = mean(shuf[, "n"]),
  hits001_old = sum(oo$p < 0.001), hits001_new = sum(on$p < 0.001),
  expected001_old = mean(nul[, "ho3"]), expected001_new = mean(nul[, "hn3"]),
  null001_q95_old = quantile(nul[, "ho3"], 0.95), null001_q95_new = quantile(nul[, "hn3"], 0.95),
  hits01_both = length(intersect(hit_o, hit_n)), overlap_frac_observed = obs_overlap,
  overlap_frac_null_mean = mean(nul[, "ov"], na.rm = TRUE),
  overlap_frac_null_q025 = quantile(nul[, "ov"], 0.025, na.rm = TRUE), overlap_frac_null_q975 = quantile(nul[, "ov"], 0.975, na.rm = TRUE),
  overlap_p_lower = (sum(nul[, "ov"] <= obs_overlap, na.rm = TRUE) + 1) / (sum(!is.na(nul[, "ov"])) + 1),
  overlap_p_two_sided = min(1, 2 * min((sum(nul[, "ov"] <= obs_overlap, na.rm = TRUE) + 1), (sum(nul[, "ov"] >= obs_overlap, na.rm = TRUE) + 1)) /
                              (sum(!is.na(nul[, "ov"])) + 1)),
  old_hits_not_tested_in_new = sum(!hit_o %in% Pn$genes),
  spearman_z_old_new = cor(g$z_old, g$z_new, use = "complete.obs", method = "spearman"))
fwrite(summ, file.path(der, "longevity_scan_summary.tsv"), sep = "\t"); print(t(summ))
