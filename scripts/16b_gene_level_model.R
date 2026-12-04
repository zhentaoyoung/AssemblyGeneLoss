# Which gene features make a gene more likely to be falsely called lost in an old assembly?
#
# Usage: Rscript 16b_gene_level_model.R DERIVED_DIR
# Input : DERIVED_DIR/gene_level_false_loss.tsv.gz (16a)
# Output: DERIVED_DIR/gene_level_model_pooled.tsv  (pooled logistic, species as fixed effects; odds ratios per SD;
#         SEs clustered by reference gene with sandwich::vcovCL, naive SEs kept for comparison)
#         DERIVED_DIR/gene_level_model_by_species.tsv (same predictors fitted per species)
# Predictors (standardised over all rows): GC3 of the CDS in the new assembly; log10 human CDS length;
#   log10 number of human coding exons. Rows with missing features are dropped.
suppressMessages({ library(data.table); library(sandwich) })
der <- commandArgs(trailingOnly = TRUE)[1]
d <- fread(file.path(der, "gene_level_false_loss.tsv.gz"), na.strings = "NA")
d <- d[!is.na(gc3_new) & !is.na(n_exons_hs) & !is.na(cds_len_hs) & n_exons_hs > 0]
d[, z_gc3 := as.numeric(scale(gc3_new))]
d[, z_len := as.numeric(scale(log10(cds_len_hs)))]
d[, z_exon := as.numeric(scale(log10(n_exons_hs)))]
cat("rows", nrow(d), "species", uniqueN(d$species), "false-loss rows", sum(d$y), "\n")
m <- glm(y ~ factor(species) + z_gc3 + z_len + z_exon, family = binomial, data = d)
# standard errors clustered by reference gene: the same genes recur in every species
V <- vcovCL(m, cluster = ~ref_gene, type = "HC0")
k <- c("z_gc3", "z_len", "z_exon"); est <- coef(m)[k]; se <- sqrt(diag(V)[k]); zz <- est / se
pv <- 2 * pnorm(-abs(zz)); se_naive <- summary(m)$coefficients[k, 2]
s <- cbind(est, se, zz, pv)
pooled <- data.frame(term = k, estimate = est, se = se, se_naive = se_naive, z = zz,
                     p = ifelse(pv < 1e-300, "<1e-300", signif(pv, 3)),
                     odds_ratio_per_sd = exp(s[, 1]), or_low = exp(s[, 1] - 1.96 * s[, 2]), or_high = exp(s[, 1] + 1.96 * s[, 2]),
                     n_rows = nrow(d), n_species = uniqueN(d$species))
fwrite(pooled, file.path(der, "gene_level_model_pooled.tsv"), sep = "\t")
print(pooled, row.names = FALSE)
by <- d[, {
  if (sum(y) >= 20) {
    mm <- glm(y ~ z_gc3 + z_len + z_exon, family = binomial)
    cf <- summary(mm)$coefficients
    .(n = .N, n_false = sum(y), b_gc3 = cf["z_gc3", 1], p_gc3 = cf["z_gc3", 4], b_len = cf["z_len", 1], p_len = cf["z_len", 4],
      b_exon = cf["z_exon", 1], p_exon = cf["z_exon", 4])
  } else .(n = .N, n_false = sum(y), b_gc3 = NA_real_, p_gc3 = NA_real_, b_len = NA_real_, p_len = NA_real_, b_exon = NA_real_, p_exon = NA_real_)
}, by = species]
fwrite(by, file.path(der, "gene_level_model_by_species.tsv"), sep = "\t")
for (k in c("gc3", "len", "exon")) {
  b <- by[[paste0("b_", k)]]; p <- by[[paste0("p_", k)]]
  cat(sprintf("%-5s per-species: median beta %.3f; positive %d/%d; positive & p<0.05 %d; negative & p<0.05 %d\n",
              k, median(b, na.rm = TRUE), sum(b > 0, na.rm = TRUE), sum(!is.na(b)), sum(b > 0 & p < 0.05, na.rm = TRUE),
              sum(b < 0 & p < 0.05, na.rm = TRUE)))
}
