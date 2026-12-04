# TOGA-independent base-error and missing-sequence metrics as predictors of the false-loss metrics.
# Metrics come from miniprot best hits of 1,487 conserved human proteins per assembly (hpc/panel83_run.sh, hpc/panel_parse.py).
# All 82 species have panel data for both assemblies (the old aardvark assembly was re-downloaded after a truncated
# download and aligned on 2026-12-02); one giraffe is dropped from the PGLS because both giraffes share a tree tip.
#
# Usage: Rscript 20_panel_pgls.R DERIVED_DIR
# Inputs : DERIVED_DIR/toga2_batch_table_matched.tsv (06), DERIVED_DIR/panel83_summary.tsv and panel83_per_gene.tsv,
#          DERIVED_DIR/pgls_tree_68.nwk and pgls_tree_map.tsv (14b; one species per tree tip, so one giraffe is dropped)
# Outputs: DERIVED_DIR/panel_pgls.tsv (model terms, with AIC and OLS R^2), DERIVED_DIR/panel_old_new.tsv (per species)
# Predictors (old assembly, standardised within each model; logit scale):
#   pdis  = share of proteins with a frameshift or stop at coverage >= 80% ("disrupted")
#   pmiss = share "missing" = no hit OR best hit covering < 50% of the protein (mostly short hits,
#           so it partly measures fragmentation); split into pnohit (no alignment) and pshort (hit < 50% coverage).
# Phylolm R^2 depends on each model's lambda, so models are compared by AIC; OLS R^2 is reported alongside.
suppressMessages({ library(ape); library(phylolm) })
der <- commandArgs(trailingOnly = TRUE)[1]
b <- read.delim(file.path(der, "toga2_batch_table_matched.tsv"))
p <- read.delim(file.path(der, "panel83_summary.tsv"))
g <- read.delim(file.path(der, "panel83_per_gene.tsv"))
g$miss_kind <- ifelse(g$class != "missing", NA, ifelse(g$coverage > 0, "short", "nohit"))
k <- aggregate(cbind(nohit = g$miss_kind %in% "nohit", short = g$miss_kind %in% "short") ~ assembly, data = g, FUN = mean)
p <- merge(p, k, by = "assembly")
cat("missing calls: no hit", sum(g$miss_kind %in% "nohit"), "| hit < 50% coverage", sum(g$miss_kind %in% "short"), "\n")
cols <- c("assembly", "frac_disrupted", "frac_missing", "nohit", "short")
po <- setNames(p[, cols], c("old_assembly", "old_pdis", "old_pmiss", "old_pnohit", "old_pshort"))
pn <- setNames(p[, cols], c("new_assembly", "new_pdis", "new_pmiss", "new_pnohit", "new_pshort"))
d <- merge(merge(b, po, by = "old_assembly"), pn, by = "new_assembly")
cat("species with panel data for both assemblies:", nrow(d), "of", nrow(b), "; missing:", setdiff(b$species, d$species), "\n")
write.table(d[, c("species", "old_assembly", "new_assembly", "old_contig_n50", "frac", "asym_norm", "old_pdis", "new_pdis",
                  "old_pmiss", "new_pmiss", "old_pnohit", "new_pnohit", "old_pshort", "new_pshort")],
            file.path(der, "panel_old_new.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# paired old-vs-new tests, written to a table so the text has one source
w <- function(x, y) { t <- wilcox.test(x, y, paired = TRUE, exact = FALSE)
  data.frame(n = length(x), median_old = median(x), median_new = median(y), old_higher = sum(x > y), old_lower = sum(x < y),
             ties = sum(x == y), p_wilcoxon = t$p.value) }
pt <- do.call(rbind, lapply(c("pdis", "pmiss", "pnohit", "pshort"), function(v) cbind(measure = v, w(d[[paste0("old_", v)]], d[[paste0("new_", v)]]))))
if (file.exists(file.path(der, "panel83_gapsplit.tsv"))) {
  gs0 <- read.delim(file.path(der, "panel83_gapsplit.tsv"))
  pt <- rbind(pt, cbind(measure = "pdis_nogap", w(gs0$frac_dis_nogap[match(d$old_assembly, gs0$assembly)], gs0$frac_dis_nogap[match(d$new_assembly, gs0$assembly)])))
}
write.table(pt, file.path(der, "panel_paired_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(pt, row.names = FALSE)

tr <- read.tree(file.path(der, "pgls_tree_68.nwk")); mp <- read.delim(file.path(der, "pgls_tree_map.tsv"))
nomap <- setdiff(d$species, mp$species); if (length(nomap)) cat("not in tree map (dropped from PGLS):", nomap, "\n")
d <- merge(d, mp, by = "species"); d <- d[d$tip %in% tr$tip.label, ]; rownames(d) <- d$tip
lg <- function(p) { p <- pmin(pmax(p, 1e-3), 1 - 1e-3); log(p / (1 - p)) }
d$y_frac <- lg(d$frac); d$y_asym_norm <- d$asym_norm
d$x_n50 <- log10(d$old_contig_n50); d$x_pdis <- lg(d$old_pdis); d$x_pmiss <- lg(d$old_pmiss)
d$x_pnohit <- lg(d$old_pnohit); d$x_pshort <- lg(d$old_pshort)
# robustness: old minus new, which cancels each lineage's baseline divergence from human
d$x_dpdis <- lg(d$old_pdis) - lg(d$new_pdis); d$x_dpmiss <- lg(d$old_pmiss) - lg(d$new_pmiss)
# gap split (script 23): disrupted calls whose alignment spans a run of >= 10 N vs gap-free ones,
# and the share of all panel alignments spanning a gap (intra-scaffold gaps that miniprot aligns across)
gs_file <- file.path(der, "panel83_gapsplit.tsv")
has_gs <- file.exists(gs_file)
if (has_gs) {
  gs <- read.delim(gs_file)
  m <- match(d$old_assembly, gs$assembly)
  d$x_pdis_nogap <- lg(gs$frac_dis_nogap[m]); d$x_pdis_gap <- lg(gs$frac_dis_gap[m]); d$x_pgap <- lg(gs$frac_any_gap[m])
}
fit <- function(resp, preds, label) {
  x <- d[complete.cases(d[, c(resp, preds)]), ]; t2 <- keep.tip(tr, rownames(x))
  for (v in preds) x[[v]] <- as.numeric(scale(x[[v]]))
  f <- as.formula(paste(resp, "~", paste(preds, collapse = " + ")))
  m <- phylolm(f, data = x, phy = t2, model = "lambda"); s <- summary(m)$coefficients
  data.frame(model = label, response = resp, term = rownames(s), n = nrow(x), lambda = round(m$optpar, 3),
             estimate = signif(s[, "Estimate"], 4), se = signif(s[, "StdErr"], 4), p = signif(s[, "p.value"], 3),
             r2 = round(summary(m)$r.squared, 3), r2_ols = round(summary(lm(f, data = x))$r.squared, 3),
             aic = round(AIC(m), 1), row.names = NULL)
}
models <- list(n50 = "x_n50", panel_disrupted = "x_pdis", panel_missing = "x_pmiss",
               panel = c("x_pdis", "x_pmiss"), "n50+panel" = c("x_n50", "x_pdis", "x_pmiss"),
               "n50+panel_split" = c("x_n50", "x_pdis", "x_pnohit", "x_pshort"),
               "n50+panel_old_minus_new" = c("x_n50", "x_dpdis", "x_dpmiss"))
if (has_gs) models <- c(models, list(
  "panel_gapsplit" = c("x_pdis_nogap", "x_pdis_gap", "x_pmiss"),
  "n50+panel_gapsplit" = c("x_n50", "x_pdis_nogap", "x_pdis_gap", "x_pmiss"),
  "n50+panel_gapsplit+gaps" = c("x_n50", "x_pdis_nogap", "x_pdis_gap", "x_pmiss", "x_pgap")))
out <- do.call(rbind, unlist(lapply(c("y_frac", "y_asym_norm"), function(r)
  lapply(names(models), function(nm) fit(r, models[[nm]], nm))), recursive = FALSE))
write.table(out, file.path(der, "panel_pgls.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(out[out$term != "(Intercept)", ], row.names = FALSE)

# Robustness of the two-defect model: leave-one-species-out, and dropping the most influential species
# (largest Cook's distance in the OLS fit of the same model). Reports R2 ranges and the N50 P range when N50 is added.
loo <- function(drop) {
  keep <- setdiff(rownames(d), drop); dd <- d[keep, ]; t2 <- keep.tip(tr, keep)
  for (v in c("x_n50", "x_pdis", "x_pmiss")) dd[[v]] <- as.numeric(scale(dd[[v]]))
  m1 <- phylolm(y_frac ~ x_pdis + x_pmiss, data = dd, phy = t2, model = "lambda")
  m2 <- phylolm(y_frac ~ x_n50 + x_pdis + x_pmiss, data = dd, phy = t2, model = "lambda")
  c(r2 = summary(m1)$r.squared, p_n50 = summary(m2)$coefficients["x_n50", "p.value"],
    p_pdis = summary(m1)$coefficients["x_pdis", "p.value"], p_pmiss = summary(m1)$coefficients["x_pmiss", "p.value"])
}
L1 <- t(sapply(rownames(d), loo))
cd <- cooks.distance(lm(y_frac ~ as.numeric(scale(x_pdis)) + as.numeric(scale(x_pmiss)), data = d))
top <- names(sort(cd, decreasing = TRUE))
rob <- data.frame(check = c("leave_one_out", "drop_top3_cooks", "drop_top5_cooks"),
                  r2_min = c(min(L1[, "r2"]), loo(top[1:3])["r2"], loo(top[1:5])["r2"]),
                  r2_max = c(max(L1[, "r2"]), NA, NA),
                  p_n50_min = c(min(L1[, "p_n50"]), loo(top[1:3])["p_n50"], loo(top[1:5])["p_n50"]),
                  p_defects_max = c(max(L1[, c("p_pdis", "p_pmiss")]), max(loo(top[1:3])[3:4]), max(loo(top[1:5])[3:4])))
rob$dropped <- c("", paste(d[top[1:3], "species"], collapse = "; "), paste(d[top[1:5], "species"], collapse = "; "))
write.table(rob, file.path(der, "panel_pgls_robustness.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(rob, row.names = FALSE)
