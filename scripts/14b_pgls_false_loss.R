# Phylogenetic regression of false-loss metrics on old-assembly quality (68 TOGA2 species).
#
# Usage: Rscript 14b_pgls_false_loss.R RAW_DIR DERIVED_DIR
# Inputs : DERIVED_DIR/toga2_batch_table.tsv (06), DERIVED_DIR/toga2_batch_ncbi_quality.tsv (14a),
#          RAW_DIR/external/upham2019_DNAonly_4098sp_NDexp_MCC.tre (Upham et al. 2019, DNA-only MCC tree)
# Outputs: DERIVED_DIR/pgls_false_loss.tsv (one row per model term), DERIVED_DIR/pgls_tree_68.nwk
# Responses: logit(frac) = logit of the share of old-assembly "lost" genes intact in the new assembly;
#            asym_per1k = (loss-like old->intact minus new->intact) / 1000.
# Predictors (old assembly, standardised): log10 contig N50; log10 ancestral genes with inactivating mutations
#            (base-error proxy, TOGA-derived); log10 ancestral genes with missing sequence (TOGA-derived);
#            logit gap fraction and log10 sequencing depth from NCBI (TOGA-independent; subset with an NCBI record).
# Model: phylolm with Pagel's lambda; OLS fits reported alongside for comparison.
suppressMessages({ library(ape); library(phylolm) })
args <- commandArgs(trailingOnly = TRUE); raw <- args[1]; der <- args[2]

b <- read.delim(file.path(der, "toga2_batch_table.tsv"))
q <- read.delim(file.path(der, "toga2_batch_ncbi_quality.tsv"))
d <- merge(b, q[, c("species", "old_gap_fraction", "old_coverage")], by = "species")
d$old_gap_fraction <- suppressWarnings(as.numeric(d$old_gap_fraction))
d$old_coverage <- suppressWarnings(as.numeric(d$old_coverage))

tr <- read.nexus(file.path(raw, "external", "upham2019_DNAonly_4098sp_NDexp_MCC.tre"))
tr$tip.label <- sub("^([^_]+_[^_]+)_.*$", "\\1", tr$tip.label)
# Names in TOGA2/NCBI that differ from Upham 2019 (same species, older or alternative names)
# (applied only when the TOGA2 name itself is not a tip of the tree)
syn <- c(Carlito_syrichta = "Tarsius_syrichta", Alexandromys_fortis = "Microtus_fortis",
         Alexandromys_oeconomus = "Microtus_oeconomus", Equus_przewalskii = "Equus_ferus",
         Giraffa_tippelskirchi = "Giraffa_camelopardalis",
         Leucopleurus_acutus = "Lagenorhynchus_acutus", Lyroderma_lyra = "Megaderma_lyra",
         Balaenoptera_ricei = "Balaenoptera_edeni")   # B. ricei was split from B. edeni in 2021; shares its tip
d$tip <- gsub(" ", "_", d$species)
d$tip_tree <- ifelse(!d$tip %in% tr$tip.label & d$tip %in% names(syn), syn[d$tip], d$tip)
miss <- d$tip_tree[!d$tip_tree %in% tr$tip.label]
if (length(miss)) cat("Not in tree (dropped):", miss, "\n")
# species mapped to the same tree tip (e.g. two giraffes) -> keep the first, report
dup <- duplicated(d$tip_tree); if (any(dup)) cat("Same tree tip, dropped duplicate:", d$species[dup], "\n")
d <- d[d$tip_tree %in% tr$tip.label & !dup, ]
tr <- keep.tip(tr, d$tip_tree); rownames(d) <- d$tip_tree
write.tree(tr, file.path(der, "pgls_tree_68.nwk"))
# species -> tree tip map, reused by 17 so both analyses drop/keep the same species
write.table(data.frame(species = d$species, tip = d$tip_tree), file.path(der, "pgls_tree_map.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("species in models:", nrow(d), "\n")

lg <- function(p) { p <- pmin(pmax(p, 1e-3), 1 - 1e-3); log(p / (1 - p)) }
z <- function(x) as.numeric(scale(x))
d$y_frac <- lg(d$frac); d$y_asym <- d$asym / 1000   # thousands of genes
d$y_asym_norm <- d$asym_norm                       # (old->intact - new->intact) / their sum, in [-1, 1]
d$x_n50 <- z(log10(d$old_contig_n50)); d$x_inact <- z(log10(d$old_anc_inact)); d$x_miss <- z(log10(d$old_anc_miss + 1))
zna <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
d$x_gap <- zna(ifelse(is.na(d$old_gap_fraction), NA, lg(d$old_gap_fraction)))
d$x_cov <- zna(log10(pmin(d$old_coverage, 500)))   # NCBI-reported sequencing depth; values > 500x (e.g. 8356x) treated as entry errors and capped

fit <- function(resp, preds, data, label) {
  data <- data[complete.cases(data[, c(resp, preds)]), ]; t2 <- keep.tip(tr, rownames(data))
  for (v in preds) data[[v]] <- as.numeric(scale(data[[v]]))   # per SD of THIS model's species
  f <- as.formula(paste(resp, "~", paste(preds, collapse = " + ")))
  m <- phylolm(f, data = data, phy = t2, model = "lambda")
  o <- lm(f, data = data); so <- summary(o)$coefficients
  s <- summary(m)$coefficients
  data.frame(model = label, response = resp, term = rownames(s), n = nrow(data), lambda = round(m$optpar, 3),
             estimate = round(s[, "Estimate"], 4), se = round(s[, "StdErr"], 4), p = signif(s[, "p.value"], 3),
             r2 = round(m$r.squared, 3), r2_ols = round(summary(o)$r.squared, 3), aic = round(AIC(m), 1),
             ols_estimate = round(so[rownames(s), 1], 4), ols_p = signif(so[rownames(s), 4], 3),
             row.names = NULL)   # same leading columns as 20_panel_pgls.R
}
res <- list()
for (resp in c("y_frac", "y_asym", "y_asym_norm")) {
  for (x in c("x_n50", "x_inact", "x_miss", "x_gap", "x_cov")) res[[length(res) + 1]] <- fit(resp, x, d, paste0("uni_", x))
  res[[length(res) + 1]] <- fit(resp, c("x_n50", "x_inact", "x_miss"), d, "multi_toga")
  res[[length(res) + 1]] <- fit(resp, c("x_n50", "x_gap", "x_cov"), d, "multi_ncbi_only")
}
out <- do.call(rbind, res); out <- out[out$term != "(Intercept)", ]
write.table(out, file.path(der, "pgls_false_loss.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(out, row.names = FALSE)
