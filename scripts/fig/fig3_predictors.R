# Figure 3 (draft): what predicts false gene losses?
# Inputs: DER/pgls_false_loss.tsv (14b), DER/toga2_batch_table.tsv (06), DER/gene_level_model_pooled.tsv and
#         DER/gene_level_model_by_species.tsv (16b). Output: figures/<drafts>/fig3_predictors.{pdf,png}
#         DER/panel_pgls.tsv and DER/panel_old_new.tsv (20).
# A: ordinary least-squares R^2 of single predictors of the false-loss fraction (logit); phylogenetic R^2 depends on each
#    model's lambda and is not comparable across models. Asterisks give the PGLS P. Sources:
#    NCBI-reported, conserved-protein panel (miniprot, computed without TOGA2 output) and TOGA-derived (descriptive only).
# B: false-loss fraction vs old-assembly contig N50 (one point per species).
# B2: false-loss fraction vs panel proteins missing in the old assembly, coloured by panel proteins disrupted.
# C: gene features, pooled odds ratio per SD (gene-clustered 95% CI) and per-species coefficients.
source("scripts/fig/fig_common.R")
pg <- fread(file.path(DER, "pgls_false_loss.tsv"))[response == "y_frac" & grepl("^uni_", model)]
lab <- c(x_n50 = "Contig N50", x_gap = "Gap fraction", x_cov = "Sequencing depth",
         x_inact = "Ancestral genes with\ninactivating mutations", x_miss = "Ancestral genes with\nmissing sequence")
pg[, pred := factor(lab[term], levels = rev(lab))]
pg[, source := fifelse(term %in% c("x_inact", "x_miss"), "TOGA-derived (circular)", "NCBI-reported")]
pp <- fread(file.path(DER, "panel_pgls.tsv"))[response == "y_frac" & model %in% c("panel_disrupted", "panel_missing") & term != "(Intercept)"]
plab <- c(x_pdis = "Panel proteins disrupted
(frameshift or stop)", x_pmiss = "Panel proteins truncated
or absent")
pp[, `:=`(pred = plab[term], source = "Protein panel (without TOGA2 output)")]
lab <- c(lab, plab)
pg <- rbind(pg[, .(term, r2 = r2_ols, n, p, source)], pp[, .(term, r2 = r2_ols, n, p, source)])
pg[, pred := factor(lab[term], levels = rev(lab))]
pg[, sig := fifelse(p < 0.001, "***", fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", "n.s.")))]
pm <- fread(file.path(DER, "panel_pgls.tsv"))[response == "y_frac" & model == "n50+panel"]
a <- ggplot(pg, aes(r2, pred, fill = source)) + geom_col(width = 0.7) +
  geom_text(aes(label = paste0(sig, "  n = ", n)), hjust = -0.1, size = 2.2) +
  scale_x_continuous(limits = c(0, 0.85), expand = c(0, 0)) +
  scale_fill_manual(values = c("NCBI-reported" = OI[["blue"]], "Protein panel (without TOGA2 output)" = OI[["green"]], "TOGA-derived (circular)" = OI[["grey"]])) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(subtitle = sprintf("Both panel measures with N50: OLS R² %.2f, N50 P = %.2f", pm$r2_ols[1], pm[term == "x_n50", p])) +
  labs(x = expression("Ordinary least-squares " * R^2), y = NULL) + theme_agl(7)
b <- fread(file.path(DER, "toga2_batch_table.tsv"))
po <- fread(file.path(DER, "panel_old_new.tsv"))
b2 <- ggplot(po, aes(old_pmiss, frac, colour = old_pdis)) + geom_point(size = 1) +
  scale_x_log10(labels = percent_format(accuracy = 0.1)) + scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_colour_viridis_c(labels = percent_format(accuracy = 1), name = "Frameshift
or stop") + guides(colour = guide_colourbar(barwidth = unit(28, "mm"))) +
  labs(x = "Panel proteins truncated or absent, fragmented assembly", y = "Fragmented-assembly losses intact",
       subtitle = sprintf("%d species with panel data", nrow(po))) + theme_agl(7) +
  theme(legend.title = element_text(size = 6))   # colour bar = share of panel proteins with a frameshift or stop
rho <- cor(log10(b$old_contig_n50), b$frac, method = "spearman")
bb <- ggplot(b, aes(old_contig_n50, frac)) + geom_point(size = 1, colour = COL_OLD, alpha = 0.8) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey40", linewidth = 0.4) +
  scale_x_log10(labels = lab_bp) + scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = "Fragmented assembly contig N50", y = "Fragmented-assembly losses intact",
       subtitle = sprintf("%s species, Spearman ρ = %.2f", comma0(nrow(b)), rho)) + theme_agl(7)
pool <- fread(file.path(DER, "gene_level_model_pooled.tsv"))
fl <- c(z_len = "CDS length", z_exon = "Coding exons\n(given length)", z_gc3 = "GC3")
pool[, feat := factor(fl[term], levels = rev(fl))]
by <- melt(fread(file.path(DER, "gene_level_model_by_species.tsv"))[, .(species, z_len = b_len, z_exon = b_exon, z_gc3 = b_gc3)],
           id.vars = "species", variable.name = "term", value.name = "b")
by[, feat := factor(fl[as.character(term)], levels = rev(fl))]
c <- ggplot() + geom_vline(xintercept = 1, linetype = 2, colour = "grey60") +
  geom_point(data = by, aes(exp(b), feat), position = position_jitter(height = 0.15, seed = 1), size = 0.5, colour = "grey65") +
  geom_pointrange(data = pool, aes(odds_ratio_per_sd, feat, xmin = or_low, xmax = or_high), colour = OI[["vermillion"]], size = 0.3) +
  scale_x_log10() + labs(x = "Odds ratio of a false loss-like call per SD (log scale)", y = NULL,
                         subtitle = paste0("Pooled (red, gene-clustered 95% CI) and per species (grey); ", comma0(pool$n_rows[1]), " gene × species")) +
  theme_agl(7)
fig <- wrap_elements(full = a + labs(tag = "a")) / (wrap_elements(full = bb + labs(tag = "b")) | wrap_elements(full = b2 + labs(tag = "c"))) /
  wrap_elements(full = c + labs(tag = "d")) + plot_layout(heights = c(1, 0.9, 0.8))
save_fig(fig, "fig3_predictors", 170, 180)
cat("fig3 done\n")
