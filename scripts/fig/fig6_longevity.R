# Figure 6 (draft): does the assembly change gene-loss / longevity associations?
# Inputs: DER/toga2_batch_table.tsv (06), DER/longevity_species_level.tsv and DER/longevity_scan_summary.tsv (17),
#         DER/toga2_batch/<species>.genes.tsv (loss-like counts). Output: figures/<drafts>/fig7_longevity.{pdf,png}
# A: per species, loss-like genes (L/UL) vs old-assembly contig N50, old and new assembly (PGLS p from 17).
# B: number of nominal hits (p < 0.01) in the gene-level longevity scan vs the phylogenetic null (mean, 95% quantile)
#    and the plain-shuffle expectation for each scan.
# C: overlap of old and new hits: observed vs joint phylogenetic null (mean, 2.5-97.5%).
source("scripts/fig/fig_common.R")
b <- fread(file.path(DER, "toga2_batch_table.tsv"))
cnt <- rbindlist(lapply(b$species, function(s) {
  g <- fread(file.path(DER, "toga2_batch", paste0(gsub(" ", "_", s), ".genes.tsv")), select = c("status_old", "status_new"))
  data.table(species = s, Old = sum(g$status_old %in% c("L", "UL")), New = sum(g$status_new %in% c("L", "UL")))
}))
cnt <- merge(cnt, b[, .(species, old_contig_n50)], by = "species")
m <- melt(cnt, id.vars = c("species", "old_contig_n50"), variable.name = "assembly", value.name = "loss")
sp <- fread(file.path(DER, "longevity_species_level.tsv"))
pv <- sp[model == "z_n50", setNames(p, ifelse(grepl("old", response), "Old", "New"))]
m[, assembly := factor(assembly, levels = c("Old", "New"), labels = c(sprintf("Fragmented assembly (phylogenetic regression, P = %s)", format(signif(pv["Old"], 2), scientific = FALSE)), sprintf("Contiguous assembly (phylogenetic regression, P = %s)", format(signif(pv["New"], 2), scientific = FALSE))))]
a <- ggplot(m, aes(old_contig_n50, loss, colour = assembly)) + geom_point(size = 0.9, alpha = 0.8) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.5) +
  scale_x_log10(labels = lab_bp) + scale_y_log10(labels = comma0) +
  scale_colour_manual(values = setNames(c(COL_OLD, COL_NEW), levels(m$assembly))) + guides(colour = guide_legend(nrow = 2)) +
  labs(x = "Fragmented assembly contig N50", y = "Loss-like genes per species
(lost or uncertain loss)",
       subtitle = sprintf("Points: %d species; P values from the %d species with longevity data", nrow(cnt), sp$n[1])) + theme_agl(7)
s <- fread(file.path(DER, "longevity_scan_summary.tsv"))
h <- data.table(set = c("Old", "New"), obs = c(s$hits01_old, s$hits01_new), null = c(s$expected01_old, s$expected01_new),
                q95 = c(s$null01_q95_old, s$null01_q95_new), shuf = c(s$shuffle_expected01_old, s$shuffle_expected01_new))
h[, set := factor(set, levels = c("Old", "New"), labels = c("Fragmented", "Contiguous"))]
bb <- ggplot(h, aes(set)) + geom_errorbar(aes(ymin = 0, ymax = q95), width = 0.25, colour = "grey60") +
  geom_point(aes(y = null), shape = 4, size = 2, colour = "grey40") + geom_point(aes(y = obs, colour = set), size = 2.2) +
  geom_errorbar(aes(ymin = shuf, ymax = shuf), width = 0.35, linetype = 3, colour = OI[["purple"]]) +
  annotate("text", x = 0.55, y = max(h$shuf), label = "plain shuffle", vjust = -0.5, hjust = 0, size = 2.2, colour = OI[["purple"]]) +
  scale_colour_manual(values = c(Fragmented = COL_OLD, Contiguous = COL_NEW), guide = "none") +
  labs(x = "Assembly used for loss calls", y = "Genes with P < 0.01",
       subtitle = sprintf("%d species; ×, null mean; bar, 95%% quantile", s$n_species)) + theme_agl(7)
ov <- data.table(what = c("Observed", "Phylogenetic null"), v = c(s$overlap_frac_observed, s$overlap_frac_null_mean),
                 lo = c(NA, s$overlap_frac_null_q025), hi = c(NA, s$overlap_frac_null_q975))
cc <- ggplot(ov, aes(what, v)) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, colour = "grey60", na.rm = TRUE) +
  geom_point(size = 2.2, colour = c(OI[["vermillion"]], "grey40")) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = NULL, y = "Hits shared with
contiguous scan", subtitle = sprintf("Two-sided P = %.2f", s$overlap_p_two_sided)) + theme_agl(7)
fig <- wrap_elements(full = a + labs(tag = "a")) | (wrap_elements(full = bb + labs(tag = "b")) / wrap_elements(full = cc + labs(tag = "c")))
fig <- fig + plot_layout(widths = c(1.3, 1))
save_fig(fig, "fig6_longevity", 170, 110)
cat("fig6 (longevity) done\n")
