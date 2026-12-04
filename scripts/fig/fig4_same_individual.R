# Figure 4 (draft): same-individual assembly pairs and the known-answer indel simulation.
# Inputs: DER/panel/panel_pairs.tsv (15b), DER/sim/sim_by_length.tsv (19).
# Output: figures/drafts/fig4_same_individual.{pdf,png}
# b: share of 1,486 conserved proteins (POLM excluded) with a frameshift/stop ("disrupted") and share missing, old vs new assembly.
# c: per pair, proteins fixed (disrupted -> intact), introduced (intact -> disrupted) and rescued (missing/partial -> intact).
# a: simulation on the HiFi bat assembly: observed vs expected share of intact proteins that become disrupted,
#    by CDS-length quintile, at two injected 1-bp indel rates.
source("scripts/fig/fig_common.R")
p <- fread(file.path(DER, "panel", "panel_pairs.tsv"))
p[, lab := paste0(species, ifelse(individual == "different_individuals", " (different individuals)", ""))]
p[, lab := factor(lab, levels = rev(lab))]
d <- rbind(p[, .(lab, metric = "Frameshift or stop", old = old_frac_disrupted, new = new_frac_disrupted)],
           p[, .(lab, metric = "Truncated or absent", old = old_frac_missing, new = new_frac_missing)])
a <- ggplot(d, aes(y = lab)) + geom_segment(aes(x = old, xend = new, yend = lab), colour = "grey70") +
  geom_point(aes(x = old, colour = "Fragmented"), size = 1.8) + geom_point(aes(x = new, colour = "Contiguous"), size = 1.8) +
  facet_wrap(~metric, scales = "free_x") + scale_x_continuous(labels = percent_format(accuracy = 1)) +
  scale_colour_manual(values = c("Fragmented" = COL_OLD, "Contiguous" = COL_NEW), breaks = c("Fragmented", "Contiguous")) +
  labs(x = "Share of 1,486 panel proteins", y = NULL) + theme_agl(7) + theme(axis.text.y = element_text(face = "italic"), panel.spacing.x = unit(5, "mm"))
t <- melt(p[, .(lab, Repaired = disrupted_to_intact, Introduced = intact_to_disrupted, Recovered = missing_or_partial_to_intact)],
          id.vars = "lab")
b <- ggplot(t, aes(value, lab, fill = variable)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = comma0(value)), position = position_dodge(width = 0.8), hjust = -0.2, size = 2) +
  scale_x_continuous(trans = "sqrt", expand = expansion(mult = c(0, 0.15)), breaks = c(0, 10, 50, 200, 750)) +
  scale_fill_manual(values = c(Repaired = OI[["green"]], Introduced = OI[["vermillion"]], Recovered = OI[["sky"]])) +
  labs(x = "Proteins (square-root scale)", y = NULL) + theme_agl(7) + theme(axis.text.y = element_text(face = "italic"))
s <- fread(file.path(DER, "sim", "sim_by_length.tsv"))[length_quintile != "all"]
s[, rate_lab := factor(paste0(format(rate, scientific = TRUE), " indels/bp"), levels = paste0(format(sort(unique(rate)), scientific = TRUE), " indels/bp"))]
s[, q := as.integer(length_quintile)]
c <- ggplot(s, aes(median_cds_nt)) +
  geom_line(aes(y = expected_disrupted, linetype = "Expected"), colour = "grey40") +
  geom_point(aes(y = observed_disrupted, shape = "Observed"), colour = OI[["purple"]], size = 1.8) + geom_line(aes(y = observed_disrupted, linetype = "Observed"), colour = OI[["purple"]]) +
  facet_wrap(~rate_lab, scales = "free_y") + scale_linetype_manual(values = c(Expected = 2, Observed = 1)) + guides(shape = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) + scale_x_continuous(labels = comma0) +
  labs(x = "Median CDS length of quintile (nt)", y = "Complete proteins that became disrupted", linetype = NULL) +
  theme_agl(7)
# panel order follows the text: a = simulation (validates the frameshift measure), b, c = pairs
fig <- wrap_elements(full = c + labs(tag = "a")) / (wrap_elements(full = a + labs(tag = "b")) | wrap_elements(full = b + labs(tag = "c"))) +
  plot_layout(heights = c(0.9, 1))
save_fig(fig, "fig4_same_individual", 170, 130)
cat("fig4 done\n")
