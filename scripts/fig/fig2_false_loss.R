# Figure 2 (draft): how common are false gene losses in old assemblies? (68 species with old and new TOGA2 runs)
# Inputs: DER/toga2_batch_table.tsv (06), DER/pilot/myoLuc_hg38.status_matrix.tsv (04).
# Output: figures/drafts/fig2_false_loss.{pdf,png}
# A: per species, share of genes called lost (L) in the old assembly that are intact (FI/I) in the new one.
# B: per species, loss-like (L/UL) -> intact flips in each direction (old->new vs new->old), paired.
# C: little brown bat gene-status transition matrix (old rows, new columns), cell = number of genes.
source("scripts/fig/fig_common.R")
b <- fread(file.path(DER, "toga2_batch_table.tsv"))
b[, order := factor(order, levels = names(sort(table(order), decreasing = TRUE)))]
b[, species := factor(species, levels = species[order(frac)])]
ord_cols <- setNames(unname(OI[c("blue", "orange", "green", "purple", "vermillion", "sky", "yellow", "grey", "black")])[seq_along(levels(b$order))], levels(b$order))
med <- median(b$frac); pooled <- sum(b$lost_old_intact_new) / sum(b$lost_old)
a <- ggplot(b, aes(frac, species, fill = order)) + geom_col(width = 0.75) +
  geom_vline(xintercept = med, linetype = 2, colour = "grey40") +
  annotate("text", x = med, y = 3, label = paste0(" median ", percent(med, accuracy = 0.1), "; pooled ", percent(pooled, accuracy = 0.1)),
           hjust = 0, size = 2.4) +
  scale_x_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = ord_cols) +
  labs(x = "Losses in fragmented assembly intact in contiguous", y = NULL) +
  theme_agl(7) + theme(axis.text.y = element_text(size = 5, face = "italic"), legend.text = element_text(size = 6)) +
  guides(fill = guide_legend(nrow = 3))
bb <- melt(b[, .(species, `Fragmented → contiguous` = losslike_old_intact_new, `Contiguous → fragmented` = losslike_new_intact_old)], id.vars = "species")
nmore <- b[asym > 0, .N]
p2 <- ggplot(bb, aes(variable, value, group = species)) + geom_line(colour = "grey80", linewidth = 0.3) +
  geom_point(aes(colour = variable), size = 0.9) +
  scale_y_log10(labels = comma0) + scale_colour_manual(values = c(COL_OLD, COL_NEW), guide = "none") +
  labs(x = "Direction of loss-like → intact change", y = "Genes (log scale)",
       subtitle = paste0(nmore, " of ", nrow(b), " species: more fragmented → contiguous")) + theme_agl(7)
m <- fread(file.path(DER, "pilot", "myoLuc_hg38.status_matrix.tsv")); setnames(m, 1, "old")
mm <- melt(m, id.vars = "old", variable.name = "new", value.name = "n")
lev <- c("FI", "I", "PI", "M", "UL", "L", "PG", "N")
mm[, `:=`(old = factor(old, levels = rev(lev)), new = factor(new, levels = lev))]
c <- ggplot(mm, aes(new, old, fill = log10(n + 1))) + geom_tile(colour = "white") +
  geom_text(aes(label = comma0(n)), size = 1.9) +
  scale_fill_gradient(low = "white", high = OI[["sky"]], guide = "none") +
  labs(x = "Contiguous assembly (HiFi)", y = "Fragmented assembly (DNA Zoo)", subtitle = "Myotis lucifugus, 20,238 genes") +
  theme_agl(7) + theme(plot.subtitle = element_text(face = "italic"))
fig <- (a + labs(tag = "a")) | (wrap_elements(full = p2 + labs(tag = "b")) / wrap_elements(full = c + labs(tag = "c")))
fig <- fig + plot_layout(widths = c(1, 1.1))
save_fig(fig, "fig2_false_loss", 170, 175)
cat(sprintf("fig2 done: median %.3f pooled %.3f; %d/%d species more old->new\n", med, pooled, nmore, nrow(b)))
