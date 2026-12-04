# Supplementary figures (drafts), v2 data.
# Numbered in order of first citation in the manuscript: S1 matched vs poorest pair choice, per-species false-loss fraction
# (05b/06); S2 false-loss fraction by old-assembly technology (09); S3 GC3 AUC distribution (08); S4 TOGA2
# processed-pseudogene loci old vs new under two filters (13b).
source("scripts/fig/fig_common.R")
g <- fread(file.path(DER, "toga2_batch_gc_summary.tsv"))
s1 <- ggplot(g, aes(auc_gc3)) + geom_histogram(binwidth = 0.025, fill = OI[["sky"]], colour = "white") +
  geom_vline(xintercept = 0.5, linetype = 2) +
  labs(x = "AUC: GC3 of falsely lost vs both-intact genes", y = "Species",
       subtitle = sprintf("%d species; median %.2f; %d above 0.5", nrow(g), median(g$auc_gc3), sum(g$auc_gc3 > 0.5))) + theme_agl(7)
save_fig(s1, "figS3_gc3_auc", 90, 70)
t <- fread(file.path(DER, "toga2_batch_by_tech.tsv"))
tl <- c(dnazoo = "DNA Zoo
(scaffolding source)", discovar = "DISCOVAR
(Illumina)", illumina = "Other
Illumina", linked_10x = "10x linked
reads",
        sanger = "Sanger", unknown = "Unknown")   # readable labels
t[, tech_lab := paste0(tl[tech_class], "
n = ", .N), by = tech_class]
s2 <- ggplot(t, aes(reorder(tech_lab, frac, median), frac)) + geom_boxplot(outlier.shape = NA, fill = "grey90") +
  geom_point(position = position_jitter(width = 0.15, seed = 1), size = 0.8, colour = OI[["vermillion"]]) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = "Technology or source of the fragmented assembly", y = "Fragmented-assembly losses intact in contiguous") + theme_agl(7)
save_fig(s2, "figS2_by_tech", 90, 70)
a <- fread(file.path(DER, "toga2_pseudogenes_filtered_by_species.tsv"))[, filt := "Coverage ≥ 50%"]
b <- fread(file.path(DER, "toga2_pseudogenes_filtered_by_species_sc20k.tsv"))[, filt := "Coverage ≥ 50% and scaffold ≥ 20 kb"]
ab <- rbind(a, b)
s3 <- ggplot(ab, aes(old_loci, new_loci)) + geom_abline(linetype = 2, colour = "grey60") + geom_point(size = 0.8, colour = OI[["purple"]]) +
  facet_wrap(~filt) + scale_x_log10(labels = comma0) + scale_y_log10(labels = comma0) +
  labs(x = "Processed-pseudogene loci, fragmented assembly", y = "Contiguous assembly") + theme_agl(7)
save_fig(s3, "figS4_pseudogenes", 160, 75)
m <- merge(fread(file.path(DER, "toga2_batch_table_matched.tsv"))[, .(species, matched = frac)],
           fread(file.path(DER, "toga2_batch_table_poorest.tsv"))[, .(species, poorest = frac)], by = "species")
s4 <- ggplot(m, aes(matched, poorest)) + geom_abline(linetype = 2, colour = "grey60") + geom_point(size = 1, colour = OI[["blue"]]) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) + scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = "False-loss fraction, most likely published fragmented assembly", y = "Least contiguous fragmented assembly",
       subtitle = sprintf("%d species; %d with a different fraction", nrow(m), sum(m$matched != m$poorest))) + theme_agl(7)
save_fig(s4, "figS1_matched_vs_poorest", 90, 80)
# Additional file 2: one PDF, one figure per page in order of citation, each with its title and legend
cap <- list(
  list(s4, "Fig. S1. False-loss fraction with two choices of fragmented assembly.",
       "Per species, the fraction of genes lost in the fragmented assembly that are intact in the contiguous assembly, using the assembly most likely used in published work (x) or the least contiguous TOGA2 assembly (y); dashed line, equality."),
  list(s2, "Fig. S2. False-loss fraction by technology or source of the fragmented assembly.",
       "Boxes, quartiles; points, species. DNA Zoo is a scaffolding source, not a sequencing technology; groups with fewer than three species were not tested (Kruskal-Wallis permutation P = 0.52)."),
  list(s1, "Fig. S3. GC3 bias of false losses.",
       "Per species, area under the curve separating falsely lost from intact genes by GC content at third codon positions of the contiguous assembly's ortholog; dashed line, no difference."),
  list(s3, "Fig. S4. TOGA2 processed-pseudogene loci under two filters.",
       "Loci per species in the fragmented (x) and contiguous (y) assembly, filtered by coverage of the parent coding sequence (left) or additionally by a minimum scaffold length of 20 kb (right); dashed line, equality."))
cairo_pdf(file.path(OUT, "Additional_file_2.pdf"), width = 180 / 25.4, height = 150 / 25.4, onefile = TRUE)
for (k in cap) print(k[[1]] + labs(title = k[[2]], caption = paste(strwrap(k[[3]], 110), collapse = "\n")) +
                       theme(plot.title = element_text(size = 9, face = "bold"), plot.caption = element_text(hjust = 0, size = 7)))
invisible(dev.off())
cat("supplementary figures done\n")
