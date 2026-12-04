# Figure 1 (draft): paired old/new assemblies for 232 mammal species, and the 82-species TOGA2 sample.
# Inputs: DER/assembly_pairs.tsv (02). Output: figures/drafts/fig1_pairs.{pdf,png}
# A: contig N50 old vs new per species (log-log), coloured by new-assembly technology class.
# B: release year of old and new assemblies.  C: properties of the pairs (counts computed from the table).
# D: the TOGA2 sample (DER/toga2_batch_table_matched.tsv, 05b/06): contig N50 of the fragmented vs contiguous assembly
#    per species, coloured by order, shape = source of the fragmented assembly.
source("scripts/fig/fig_common.R")
p <- fread(file.path(DER, "assembly_pairs.tsv"))
p[, tech_new := fifelse(grepl("^long", tech_class_new), "Long reads", "Short reads only")]
nA <- nrow(p)
a <- ggplot(p, aes(contig_n50_old, contig_n50_new, colour = tech_new)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey70") +
  geom_point(size = 1, alpha = 0.8) +
  scale_x_log10(labels = lab_bp) + scale_y_log10(labels = lab_bp) +
  scale_colour_manual(values = c("Long reads" = COL_NEW, "Short reads only" = OI[["orange"]])) +
  labs(x = "Older assembly contig N50", y = "Newer assembly contig N50", subtitle = paste0(comma0(nA), " species")) +
  theme_agl()
yr <- rbind(p[, .(year = as.integer(substr(release_date_old, 1, 4)), which = "Old")],
            p[, .(year = as.integer(substr(release_date_new, 1, 4)), which = "New")])
b <- ggplot(yr, aes(year, fill = which)) + geom_bar(position = position_dodge(preserve = "single"), width = 0.85) +
  scale_fill_manual(values = c(Old = COL_OLD, New = COL_NEW)) +
  labs(x = "Release year", y = "Assemblies") + theme_agl()
props <- data.table(
  property = c("Same individual", "Same BioProject", "Strict pair (<50 kb, ≥5 Mb)", "Old has RefSeq annotation",
               "New has RefSeq annotation", "Both annotated (incl. alternates)"),
  n = c(p[same_individual %in% c("same_biosample", "same_isolate_name"), .N], p[same_bioproject == TRUE, .N],
        p[strict_pair == TRUE, .N], p[refseq_annotation_old != "", .N], p[refseq_annotation_new != "", .N],
        p[(refseq_annotation_old != "" | annotated_old_alt_accession != "") & (refseq_annotation_new != "" | annotated_new_alt_accession != ""), .N]))
props[, property := factor(property, levels = rev(property))]
c <- ggplot(props, aes(n, property)) + geom_col(fill = OI[["grey"]], width = 0.7) +
  geom_text(aes(label = comma0(n)), hjust = -0.2, size = 2.6) +
  scale_x_continuous(limits = c(0, nA * 1.12), expand = c(0, 0)) +
  labs(x = paste0("Species (of ", comma0(nA), ")"), y = NULL) + theme_agl()
t <- fread(file.path(DER, "toga2_batch_table_matched.tsv"))
t[, order := factor(order, levels = names(sort(table(order), decreasing = TRUE)))]
t[, src := fifelse(old_source == "NCBI", "NCBI", fifelse(grepl("DNA Zoo", old_source), "DNA Zoo", "Other"))]
ocol <- setNames(unname(OI[c("blue", "orange", "green", "purple", "vermillion", "sky", "yellow", "grey", "black")])[seq_along(levels(t$order))], levels(t$order))
d <- ggplot(t, aes(old_contig_n50, new_contig_n50, colour = order, shape = src)) + geom_point(size = 1.3, alpha = 0.9) +
  geom_vline(xintercept = 1e5, linetype = 3, colour = "grey60") + geom_hline(yintercept = 1e6, linetype = 3, colour = "grey60") +
  scale_x_log10(labels = lab_bp) + scale_y_log10(labels = lab_bp) +
  scale_colour_manual(values = ocol, name = NULL) + scale_shape_manual(values = c(NCBI = 16, `DNA Zoo` = 17, Other = 15), name = "Fragmented from") +
  labs(x = "Fragmented assembly contig N50", y = "Contiguous assembly contig N50",
       subtitle = sprintf("TOGA2 sample: %d species", nrow(t))) + theme_agl(7) +
  theme(legend.position = "right", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 5.5), legend.title = element_text(size = 6))
b <- b + labs(tag = "b"); c <- c + labs(tag = "c"); a <- a + labs(tag = "a"); d <- d + labs(tag = "d")
# wrap the right column so patchwork does not push its y-axis titles away to align with panel A
fig <- (wrap_elements(full = a) | wrap_elements(full = b)) / (wrap_elements(full = c) | wrap_elements(full = d))
save_fig(fig, "fig1_pairs", 170, 150)
cat("fig1 done:", nA, "species\n")
