# Figure 5 (draft): copy number in old vs new assemblies.
# Inputs: DER/toga2_batch_table.tsv (06; multicopy columns), DER/copies/copies_compare.tsv (11),
#         DER/retro/retro_compare.tsv (18b, ortholog-only parent queries).
# Output: figures/<drafts>/fig5_copies.{pdf,png}
# A: per species, TOGA2 genes multicopy in old but single-copy in new vs the reverse (zero-copy cases excluded).
# B: targeted miniprot counts (human queries) of genes with published duplication claims, old vs new.
# C: retrocopy-like loci of ~190 parent genes per species by identity to the parent (minimap2), old vs new.
source("scripts/fig/fig_common.R")
b <- fread(file.path(DER, "toga2_batch_table.tsv"))
nmo <- b[multicopy_old_single_new > multicopy_new_single_old, .N]
a <- ggplot(b, aes(multicopy_new_single_old, multicopy_old_single_new)) +
  geom_abline(linetype = 2, colour = "grey60") + geom_point(size = 1, colour = OI[["purple"]], alpha = 0.8) +
  scale_x_log10(labels = comma0) + scale_y_log10(labels = comma0) +
  labs(x = "Genes multicopy only in contiguous assembly", y = "Genes multicopy only in fragmented assembly",
       subtitle = sprintf("%d of %d species above the diagonal", nmo, nrow(b))) + theme_agl(7)
cc <- fread(file.path(DER, "copies", "copies_compare.tsv"))[version %in% c("old", "new")]
sel <- rbind(cc[gene == "TP53" & species %in% c("Loxodonta africana", "Elephas maximus", "Myotis lucifugus"), .(species, gene, version, n = retro, kind = "retrocopies")],
             cc[gene %in% c("NOX5", "PRMT2") & species == "Megaptera novaeangliae", .(species, gene, version, n = full, kind = "full copies")],
             cc[gene == "TPM3" & species == "Megaptera novaeangliae", .(species, gene, version, n = retro, kind = "retrocopies")],
             cc[gene == "GTF2F1" & species == "Dugong dugon", .(species, gene, version, n = full, kind = "full copies")])
sel[, lab := paste0(species, " ", gene, "\n(", kind, ")")]
sel[, version := factor(version, levels = c("old", "new"))]
w <- dcast(sel, lab ~ version, value.var = "n")
bp <- ggplot(w, aes(y = lab)) + geom_segment(aes(x = old, xend = new, yend = lab), colour = "grey70") +
  geom_point(aes(x = old, colour = "Old"), size = 1.8) + geom_point(aes(x = new, colour = "New"), size = 1.8) +
  scale_colour_manual(values = c(Old = COL_OLD, New = COL_NEW), breaks = c("Old", "New"), labels = c("Original-study assembly", "Contiguous assembly")) +
  labs(x = "Copies (miniprot, human query)", y = NULL) + theme_agl(7) + theme(axis.text.y = element_text(size = 5.5))
r <- fread(file.path(DER, "retro", "retro_compare.tsv"))
r[, identity_bin := factor(sub(">=", "≥", sub("-", "–", identity_bin)), levels = c("≥98%", "95–98%", "80–95%"))]
r[, species := gsub("_", " ", species)]
cpl <- ggplot(r, aes(old_loci, new_loci, colour = identity_bin)) + geom_abline(linetype = 2, colour = "grey60") +
  geom_point(size = 1.5) + ggrepel::geom_text_repel(data = r[identity_bin == "≥98%"], aes(label = species), size = 2, show.legend = FALSE, seed = 1) +
  scale_x_log10(labels = comma0) + scale_y_log10(labels = comma0) +
  scale_colour_manual(values = c("≥98%" = OI[["vermillion"]], "95–98%" = OI[["orange"]], "80–95%" = OI[["grey"]])) +
  labs(x = "Retrocopy-like loci, original-study assembly", y = "Retrocopy-like loci, contiguous assembly",
       subtitle = "Identity to parent (ortholog-only parent queries)") + theme_agl(7)
# panel order follows the text: a = TOGA2 multicopy genes, b = retrocopies, c = targeted counts of claim genes
fig <- (wrap_elements(full = a + labs(tag = "a")) | wrap_elements(full = cpl + labs(tag = "b"))) / wrap_elements(full = bp + labs(tag = "c")) +
  plot_layout(heights = c(1.1, 0.8))
save_fig(fig, "fig5_copies", 170, 140)
cat("fig5 done:", nmo, "of", nrow(b), "species more multicopy in old\n")
