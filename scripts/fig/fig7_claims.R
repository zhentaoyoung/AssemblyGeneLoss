# Figure 7 (draft): status of published phenotype-linked loss / copy-number claims re-checked with new assemblies.
# Input: claims/claims_status.tsv (curated from docs/claims_list.md and results_v2.md). Output: fig7_claims.{pdf,png}
source("scripts/fig/fig_common.R")
d <- fread("claims/claims_status.tsv")   # all 15 claims tested (vision-gene claim checked 2026-12-02 after the full texts were obtained)
# short one-line notes for the figure (full evidence in Table S3a) and wrapped row labels (layout fix 2026-12-03)
wrap <- function(x, w) vapply(x, function(z) paste(strwrap(z, w), collapse = "
"), "")
d[, ev := wrap(paste0(species, ": ", figure_note), 62)]
d[, lab := wrap(paste0(study, ": ", claim), 48)]
d[, row := factor(lab, levels = rev(lab))]
d[, status := factor(status, levels = c("Holds", "Holds (6 genes)", "Holds (16 of 19 genes)", "Holds (cetaceans)", "Holds (caveat)", "Method-dependent", "Not supported"))]
cols <- c("Holds" = OI[["green"]], "Holds (6 genes)" = OI[["green"]], "Holds (16 of 19 genes)" = OI[["green"]], "Holds (cetaceans)" = OI[["green"]], "Holds (caveat)" = OI[["green"]],
          "Method-dependent" = OI[["orange"]], "Not supported" = OI[["vermillion"]])
p <- ggplot(d, aes(x = 1, y = row)) + geom_tile(aes(fill = status), width = 0.95, height = 0.85) +
  geom_text(aes(label = status), size = 1.9, colour = "white", fontface = "bold") +
  geom_text(aes(x = 1.55, label = ev), hjust = 0, size = 1.9, colour = "grey20", lineheight = 0.9) +
  facet_grid(type ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(limits = c(0.5, 4.2), expand = c(0, 0)) + scale_fill_manual(values = cols, guide = "none") +
  labs(x = NULL, y = NULL) + theme_agl(7) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line = element_blank(), axis.text.y = element_text(size = 5.5, lineheight = 0.9))
save_fig(p, "fig7_claims", 170, 140)
cat("fig7 (claims) done:", nrow(d), "claims\n")
