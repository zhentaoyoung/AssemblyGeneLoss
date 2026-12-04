# Figure 8 (draft): the reported TP53 duplication in the little brown bat.
# Inputs: DER/pilot/zoo_vs_hifi_locus.paf, DER/pilot/zoo_tp53_locus.fa (hpc/tp53_popdepth_map.sh step 1),
#         DER/pilot/tp53_popdepth/<run>.win2kb.tsv and DER/pilot/tp53_popdepth_summary.tsv (scripts/10).
# Output: figures/drafts/fig6_tp53.{pdf,png}
# A: DNA Zoo locus (HiC_scaffold_14:10.75-11.0 Mb) vs HiFi locus (SUPER__17:13.25-13.65 Mb): alignment blocks
#    (minimap2 asm10, blocks >= 2 kb), TP53 copies (TOGA2), assembly gaps (runs of N) in the DNA Zoo sequence.
# B: read-depth ratio (6-kb windows = mean of three 2-kb windows, MAPQ >= 20) along the HiFi locus for 4 individuals and 1 pooled sample.
# C: depth ratio over the 28-kb HiFi block matching the two-copy DNA Zoo block, with the 2.5-97.5% range of
#    flanking 28-kb blocks; dashed lines = expectation for a heterozygous (1.5) or homozygous (2) duplication.
source("scripts/fig/fig_common.R")
Z0 <- 10750000; H0 <- 13250000
paf <- fread(file.path(DER, "pilot", "zoo_vs_hifi_locus.paf"), header = FALSE)[V11 >= 2000]
paf[, `:=`(zs = Z0 + V3, ze = Z0 + V4, hs = H0 + V8, he = H0 + V9, id = .I)]
seq <- paste(readLines(file.path(DER, "pilot", "zoo_tp53_locus.fa"))[-1], collapse = "")
g <- gregexpr("N+", toupper(seq))[[1]]
gaps <- data.table(s = Z0 + as.integer(g) - 1, e = Z0 + as.integer(g) - 1 + attr(g, "match.length"))
tp53_zoo <- data.table(s = c(10851071, 10892459), e = c(10855688, 10897101))
tp53_hifi <- data.table(s = 13425826, e = 13430173)
# map both tracks onto a common 0-1 x axis per track (Mb within each locus)
yz <- 2; yh <- 1
poly <- rbindlist(lapply(seq_len(nrow(paf)), function(i) with(paf[i], data.table(
  id = i, x = c(zs - Z0, ze - Z0, he - H0, hs - H0) / 1e6, y = c(yz - 0.08, yz - 0.08, yh + 0.08, yh + 0.08)))))
a <- ggplot() +
  geom_polygon(data = poly, aes(x, y, group = id), fill = "grey85", colour = NA) +
  annotate("segment", x = 0, xend = 0.25, y = yz, yend = yz, linewidth = 2, colour = "grey50") +
  annotate("segment", x = 0, xend = 0.40, y = yh, yend = yh, linewidth = 2, colour = "grey50") +
  geom_rect(data = gaps, aes(xmin = (s - Z0) / 1e6, xmax = (e - Z0) / 1e6, ymin = yz - 0.07, ymax = yz + 0.07), fill = "white", colour = "black", linewidth = 0.15) +
  geom_rect(data = tp53_zoo, aes(xmin = (s - Z0) / 1e6, xmax = (e - Z0) / 1e6, ymin = yz + 0.09, ymax = yz + 0.2), fill = OI[["vermillion"]]) +
  geom_rect(data = tp53_hifi, aes(xmin = (s - H0) / 1e6, xmax = (e - H0) / 1e6, ymin = yh - 0.2, ymax = yh - 0.09), fill = OI[["vermillion"]]) +
  annotate("text", x = 0.41, y = yz, label = paste0("DNA Zoo (Myoluc2.0_HiC)\nHiC_scaffold_14 from 10.75 Mb\n", nrow(gaps), " gaps"), hjust = 0, size = 2.3) +
  annotate("text", x = 0.41, y = yh, label = "HiFi (mMyoLuc1)\nSUPER__17 from 13.25 Mb", hjust = 0, size = 2.3) +
  annotate("text", x = 0.10, y = yz + 0.3, label = "two TP53 copies", colour = OI[["vermillion"]], size = 2.3) +
  annotate("text", x = 0.176, y = yh - 0.3, label = "one TP53", colour = OI[["vermillion"]], size = 2.3) +
  scale_x_continuous(limits = c(0, 0.56), breaks = seq(0, 0.4, 0.1), labels = function(x) paste0("+", x * 1000, " kb")) +
  scale_y_continuous(limits = c(0.6, 2.4)) + labs(x = "Position within locus", y = NULL) +
  theme_agl(7) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())
fs <- list.files(file.path(DER, "pilot", "tp53_popdepth"), pattern = "win2kb.tsv$", full.names = TRUE)
w <- rbindlist(lapply(fs, fread, header = FALSE)); setnames(w, c("run", "start", "depth"))
base <- w[!(start >= 13350000 & start < 13550000), .(base = median(depth)), by = run]
w <- merge(w, base, by = "run")[, ratio := depth / base]
# panel B: 6-kb windows (mean of three 2-kb windows) to reduce noise at ~1x coverage
w6 <- w[, .(ratio = mean(ratio)), by = .(run, start = (start - 1) %/% 6000 * 6000 + 1)]
s <- fread(file.path(DER, "pilot", "tp53_popdepth_summary.tsv"))
lab <- setNames(paste0(s$run, ifelse(s$run == "SRR11515215", " (pool)", ""), ", ", sprintf("%.2f", s$baseline_depth), "×"), s$run)
b <- ggplot(w6[start >= 13380000 & start < 13500000], aes(start / 1e6, ratio, colour = run)) +
  annotate("rect", xmin = 13424673 / 1e6, xmax = 13452524 / 1e6, ymin = -Inf, ymax = Inf, fill = OI[["yellow"]], alpha = 0.35) +
  annotate("rect", xmin = tp53_hifi$s / 1e6, xmax = tp53_hifi$e / 1e6, ymin = -Inf, ymax = Inf, fill = OI[["vermillion"]], alpha = 0.3) +
  geom_line(linewidth = 0.4) + geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
  scale_colour_manual(values = unname(OI[c("blue", "green", "purple", "orange", "black")]), labels = lab) +
  labs(x = "SUPER__17 position (Mb, HiFi assembly)", y = "Read depth / flank median") +
  theme_agl(7) + guides(colour = guide_legend(ncol = 2))   # two columns so no entry is clipped at 170 mm
s[, run_lab := factor(lab[run], levels = lab[run])]
c <- ggplot(s, aes(run_lab, zoo_block_ratio)) +
  geom_linerange(aes(ymin = `flank28kb_ratio_2.5pct`, ymax = `flank28kb_ratio_97.5pct`), colour = "grey70", linewidth = 2) +
  geom_point(colour = OI[["vermillion"]], size = 2) +
  geom_hline(yintercept = c(1.5, 2), linetype = 2, colour = c(OI[["orange"]], OI[["black"]])) +
  annotate("text", x = 0.55, y = c(1.6, 2.1), label = c("heterozygous duplication", "homozygous duplication"), hjust = 0, size = 2.2) +
  labs(x = NULL, y = "Depth ratio over the 28-kb block") + coord_cartesian(ylim = c(0, 2.2)) +
  theme_agl(7) + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 5.5))
fig <- (a + labs(tag = "a")) / ((wrap_elements(full = b + labs(tag = "b"))) | wrap_elements(full = c + labs(tag = "c"))) +
  plot_layout(heights = c(0.8, 1))
save_fig(fig, "fig8_tp53", 170, 130)
cat("fig8 (TP53) done\n")
