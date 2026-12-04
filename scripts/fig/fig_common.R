# Shared plotting setup for all figure scripts (draft figures).
# Usage inside a figure script:  source(file.path(dirname(sys.frame(1)$ofile %||% "scripts/fig/x"), "fig_common.R"))
# or simply source("scripts/fig/fig_common.R") from the repository root.
suppressMessages({ library(ggplot2); library(patchwork); library(data.table); library(scales) })

DER <- Sys.getenv("AGL_DERIVED", "./data/derived_v2")   # v2 by default
RAW <- Sys.getenv("AGL_RAW", "./data/raw")
OUT <- Sys.getenv("AGL_FIGS", "figures/drafts_v2")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# Okabe-Ito colour-blind-safe palette
OI <- c(orange = "#E69F00", sky = "#56B4E9", green = "#009E73", yellow = "#F0E442",
        blue = "#0072B2", vermillion = "#D55E00", purple = "#CC79A7", grey = "#999999", black = "#000000")
COL_OLD <- OI[["vermillion"]]; COL_NEW <- OI[["blue"]]

theme_agl <- function(base = 8) {
  theme_classic(base_size = base) +
    theme(legend.position = "bottom", legend.box = "horizontal", legend.title = element_blank(),
          legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-4, 0, 0, 0),
          plot.tag = element_text(face = "bold", size = base + 2), strip.background = element_blank(),
          strip.text = element_text(face = "bold"), axis.title.y = element_text(margin = margin(r = 2)))
}
comma0 <- label_comma(accuracy = 1)
lab_bp <- function(x) ifelse(x >= 1e7, paste0(comma(x / 1e6, accuracy = 1), " Mb"), ifelse(x >= 1e6, paste0(comma(x / 1e6, accuracy = 0.1), " Mb"),
                             ifelse(x >= 1e3, paste0(comma(x / 1e3, accuracy = 1), " kb"), paste0(x, " bp"))))

save_fig <- function(p, name, w_mm = 170, h_mm = 120) {   # 170 mm = Genome Biology full-page width
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w_mm, height = h_mm, units = "mm", device = cairo_pdf)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w_mm, height = h_mm, units = "mm", dpi = 300)   # ~300 dpi at final size
  invisible(p)
}
