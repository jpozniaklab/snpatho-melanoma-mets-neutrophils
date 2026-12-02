#!/usr/bin/env Rscript
# Env: Renv_snpatho (R 4.4.3; ggplot2 4.0.2, patchwork 1.3.2)
# Violin panels of Fig. 7 (G, H) and Supp. Fig. 7 (K-P): one score or gene per panel, by organ, in
# the 233 clean neutrophils (Brain 40 / Liver 157 / Lung 36).
#   G  NeuMap Immature-like            score_NeuMap_Immature          (Fig. 7G)
#   H  S100A9                          expr_S100A9                    (Fig. 7H)
#   K  NeuMap IFN-gamma response-like  score_NeuMap_IFN_response      (Supp. Fig. 7K)
#   L  NeuMap IS-I-like                score_NeuMap_Immunosuppression_I
#   M  NeuMap Pre-Neu-like             score_NeuMap_PreNeu
#   N  NeuMap Immuno silent-like       score_NeuMap_Immuno_silent
#   O  NeuMap APC-ISII-like            score_NeuMap_APC_IS_II
#   P  S100A8                          expr_S100A8
# Test: pairwise Wilcoxon rank-sum (R wilcox.test defaults) between the organs, BH-adjusted over the
# 3 pairs (pairwise.wilcox.test). Brackets show Brain-Liver and Liver-Lung, as in the paper.
#
# Input:  results/tables/s4_1_neutrophil_scores_233.csv (step 4)
# Output: results/figures/s6_2_panel_<id>_<name>.pdf   one per panel
#         results/figures/s6_2_fig7_G_H.pdf, s6_2_suppfig7_K_to_P.pdf
#         results/tables/s6_2_violin_pvalues.csv       raw + BH p, all 3 pairs, every panel
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

# Import constants/configuration
.f   <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
ROOT <- if (length(.f)) normalizePath(file.path(dirname(.f), "..")) else getwd()
source(file.path(ROOT, "config.R"))

ORGANS <- c("Brain", "Liver", "Lung")
# Helvetica-like font (Nimbus Sans is the free Helvetica clone); falls back to the default sans
FONT <- if (requireNamespace("systemfonts", quietly = TRUE) &&
            "Nimbus Sans" %in% systemfonts::system_fonts()$family) "Nimbus Sans" else "sans"
# colours sampled from the paper figure (fill = violin, pt = points)
FILL <- c(Brain = "#7EAEC4", Liver = "#EABA96", Lung = "#AF91A5")
PT   <- c(Brain = "#4E728A", Liver = "#AE7242", Lung = "#7D5F78")

# panel, column, title, y-axis limits and break step (as in the paper)
PANELS <- list(
  list(id = "G", col = "score_NeuMap_Immature",            title = "Neumap\nImmature-like",           lim = c(-0.6, 1.4), by = 0.4),
  list(id = "H", col = "expr_S100A9",                      title = "S100A9",                          lim = c(0, 15),     by = 5),
  list(id = "K", col = "score_NeuMap_IFN_response",        title = "Neumap\nIFNγ response-like", lim = c(-0.6, 2.2), by = 0.4),
  list(id = "L", col = "score_NeuMap_Immunosuppression_I", title = "Neumap\nIS-I-like",               lim = c(-0.6, 1.8), by = 0.4),
  list(id = "M", col = "score_NeuMap_PreNeu",              title = "Neumap\nPre-Neu-like",            lim = c(-0.6, 1.4), by = 0.4),
  list(id = "N", col = "score_NeuMap_Immuno_silent",       title = "Neumap\nImmuno silent-like",      lim = c(-0.6, 2.6), by = 0.4),
  list(id = "O", col = "score_NeuMap_APC_IS_II",           title = "Neumap\nAPC-ISII-like",           lim = c(-0.6, 0.6), by = 0.2),
  list(id = "P", col = "expr_S100A8",                      title = "S100A8",                          lim = c(0, 15),     by = 5)
)
names(PANELS) <- sapply(PANELS, `[[`, "id")

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 1. Data and p-values

cell <- read.csv(file.path(RESULTS, "tables/s4_1_neutrophil_scores_233.csv"), check.names = FALSE)
cell$organ <- factor(cell$organ, levels = ORGANS)
stopifnot(nrow(cell) == 233, identical(as.integer(table(cell$organ)), c(40L, 157L, 36L)))

fmt_p <- function(p) ifelse(p < 1e-4, "<0.0001", sprintf("%.4f", p))
pairs <- list(c("Brain", "Liver"), c("Liver", "Lung"), c("Brain", "Lung"))
get_p <- function(col, adjust) {
  m <- suppressWarnings(pairwise.wilcox.test(cell[[col]], cell$organ, p.adjust.method = adjust))$p.value
  sapply(pairs, function(pr) m[pr[2], pr[1]])
}
ptab <- do.call(rbind, lapply(PANELS, function(pn) {
  data.frame(panel = pn$id, variable = pn$col,
             group1 = sapply(pairs, `[`, 1), group2 = sapply(pairs, `[`, 2),
             n1 = sapply(pairs, function(pr) sum(cell$organ == pr[1])),
             n2 = sapply(pairs, function(pr) sum(cell$organ == pr[2])),
             p_raw = get_p(pn$col, "none"), p_BH = get_p(pn$col, "BH"))
}))
ptab$p_BH_label <- fmt_p(ptab$p_BH)
rownames(ptab) <- NULL
write.csv(ptab, file.path(RESULTS, "tables/s6_2_violin_pvalues.csv"), row.names = FALSE)
print(ptab[, c("panel", "group1", "group2", "p_raw", "p_BH_label")], row.names = FALSE)

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 2. One violin panel

make_panel <- function(pn) {
  d <- data.frame(organ = cell$organ, value = cell[[pn$col]])
  # two brackets as in the paper: Brain-Liver and Liver-Lung, side by side with a gap at Liver
  br <- subset(ptab, panel == pn$id & !(group1 == "Brain" & group2 == "Lung"))
  br$x    <- ifelse(br$group1 == "Brain", 0.8, 2.05)
  br$xend <- ifelse(br$group1 == "Brain", 1.95, 3.2)
  br$y    <- pn$lim[2] - 0.09 * diff(pn$lim)
  ggplot(d, aes(organ, value)) +
    geom_violin(aes(fill = organ), colour = NA, trim = FALSE, scale = "width", width = 0.85) +
    # jittered points; the seed is fixed per panel, so the figure is the same whatever the save order
    geom_point(aes(colour = organ), position = position_jitter(width = 0.1, height = 0, seed = 42),
               size = 0.9, alpha = 0.6) +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", alpha = 0.4,
                 colour = "black", linewidth = 0.5) +
    geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
                 linewidth = 0.5) +
    geom_text(data = br, aes(x = (x + xend) / 2, y = y, label = p_BH_label), inherit.aes = FALSE,
              vjust = -0.5, size = 3.6, family = FONT) +
    scale_fill_manual(values = FILL) +
    scale_colour_manual(values = PT) +
    # breaks as in the paper; coord_cartesian (not scale limits) only clips the view, all cells stay in the data
    scale_y_continuous(breaks = seq(pn$lim[1], pn$lim[2], by = pn$by),
                       labels = function(x) if (pn$by >= 1) sprintf("%g", round(x)) else sprintf("%.1f", round(x, 1))) +
    coord_cartesian(ylim = pn$lim) +
    labs(title = pn$title, x = "Organ", y = "Expression") +
    theme_classic(base_size = 12, base_family = FONT) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, size = 13),
          axis.text = element_text(colour = "black", size = 11),
          axis.title = element_text(size = 14))
}

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# 3. Output

plots <- lapply(PANELS, make_panel)
for (pn in PANELS) {
  short <- sub("^(score_NeuMap_|expr_)", "", pn$col)
  ggsave(file.path(RESULTS, sprintf("figures/s6_2_panel_%s_%s.pdf", pn$id, short)),
         plots[[pn$id]], width = 2.6, height = 3.0, device = cairo_pdf)
}
ggsave(file.path(RESULTS, "figures/s6_2_fig7_G_H.pdf"),
       wrap_plots(plots[c("G", "H")], nrow = 1), width = 5.2, height = 3.1, device = cairo_pdf)
ggsave(file.path(RESULTS, "figures/s6_2_suppfig7_K_to_P.pdf"),
       wrap_plots(plots[c("K", "L", "M", "N", "O", "P")], nrow = 2), width = 7.8, height = 6.2, device = cairo_pdf)
cat("Wrote", length(PANELS), "panels + 2 combined figures to", file.path(RESULTS, "figures"), "\n")
