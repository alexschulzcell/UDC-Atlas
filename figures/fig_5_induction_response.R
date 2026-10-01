# =============================================================================
# fig_5_induction_response.R -- Figure 5: the induction response (DRAFT, grid style)
# -----------------------------------------------------------------------------
# Reads result tables only. Style: skill usc-figure-style.
# Inputs  : <results>/05_dynamics/05_01_bridges.csv, 05_02_response_summary.csv,
#           05_02_response_classes.csv.gz, 05_02_gsea_hallmark.csv
# Outputs : <results>/figures/fig_5_induction_response.{pdf,png}
# Panels  : A  bridge cells between conditions (trajectory applicability), per donor
#           B  induction-responsive genes by class; % consistent in 4/4 donors
#           C  log2FC chondro vs. undiff against osteo vs. undiff
#           D  Hallmark gene sets (padj < 0.01 in >= 1 contrast); dot: padj < 0.05
# Moved   : fate correspondence -> Fig 6; induction progress -> Fig S5 (plan 2026-09-24)
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(patchwork))

res     <- file.path(paths$results, "05_dynamics")
fig_dir <- out_dir("results", "figures")
cfg     <- yaml::read_yaml(here::here("config", "state_names.yaml"))
LAB_FATE <- sub(" \\(.*\\)$", "", vapply(cfg$fates, `[[`, "", "label"))
pd <- params$dynamics

# ---- a: bridges -------------------------------------------------------------------------

br <- utils::read.csv(file.path(res, "05_01_bridges.csv"))
PAIR_LAB <- c("undiff-chondro" = "U–C", "undiff-osteo" = "U–O", "chondro-osteo" = "C–O")
br$pair  <- factor(PAIR_LAB[br$pair], levels = PAIR_LAB)
br$space <- factor(br$space, levels = c("harmony", "pca"), labels = c("Harmony", "Uncorrected PCA"))
thr <- data.frame(y = 100 * c(pd$verdict_weak, pd$verdict_shared),
                  lab = c("1 %: separate islands below", "5 %: shared neighbourhoods above"))
p_a <- ggplot(br, aes(pair, 100 * frac_bridge)) +
  geom_hline(data = thr, aes(yintercept = y), linetype = "22", linewidth = LW, colour = GREY) +
  # thresholds (1 %: separate islands below; 5 %: shared neighbourhoods above)
  # are named in the legend, not in the field
  geom_point(aes(colour = donor, shape = space), size = 1.4, stroke = 0.5,
             position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = PAL_DONOR, name = NULL) +
  scale_shape_manual(values = c(Harmony = 16, "Uncorrected PCA" = 1), name = NULL) +
  scale_y_continuous(expand = expansion(c(0, 0.05))) +
  coord_cartesian(ylim = c(0, 14), clip = "off") +
  labs(x = NULL, y = "Bridge cells (%)") +
  guides(colour = guide_legend(order = 1, nrow = 1), shape = guide_legend(order = 2, nrow = 1)) +
  theme_grid() + theme(legend.position = "bottom", legend.box = "vertical",
                       legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0))

# ---- b: response classes -------------------------------------------------------------------

CLASS_ORDER <- c("shared up", "chondro-specific up", "osteo-specific up",
                 "shared down", "chondro-specific down", "osteo-specific down", "opposite")
PAL_CLASS <- c("shared up" = "#4D4D4D", "chondro-specific up" = PAL_CONDITION[["chondro"]],
               "osteo-specific up" = PAL_CONDITION[["osteo"]], "shared down" = "#9A9A9A",
               "chondro-specific down" = "#86C5C5", "osteo-specific down" = "#F0BD89",
               "opposite" = "#B83280")
sm <- utils::read.csv(file.path(res, "05_02_response_summary.csv"))
sm <- sm[sm$class != "not responsive", ]
sm$class <- factor(sm$class, levels = rev(CLASS_ORDER))
sentence <- function(x) sub("^(.)", "\\U\\1", x, perl = TRUE)
p_b <- ggplot(sm, aes(Freq, class)) +
  geom_col(aes(fill = class), width = 0.7) +
  geom_text(aes(label = sprintf("%s · %.0f %%", fmt_n(Freq), 100 * consistent_4_of_4)),
            hjust = -0.08, size = gs(T_S), family = FONT) +
  scale_fill_manual(values = PAL_CLASS, guide = "none") +
  scale_x_continuous(expand = expansion(c(0, 0.75)), breaks = c(0, 400, 800)) +
  scale_y_discrete(labels = sentence) +
  labs(x = "Genes (n · % same direction in 4/4 donors)", y = NULL) +
  theme_grid()

# ---- c: logFC scatter ------------------------------------------------------------------------

cl <- data.table::fread(file.path(res, "05_02_response_classes.csv.gz"), data.table = FALSE)
cl$class_plot <- ifelse(cl$class == "not responsive", NA, cl$class)
lab_genes <- c("POSTN", "ITGA11", "BGN", "ZBTB16", "SFRP2", "CDH16", "GPX3", "MMP1", "HAPLN1", "NUPR1")
lab_c <- cl[cl$gene %in% lab_genes, ]
p_c <- ggplot(cl, aes(logFC_chondro, logFC_osteo)) +
  geom_hline(yintercept = 0, linewidth = LW, colour = GREY) +
  geom_vline(xintercept = 0, linewidth = LW, colour = GREY) +
  raster(geom_point(data = cl[is.na(cl$class_plot), ], colour = "#DADADA", size = 0.2, stroke = 0)) +
  raster(geom_point(data = cl[!is.na(cl$class_plot), ], aes(colour = class_plot), size = 0.35,
                    stroke = 0)) +
  ggrepel::geom_text_repel(data = lab_c, aes(label = gene), size = gs(T_S), family = FONT,
                           fontface = "italic", segment.size = LW, min.segment.length = 0,
                           box.padding = 0.3, bg.colour = "white", bg.r = 0.15, seed = 5) +
  scale_colour_manual(values = PAL_CLASS, guide = "none") +
  coord_equal(xlim = c(-8, 9), ylim = c(-8, 9), clip = "off") +
  labs(x = expression("Chondro. vs. undiff. (log"[2]*"FC)"),
       y = expression("Osteo. vs. undiff. (log"[2]*"FC)")) +
  theme_grid()

# ---- d: hallmarks -----------------------------------------------------------------------------

gs_tab <- utils::read.csv(file.path(res, "05_02_gsea_hallmark.csv"))
keep <- unique(gs_tab$pathway[gs_tab$padj < 0.01])
gs_tab <- gs_tab[gs_tab$pathway %in% keep, ]
hm <- sub("^HALLMARK_", "", gs_tab$pathway)
gs_tab$pathway_lab <- ifelse(hm %in% names(LABELS$hallmarks), lab_of(hm, "hallmarks"),
                             sentence(tolower(gsub("_", " ", hm))))
ord <- gs_tab[gs_tab$contrast == "chondro_vs_undiff", ]
gs_tab$pathway_lab <- factor(gs_tab$pathway_lab, levels = rev(ord$pathway_lab[order(ord$NES)]))
CON_LAB <- c(chondro_vs_undiff = "Chondro. vs. undiff.", osteo_vs_undiff = "Osteo. vs. undiff.",
             osteo_vs_chondro = "Osteo. vs. chondro.")
gs_tab$contrast <- factor(CON_LAB[gs_tab$contrast], levels = CON_LAB)
gs_tab$pathway_lab <- factor(gs_tab$pathway_lab, levels = rev(levels(gs_tab$pathway_lab)))
gs_tab$sig <- ifelse(gs_tab$padj < 0.05, "•", "")
gs_tab$dark <- dark_div(gs_tab$NES, 3)
p_d <- tile_matrix(gs_tab, "pathway_lab", "contrast", "NES", label = "sig", dark = "dark") +
  scale_fill_div("NES", 3)

# ---- sheet ------------------------------------------------------------------------------------------
row1 <- cards_row(card(p_a, "Bridges between conditions", "A"), card(p_b, "Responsive genes", "B"),
                  card(p_c, "Shared vs. medium-specific", "C"), widths = c(0.95, 1.1, 0.95))
row2 <- card(p_d, "Hallmark gene sets", "D")
sheet <- header("Response to induction") / row1 / plot_spacer() / row2 +
  plot_layout(heights = c(0.05, 0.9, 0.02, 0.6))
save_pub(sheet, fig_dir, "fig_5_induction_response", width = W2, height = 140)
