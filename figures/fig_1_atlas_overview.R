# =============================================================================
# fig_1_atlas_overview.R -- Figure 1: the UDC atlas and its fates (DRAFT, grid style)
# -----------------------------------------------------------------------------
# Reads result tables only. Style: skill usc-figure-style (cards, square UMAPs).
# Inputs  : <results>/02_atlas/02_07_cell_fates.csv.gz
#           <results>/02_atlas/02_07_fate_composition.csv
#           <results>/02_atlas/02_08_fate_marker_expression.csv
#           config/state_names.yaml (fate labels, short labels, colours, order)
# Outputs : <results>/figures/fig_1_atlas_overview.{pdf,png}
# Panels  : A  study design
#           B  atlas UMAP (Harmony on donor, never across conditions) by condition
#           C  the same UMAP by donor
#           D  the same UMAP by fate (low-complexity cells in grey)
#           E  fate composition per condition and donor (low-complexity excluded)
#           F  fate markers: two curated markers per fate, % expressing and scaled mean
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(patchwork))

res     <- file.path(paths$results, "02_atlas")
fig_dir <- out_dir("results", "figures")
cfg     <- yaml::read_yaml(here::here("config", "state_names.yaml"))
FATES   <- names(cfg$fates)                                        # yaml order = row order
COL     <- vapply(cfg$fates, `[[`, "", "colour")
SHORT   <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
CLASS   <- vapply(cfg$fates, `[[`, "", "class")
COND_S  <- c(undiff = "Undiff.", chondro = "Chondro.", osteo = "Osteo.")

e <- data.table::fread(file.path(res, "02_07_cell_fates.csv.gz"), data.table = FALSE)
set.seed(params$seed); e <- e[sample(nrow(e)), ]
e$condition <- factor(e$condition, levels = names(PAL_CONDITION))
e$fate_plot <- ifelse(CLASS[e$fate] == "low_complexity", "low_complexity", e$fate)

# ---- A: study design ----------------------------------------------------------------------
donors <- data.frame(d = paste0("D", 1:4), meta = c("M, 34", "F, 30", "M, 52", "F, 34"),
                     y = c(3.3, 2.5, 1.7, 0.9))
conds <- data.frame(cond = names(PAL_CONDITION), y = c(3.0, 2.1, 1.2),
                    lab = c("Undifferentiated", "Chondrogenic\n14 days", "Osteogenic\n14 days"))
n_by <- table(e$condition)
p_design <- ggplot() +
  geom_point(data = donors, aes(0.35, y, colour = d), size = 4, show.legend = FALSE) +
  geom_text(data = donors, aes(0.35, y, label = d), size = gs(T_XS), colour = "white", family = FONT,
            fontface = "bold") +
  geom_text(data = donors, aes(0.62, y, label = meta), hjust = 0, size = gs(T_S), family = FONT) +
  annotate("text", x = 0.35, y = 3.95, label = "Healthy donors", size = gs(T_S), family = FONT,
           fontface = "bold", hjust = 0.2) +
  annotate("segment", x = 1.45, xend = 1.85, y = 2.1, yend = 2.1, linewidth = LW,
           arrow = arrow(length = unit(1, "mm"), type = "closed")) +
  geom_tile(data = conds, aes(2.8, y, fill = cond), width = 1.6, height = 0.72, colour = NA,
            alpha = 0.18, show.legend = FALSE) +
  geom_tile(data = conds, aes(2.02, y, fill = cond), width = 0.06, height = 0.72,
            show.legend = FALSE) +
  geom_text(data = conds, aes(2.12, y, label = lab), hjust = 0, size = gs(T_S), family = FONT,
            lineheight = 0.9) +
  geom_text(data = conds, aes(3.55, y, label = fmt_n(as.vector(n_by[cond]))), hjust = 1,
            size = gs(T_S), family = FONT, fontface = "bold") +
  annotate("text", x = 2.8, y = 3.95, label = "One library per condition", size = gs(T_S),
           family = FONT, fontface = "bold") +
  annotate("text", x = 1.85, y = 0.3, size = gs(T_XS), family = FONT, colour = INK,
           label = "GEM-X 3' v4 · on-chip multiplexing · cells after QC") +
  scale_colour_manual(values = PAL_DONOR) + scale_fill_manual(values = PAL_CONDITION) +
  coord_cartesian(xlim = c(0.05, 3.7), ylim = c(0.05, 4.2), expand = FALSE) + theme_void()

# ---- B-D: UMAP tiles ----------------------------------------------------------------------
p_cond <- umap_tile(e, "umap_harmony_1", "umap_harmony_2", "condition", PAL_CONDITION,
                    labels = COND_S)
p_don  <- umap_tile(e, "umap_harmony_1", "umap_harmony_2", "donor", PAL_DONOR[1:4])
fate_lv <- c(FATES[FATES %in% e$fate_plot & CLASS[FATES] != "low_complexity"], "low_complexity")
e$fate_plot <- factor(e$fate_plot, levels = fate_lv)
pal_fate <- c(COL[setdiff(fate_lv, "low_complexity")], low_complexity = "#DCDCDC")
p_fate <- umap_tile(e, "umap_harmony_1", "umap_harmony_2", "fate_plot", pal_fate,
                    labels = c(SHORT[setdiff(fate_lv, "low_complexity")], low_complexity = "Low-complexity"))

# ---- E: composition matrix ------------------------------------------------------------------
comp <- utils::read.csv(file.path(res, "02_07_fate_composition.csv"))
comp <- comp[comp$set == "primary_without_low_complexity", ]
keep <- names(which(tapply(comp$frac, comp$fate, max) >= 0.02))
rows_e <- FATES[FATES %in% keep]
comp <- comp[comp$fate %in% rows_e, ]
comp$row <- factor(SHORT[comp$fate], levels = SHORT[rows_e])
comp$cond <- factor(COND_S[comp$condition], levels = COND_S)
comp$pct <- 100 * comp$frac; comp$lab <- ifelse(comp$pct >= 10, round(comp$pct), "")
comp$dark <- dark_seq(comp$pct)
p_comp <- tile_matrix(comp, "donor", "row", "pct", label = "lab", dark = "dark", xblock = "cond",
                      anchors = setNames(COL[rows_e], SHORT[rows_e])) + scale_fill_seq()

# ---- F: marker dot plot (square cells, blocks per fate) -----------------------------------
mk <- utils::read.csv(file.path(res, "02_08_fate_marker_expression.csv"))
mk <- mk[mk$condition == "all", ]
rows_f <- FATES[FATES %in% mk$fate & CLASS[FATES] == "fate" &
                 lengths(lapply(cfg$fates, `[[`, "markers"))[FATES] > 0]
gdf <- do.call(rbind, lapply(rows_f, function(f)
  data.frame(gene = head(unlist(cfg$fates[[f]]$markers), 2), group = f)))
gdf <- gdf[!duplicated(gdf$gene) & gdf$gene %in% mk$gene, ]
gdf$x <- seq_len(nrow(gdf)) + 0.6 * (match(gdf$group, rows_f) - 1)
dp <- mk[mk$fate %in% rows_f & mk$gene %in% gdf$gene, ]
dp$z <- ave(dp$mean_expression, dp$gene, FUN = function(v) (v - mean(v)) / (stats::sd(v) + 1e-9))
dp$x <- gdf$x[match(dp$gene, gdf$gene)]
dp$row <- factor(SHORT[dp$fate], levels = SHORT[rows_f])
dp$gene <- factor(dp$gene, levels = gdf$gene)
dp$block <- factor(dp$group <- gdf$group[match(dp$gene, gdf$gene)], levels = rows_f)
p_dot <- tile_matrix(dp, "gene", "row", "z", xblock = "block", xblock_labels = FALSE, size = "pct_expressing",
                     max_size = 2.9, anchors = setNames(COL[rows_f], SHORT[rows_f]), italic_x = TRUE, gap = 0.6) +
  scale_fill_div("Scaled\nmean", 2)

# ---- sheet ------------------------------------------------------------------------------------
row1 <- cards_row(card(p_design, "Study design", "A"), card(p_cond, "Condition", "B"),
                  card(p_don, "Donor", "C"), widths = c(1.25, 1, 1))
row2 <- cards_row(card(p_fate, "Fates", "D"), card(p_comp, "Fate composition", "E"),
                  widths = c(1, 1.25))
row3 <- card(p_dot, "Fate markers", "F")
sheet <- header("The UDC atlas") / row1 / header("Fate catalogue") / row2 / plot_spacer() / row3 +
  plot_layout(heights = c(0.05, 0.6, 0.05, 0.78, 0.015, 0.72))
save_pub(sheet, fig_dir, "fig_1_atlas_overview", width = W2, height = 195)
