# =============================================================================
# fig_s4_patient_projection.R -- Additional file 2, Fig. S4 of the short report
# -----------------------------------------------------------------------------
# Purpose : Details of the COL2A1 patient projection behind Fig. 4.
#           (a) Patient cells (all four samples, incl. +IGF1) on the healthy
#               chondrogenic-medium reference; off-atlas cells marked.
#           (b) Calibration: off-atlas share of each healthy donor projected
#               with that donor left out vs the patient samples.
#           (c) Full state composition (transferred labels for everyone, so
#               healthy and patient cells are labelled the same way).
#           Reads tables only.
# Inputs  : <results>/07_col2a1_igf1/07_01_reference_umap.csv.gz
#           <results>/07_col2a1_igf1/07_02_patient_off_atlas_cells.csv.gz
#           <results>/07_col2a1_igf1/07_02_off_atlas_summary.csv
#           <results>/07_col2a1_igf1/07_04_fate_composition.csv
#           config/state_names.yaml (names, colours, order)
# Outputs : <results>/figures/fig_s4_patient_projection.{pdf,png,tif}
# Feeds   : Fig S4a-c
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("figures", "helpers", "layout_scrt.R"))
fig_dir <- out_dir("results", "figures")

res <- file.path(paths$results, "07_col2a1_igf1")
DON <- paste0("D", 1:4)
SAMP <- c("P1-chondro", "P1-chondro-IGF1", "P2-chondro", "P2-chondro-IGF1")
SAMP_LAB <- c(`P1-chondro` = "P1", `P1-chondro-IGF1` = "P1 +IGF1", `P2-chondro` = "P2", `P2-chondro-IGF1` = "P2 +IGF1")
cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
SHORT <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
COL   <- vapply(cfg$fates, `[[`, "", "colour")
PAT_INK <- "#2E2E2E"; OFF <- "#CB6741"; REF <- "#E3E3E0"

# ---- a: patient cells on the reference -------------------------------------------------------------
ref <- data.table::fread(file.path(res, "07_01_reference_umap.csv.gz"), data.table = FALSE)
pc  <- data.table::fread(file.path(res, "07_02_patient_off_atlas_cells.csv.gz"), data.table = FALSE)
pc  <- pc[pc$depth_ok, ]                                   # same cells as the off-atlas summary (b)
lim <- square_limits(c(ref$umap_1, pc$ref_umap_1), c(ref$umap_2, pc$ref_umap_2))
umap_s <- function(s) {
  x <- pc[pc$sample == s, ]; x <- x[order(x$off_atlas), ]
  x$cls <- factor(ifelse(x$off_atlas, "off", "on"), levels = c("on", "off"))
  ggplot() +
    ggrastr::geom_point_rast(data = ref, aes(umap_1, umap_2), colour = REF, size = 0.06, raster.dpi = 600) +
    ggrastr::geom_point_rast(data = x, aes(ref_umap_1, ref_umap_2, colour = cls), size = 0.08, raster.dpi = 600) +
    annotate("text", x = mean(lim$x), y = lim$y[2] + 0.03 * diff(lim$y),
             label = sprintf('bold("%s")~~"%s cells"', SAMP_LAB[s], fmt_n(nrow(x))), parse = TRUE, vjust = 0,
             size = gs(T_S), family = FONT) +
    scale_colour_manual(values = c(on = PAT_INK, off = OFF), labels = c(on = "Patient cell, on atlas",
                        off = "Patient cell, off atlas"), name = NULL, drop = FALSE) +
    coord_equal(xlim = lim$x, ylim = lim$y, expand = FALSE, clip = "off") + theme_void() +
    guides(colour = guide_legend(override.aes = list(size = 1.6))) +
    theme(plot.margin = margin(11, 3, 2, 3), legend.text = element_text(size = T_S, family = FONT),
          panel.border = element_rect(colour = CELL_GRID, fill = NA, linewidth = 0.3))
}
UM <- 32
pA <- wrap_plots(lapply(SAMP, function(s) fix_panel(umap_s(s), UM)), nrow = 1, guides = "collect") &
  theme(legend.position = "bottom", legend.key.size = unit(2.4, "mm"), legend.margin = margin(0, 0, 0, 0))

# ---- b: off-atlas calibration ----------------------------------------------------------------------
oa <- utils::read.csv(file.path(res, "07_02_off_atlas_summary.csv"))
oa$lab <- ifelse(oa$kind == "patient", SAMP_LAB[oa$unit], paste(oa$unit, "(left out)"))
oa$y <- -match(oa$unit, c(DON, SAMP)) - ifelse(oa$kind == "patient", 0.6, 0)
oa$pct <- 100 * oa$frac_off_atlas
hr <- range(oa$pct[oa$kind == "healthy_loo"])
pB <- ggplot(oa) +
  annotate("rect", xmin = hr[1], xmax = hr[2], ymin = -Inf, ymax = Inf, fill = "#DDE5E5") +
  geom_segment(aes(x = 0, xend = pct, y = y, yend = y), colour = CELL_GRID, linewidth = 0.6) +
  geom_point(aes(pct, y, fill = unit), shape = 21, colour = PAT_INK, size = 2, stroke = 0.4) +
  geom_text(aes(pct + 1, y, label = sprintf("%.0f", pct)), hjust = 0, size = gs(T_S), family = FONT) +
  scale_fill_manual(values = c(PAL_DONOR[DON], stats::setNames(rep(PAT_INK, 4), SAMP)), guide = "none") +
  scale_y_continuous(breaks = oa$y, labels = oa$lab, expand = c(0, 0.6)) +
  scale_x_continuous("Cells off atlas (%)", limits = c(0, 22), breaks = c(0, 10, 20), expand = c(0, 0)) +
  labs(y = NULL) + theme_grid() +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(1, 4, 1, 1))
pB <- fix_panel(pB, 28, 8 * TILE + 0.6 * TILE)

# ---- c: full state composition ---------------------------------------------------------------------
fc <- utils::read.csv(file.path(res, "07_04_fate_composition.csv"))
fc <- fc[fc$label_set == "transferred", ]
FAT <- names(SHORT)[names(SHORT) %in% unique(fc$fate)]
fc$col <- factor(SHORT[fc$fate], levels = SHORT[FAT])
fc$row <- factor(ifelse(fc$kind == "patient", SAMP_LAB[fc$unit], fc$unit), levels = c(DON, SAMP_LAB))
fc$yb <- factor(ifelse(fc$kind == "patient", "COL2A1", "Healthy"), levels = c("Healthy", "COL2A1"))
fc$pct <- 100 * fc$frac; fc$lab <- ifelse(fc$pct >= 10, sprintf("%d", round(fc$pct)), "")
fc$dark <- dark_seq(fc$pct)
pC <- tile_matrix(fc, "col", "row", "pct", label = "lab", dark = "dark", yblock = "yb", yblock_labels = "none",
                  x_vertical = TRUE, anchors = NULL)
xC <- unique(pC$data[, c(".x", ".xl")]); xC <- xC[order(xC$.x), ]
pC <- fix_tiles(pC + scale_x_continuous(breaks = xC$.x, labels = lab_expr(as.character(xC$.xl)), expand = c(0, 0)) +
                  scale_fill_seq("% of the\nsample's cells"))

# ---- sheet (mm) --------------------------------------------------------------------------------------
r1 <- card2(pA, "Patient cells on the healthy reference (chondrogenic medium)", "A")
wB <- 62
r2 <- row_mm(list(card2(pB, "Off-atlas cells: healthy vs patient", "B"),
                  card2(pC, "State composition (transferred labels)", "C")), c(wB, rest(wB)))
H <- c(HDR, 56, GUT, 80)
sheet <- sheet_mm(list(header2("Fig. S4  Projection of the COL2A1 patient cells onto the healthy atlas"), r1, plot_spacer(), r2), H)
save_pub(sheet, fig_dir, "fig_s4_patient_projection", width = W_SCRT, height = sum(H) + 2)
