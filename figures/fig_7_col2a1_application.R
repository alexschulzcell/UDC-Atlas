# =============================================================================
# fig_7_col2a1_application.R -- Figure 7: COL2A1 patient cells on the atlas
#                               (DRAFT, grid style; descriptive)
# -----------------------------------------------------------------------------
# Reads result tables only. Style: skill usc-figure-style.
# Inputs  : <results>/07_col2a1_igf1/07_01_reference_umap.csv.gz
#           <results>/07_col2a1_igf1/07_02_patient_off_atlas_cells.csv.gz
#           <results>/07_col2a1_igf1/07_02_off_atlas_summary.csv
#           <results>/07_col2a1_igf1/07_04_fate_composition.csv, _patient_vs_healthy_range.csv
#           config/state_names.yaml
# Outputs : <results>/figures/fig_7_col2a1_application.{pdf,png}
# Panels  : A  design: projection (no integration) and leave-one-donor-out calibration
#           B  patient cells on the chondrogenic fate map (transferred fates)
#           C  fate composition: healthy donors (transferred labels, held out) vs.
#              patient samples; framed = above the healthy range, dashed = below
#           D  off-atlas share: healthy donors held out vs. patient samples
# Moved   : mapping score vs. intronic fraction -> Fig S6A (plan 2026-09-24, panel order)
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(patchwork))

res     <- file.path(paths$results, "07_col2a1_igf1")
fig_dir <- out_dir("results", "figures")
cfg     <- yaml::read_yaml(here::here("config", "state_names.yaml"))
COL     <- vapply(cfg$fates, `[[`, "", "colour")
SHORT   <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
SAMPLES <- c("P1-chondro", "P1-chondro-IGF1", "P2-chondro", "P2-chondro-IGF1")
LAB_SAMPLE <- setNames(lab_of(SAMPLES, "patient_samples"), SAMPLES)
PATIENT <- setNames(c("P1", "P1", "P2", "P2"), SAMPLES)

# ---- A: design ------------------------------------------------------------------------------
boxes <- data.frame(x = c(1, 1, 2.5, 2.5, 4, 4), y = c(2, 1, 2, 1, 2, 1),
                    lab = c("Healthy atlas\nD1-D4, chondro.", "COL2A1 cells\nP1, P2 ± IGF1",
                            "Leave-one-\ndonor-out", "Projection\n(no integration)",
                            "Off-atlas\nthreshold", "Compare with\nhealthy range"),
                    fill = c("atlas", "patient", "atlas", "patient", "atlas", "patient"))
arrows <- data.frame(x = c(1.62, 1.62, 3.12, 3.12, 1.62), xend = c(1.88, 1.88, 3.38, 3.38, 1.88),
                     y = c(2, 1, 2, 1, 1.76), yend = c(2, 1, 2, 1, 1.24))
p_a <- ggplot() +
  geom_tile(data = boxes, aes(x, y, fill = fill), width = 1.2, height = 0.42, colour = NA,
            show.legend = FALSE) +
  geom_text(data = boxes, aes(x, y, label = lab), size = gs(T_S), family = FONT, lineheight = 0.9) +
  geom_segment(data = arrows, aes(x = x, xend = xend, y = y, yend = yend), linewidth = LW,
               arrow = arrow(length = unit(1, "mm"), type = "closed")) +
  annotate("segment", x = 4, xend = 4, y = 1.76, yend = 1.24, linewidth = LW, linetype = "22",
           arrow = arrow(length = unit(1, "mm"), type = "closed")) +
  scale_fill_manual(values = c(atlas = "#E5F0F0", patient = "#EFE9E4")) +
  coord_fixed(ratio = 1, xlim = c(0.35, 4.65), ylim = c(0.6, 2.4), expand = FALSE) + theme_void()

# ---- B: patient cells on the chondrogenic fate map (2 x 2) ------------------------------------
ref <- data.table::fread(file.path(res, "07_01_reference_umap.csv.gz"), data.table = FALSE)
pat <- data.table::fread(file.path(res, "07_02_patient_off_atlas_cells.csv.gz"), data.table = FALSE)
pat <- pat[pat$depth_ok, ]
set.seed(params$seed); pat <- pat[sample(nrow(pat)), ]
pat$panel <- factor(LAB_SAMPLE[pat$sample], levels = LAB_SAMPLE)
fates_b <- intersect(names(cfg$fates), unique(pat$fate))
pat$fate <- factor(pat$fate, levels = fates_b)
lim <- square_limits(ref$umap_1, ref$umap_2)
p_b <- ggplot() +
  raster(geom_point(data = ref, aes(umap_1, umap_2), colour = "#E6E6E6", size = 0.1, stroke = 0)) +
  raster(geom_point(data = pat, aes(ref_umap_1, ref_umap_2, colour = fate), size = 0.25, stroke = 0)) +
  scale_colour_manual(values = COL[fates_b], labels = SHORT[fates_b], name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.6))) +
  facet_wrap(~ panel, nrow = 2) +
  coord_equal(xlim = lim$x, ylim = lim$y, expand = FALSE) + theme_tile() +
  theme(strip.text = element_text(size = T_S, hjust = 0.5, margin = margin(b = 1)),
        panel.border = element_rect(colour = CELL_GRID, fill = NA, linewidth = 0.3),
        panel.spacing = unit(1, "mm"), legend.position = "right")

# ---- C: composition matrix, healthy vs patients ---------------------------------------------------
comp <- utils::read.csv(file.path(res, "07_04_fate_composition.csv"))
comp <- comp[comp$label_set == "transferred", ]
rows_c <- intersect(names(cfg$fates), names(which(tapply(comp$frac, comp$fate, max) >= 0.02)))
comp <- comp[comp$fate %in% rows_c, ]
comp$col <- ifelse(comp$kind == "healthy", comp$unit, LAB_SAMPLE[comp$unit])
comp$col <- factor(comp$col, levels = c(sort(unique(comp$unit[comp$kind == "healthy"])), LAB_SAMPLE))
comp$grp <- factor(ifelse(comp$kind == "healthy", "Healthy (held out)", "COL2A1"),
                   levels = c("Healthy (held out)", "COL2A1"))
comp$row <- factor(SHORT[comp$fate], levels = SHORT[rows_c])
pos <- utils::read.csv(file.path(res, "07_04_patient_vs_healthy_range.csv"))
comp$position <- pos$position[match(paste(comp$unit, comp$fate), paste(pos$unit, pos$fate))]
comp$position[comp$kind == "healthy"] <- NA
comp$pct <- 100 * comp$frac
comp$lab <- ifelse(comp$pct >= 10, round(comp$pct), "")
comp$dark <- dark_seq(comp$pct)
comp$frame <- c(above = "solid", below = "dashed", within = NA)[comp$position]
p_c <- tile_matrix(comp, "col", "row", "pct", label = "lab", dark = "dark", xblock = "grp",
                   frame = "frame", anchors = setNames(COL[rows_c], SHORT[rows_c])) +
  scale_fill_seq()

# ---- D: off-atlas share -------------------------------------------------------------------------
oa <- utils::read.csv(file.path(res, "07_02_off_atlas_summary.csv"))
oa$lab <- ifelse(oa$kind == "healthy_loo", oa$unit, LAB_SAMPLE[oa$unit])
oa$lab <- factor(oa$lab, levels = c(sort(oa$unit[oa$kind == "healthy_loo"]), LAB_SAMPLE))
oa$grp <- factor(ifelse(oa$kind == "healthy_loo", "Healthy (held out)", "COL2A1"),
                 levels = c("Healthy (held out)", "COL2A1"))
oa$fill <- ifelse(oa$kind == "healthy_loo", oa$unit, PATIENT[oa$unit])
hmax <- max(oa$frac_off_atlas[oa$kind == "healthy_loo"])
p_d <- ggplot(oa, aes(lab, 100 * frac_off_atlas, fill = fill)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 100 * hmax, linetype = "22", linewidth = LW, colour = GREY) +
  scale_fill_manual(values = PAL_DONOR, guide = "none") +
  scale_y_continuous(expand = expansion(c(0, 0.05))) +
  facet_grid(~ grp, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Off-atlas cells (%)") + theme_grid() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.spacing = unit(3, "mm"),
        strip.text = element_text(size = T_S, margin = margin(b = 2)))

# ---- sheet ----------------------------------------------------------------------------------------
row1 <- cards_row(card(p_a, "Design", "A"), card(p_b, "COL2A1 cells on the chondrogenic fate map", "B"),
                  widths = c(0.85, 1.15))
row2 <- cards_row(card(p_c, "Fate composition vs. healthy range", "C"),
                  card(p_d, "Cells outside the healthy atlas", "D"), widths = c(1.3, 0.7))
sheet <- header("Application: COL2A1 patient cells") / row1 / plot_spacer() / row2 +
  plot_layout(heights = c(0.05, 0.78, 0.015, 0.8))
save_pub(sheet, fig_dir, "fig_7_col2a1_application", width = W2, height = 165)
