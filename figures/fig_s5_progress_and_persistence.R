# =============================================================================
# fig_s5_progress_and_persistence.R -- Figure S5: induction progress and persistence
#                                      of donor deviations (DRAFT, grid style)
# -----------------------------------------------------------------------------
# Reads result tables only. Style: skill usc-figure-style. Supports Fig 5A (no
# continuum between undifferentiated and induced cells) and Fig 6B (donor
# deviations persist across conditions).
# Inputs  : <results>/05_dynamics/05_04_cell_progress.csv.gz, 05_04_progress_by_donor.csv,
#           05_04_progress_by_fate.csv
#           <results>/06_donor_variation/06_01_deviation_persistence.csv
#           config/state_names.yaml
# Outputs : <results>/figures/fig_s5_progress_and_persistence.{pdf,png}
# Panels  : A  position of each cell on the axis undiff. centroid (0) -> induced
#              centroid (1), per donor; grey band = intermediate positions; numbers:
#              % of the donor's cells in the band (depth-controlled)
#           B  median position per fate and donor on the same axes; framed = median
#              in the intermediate band; fate-donor units with < 20 cells not shown
#           C  correlation of donor deviations between conditions: same vs. other donor,
#              per gene set (incl. HVGs without on/off genes)
# Replaces: the former one-panel supplements "induction progress" and "donor
#           persistence" (merged 2026-09-24)
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(patchwork))

dyn     <- file.path(paths$results, "05_dynamics")
don     <- file.path(paths$results, "06_donor_variation")
fig_dir <- out_dir("results", "figures")
pd      <- params$dynamics
cfg     <- yaml::read_yaml(here::here("config", "state_names.yaml"))
COL     <- vapply(cfg$fates, `[[`, "", "colour")
SHORT   <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
CLASS   <- vapply(cfg$fates, `[[`, "", "class")
COND_S  <- unlist(LABELS$conditions$short)
AXIS_LAB <- c(chondro = "Undiff. → chondro. axis", osteo = "Undiff. → osteo. axis")
band    <- pd$progress$intermediate_band
MIN_N   <- 20

# ---- A: induction progress per donor --------------------------------------------------------
pr <- data.table::fread(file.path(dyn, "05_04_cell_progress.csv.gz"), data.table = FALSE)
pr <- pr[pr$depth_ok, ]
pr$condition <- factor(pr$condition, levels = names(PAL_CONDITION))
pr$axis_lab <- factor(AXIS_LAB[pr$axis], levels = AXIS_LAB)
pr$donor <- factor(pr$donor, levels = rev(sort(unique(pr$donor))))
pb <- utils::read.csv(file.path(dyn, "05_04_progress_by_donor.csv"))
pb$axis_lab <- factor(AXIS_LAB[pb$axis], levels = AXIS_LAB)
pb$donor <- factor(pb$donor, levels = levels(pr$donor))
p_a <- ggplot(pr, aes(progress, donor)) +
  annotate("rect", xmin = band[1], xmax = band[2], ymin = -Inf, ymax = Inf, fill = "#EFEFEF") +
  ggridges::geom_density_ridges(aes(fill = condition, group = interaction(donor, condition)),
                                scale = 0.9, rel_min_height = 0.005, linewidth = LW,
                                colour = INK, alpha = 0.85, bandwidth = 0.04) +
  geom_text(data = pb, aes(x = 1.75, y = donor, label = sprintf("%.0f %%", 100 * frac_all_intermediate)),
            size = gs(T_S), family = FONT, hjust = 1, vjust = -0.6, colour = INK) +
  scale_fill_manual(values = PAL_CONDITION, labels = unlist(LABELS$conditions$long), name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1, 1.5)) +
  coord_cartesian(xlim = c(-0.6, 1.8)) +
  facet_wrap(~ axis_lab, nrow = 1) +
  labs(x = "Induction progress (0 = undiff. centroid, 1 = induced centroid)", y = NULL) +
  theme_grid() + theme(legend.position = "bottom", panel.spacing = unit(4, "mm"))

# ---- B: median progress per fate and donor ---------------------------------------------------
pf <- utils::read.csv(file.path(dyn, "05_04_progress_by_fate.csv"))
pf <- pf[pf$progress.n >= MIN_N & pf$fate %in% names(cfg$fates) & CLASS[pf$fate] == "fate", ]
pf$block <- factor(COND_S[pf$condition], levels = COND_S)
fates_b <- intersect(names(cfg$fates), unique(pf$fate))
pf$row <- factor(SHORT[pf$fate], levels = unique(SHORT[fates_b]))
pf$axis_lab <- factor(c(chondro = "Chondro. axis", osteo = "Osteo. axis")[pf$axis],
                      levels = c("Chondro. axis", "Osteo. axis"))
pf$donor <- factor(pf$donor, levels = sort(unique(pf$donor)))
pf$lab <- fmt_signed(pf$progress.median, 1)
pf$dark <- dark_seq(pf$progress.median, c(0, 1))
pf$frame <- ifelse(pf$progress.median >= band[1] & pf$progress.median <= band[2], "solid", NA)
p_b <- tile_matrix(pf, "donor", "row", "progress.median", label = "lab", dark = "dark",
                   xblock = "axis_lab", yblock = "block", frame = "frame", complete = TRUE,
                   anchors = setNames(COL[fates_b], SHORT[fates_b])) +
  scale_fill_seq("Median\nprogress", limits = c(0, 1), breaks = c(0, 0.5, 1))

# ---- C: persistence of donor deviations ------------------------------------------------------
SET_LAB <- c(hvg = "HVGs", hvg_without_onoff = "HVGs without\non/off genes",
             responsive = "Induction-\nresponsive")
pe <- utils::read.csv(file.path(don, "06_01_deviation_persistence.csv"))
pe$set <- factor(SET_LAB[pe$gene_set], levels = SET_LAB)
pe$comparison <- factor(pe$comparison, levels = c("same donor, other condition",
                                                  "other donor, other condition"),
                        labels = c("Same\ndonor", "Other\ndonor"))
p_c <- ggplot(pe, aes(comparison, r)) +
  geom_hline(yintercept = 0, linewidth = LW, colour = GREY) +
  geom_point(aes(colour = donor), size = 1.1, stroke = 0,
             position = position_jitter(width = 0.15, height = 0, seed = params$seed)) +
  stat_summary(fun = stats::median, geom = "errorbar", aes(ymin = after_stat(y), ymax = after_stat(y)),
               width = 0.5, linewidth = LWD) +
  scale_colour_manual(values = PAL_DONOR, name = NULL) +
  facet_wrap(~ set, nrow = 1) + scale_y_continuous(limits = c(-0.6, 1)) +
  labs(x = NULL, y = "Correlation of donor deviations\nacross conditions (r)") + theme_grid() +
  theme(legend.position = "right", panel.spacing = unit(3, "mm"))

# ---- sheet -------------------------------------------------------------------------------------
row1 <- card(p_a, "Induction progress per donor", "A")
row2 <- cards_row(card(p_b, "Induction progress per fate", "B"),
                  card(p_c, "Donor deviations persist", "C"), widths = c(1.1, 0.9))
sheet <- header("Induction progress and donor persistence") / row1 / plot_spacer() / row2 +
  plot_layout(heights = c(0.05, 0.62, 0.015, 1))
save_pub(sheet, fig_dir, "fig_s5_progress_and_persistence", width = W2, height = 175)
