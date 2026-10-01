# =============================================================================
# fig_2_undiff_identity.R -- Figure 2: identity of undifferentiated UDCs (DRAFT, grid style)
# -----------------------------------------------------------------------------
# Reads result tables only. Style: skill usc-figure-style.
# Inputs  : <results>/03_undiff_identity/03_01_*.csv(.gz), 03_03_progenitor_by_unit.csv,
#           <results>/04_lineage_fidelity/04_02_kidney_fine_label_check.csv,
#           <results>/03_undiff_identity/03_04_kirita_similarity.csv,
#           03_03_progenitor_markers.csv
#           config/state_names.yaml, params$undiff_identity$marker_groups
# Outputs : <results>/figures/fig_2_undiff_identity.{pdf,png}
# Panels  : A  UMAP of undifferentiated UDCs by fate (low-complexity in grey)
#           B  the same UMAP per donor
#           C  module scores per fate (z across undifferentiated cells)
#           D  origin: share of cells represented by kidney and urothelium
#              references (mapping score >= 0.5, depth-controlled); points = donors
#           E  kidney identity per fate: SingleR relative similarity (KPMP)
#           F  kidney label check on the fine labels (04_02): marker recovery vs. other labels, per donor
#           G  similarity to the mouse kidney after ischaemia (Kirita et al. 2020; 03_04):
#              Spearman rho of the mean undifferentiated profile with each cell-type group per time point
#           H  predicted potency per fate (CytoTRACE 2; donor medians, tick = pooled median)
#           I  on induction: potency score and cycling cells per condition, paired per donor
#           J  stem/progenitor transcripts per fate: ISCT positive/negative, CD24/PROM1
#              (PEC progenitors), pluripotency (% expressing, scaled mean; grey = not detected)
# Moved   : full marker panels (formerly G) -> Fig S4A
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(patchwork))

res     <- file.path(paths$results, "03_undiff_identity")
fig_dir <- out_dir("results", "figures")
cfg     <- yaml::read_yaml(here::here("config", "state_names.yaml"))
COL     <- vapply(cfg$fates, `[[`, "", "colour")
SHORT   <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
rd <- function(f) utils::read.csv(file.path(res, f))

cells <- data.table::fread(file.path(res, "03_01_undiff_cells.csv.gz"), data.table = FALSE)
set.seed(params$seed); cells <- cells[sample(nrow(cells)), ]
fates_here <- intersect(names(cfg$fates), unique(cells$fate[cells$is_fate]))
cells$fate_plot <- factor(ifelse(cells$is_fate, cells$fate, "low_complexity"),
                          levels = c(fates_here, "low_complexity"))
ROWS <- rev(SHORT[fates_here])                               # shared row order (top = first fate)
ANCH <- setNames(COL[fates_here], SHORT[fates_here])          # colour anchors keyed by row label

# ---- A: UMAP by fate ------------------------------------------------------------------------
p_a <- umap_tile(cells, "umap_cond_1", "umap_cond_2", "fate_plot",
                 c(COL[fates_here], low_complexity = "#DCDCDC"),
                 labels = c(SHORT[fates_here], low_complexity = "Low-complexity"), n_col = 2) +
  theme(legend.position = "bottom", legend.box.spacing = unit(1.5, "mm"))   # legend below: larger UMAP

# ---- B: per donor (small multiples, square) -------------------------------------------------
lim <- square_limits(cells$umap_cond_1, cells$umap_cond_2)
bg <- cells[, c("umap_cond_1", "umap_cond_2")]
p_b <- ggplot(cells, aes(umap_cond_1, umap_cond_2)) +
  raster(geom_point(data = bg, colour = "#E6E6E6", size = 0.1, stroke = 0)) +
  raster(geom_point(aes(colour = donor), size = 0.18, stroke = 0)) +
  scale_colour_manual(values = PAL_DONOR, guide = "none") +
  facet_wrap(~ donor, nrow = 2) +
  coord_equal(xlim = lim$x, ylim = lim$y, expand = FALSE) + theme_tile() +
  theme(strip.text = element_text(size = T_S, hjust = 0.5, margin = margin(b = 1)),
        panel.border = element_rect(colour = CELL_GRID, fill = NA, linewidth = 0.3),
        panel.spacing = unit(1, "mm"))

# ---- C: modules per fate ----------------------------------------------------------------------
MODS <- params$undiff_identity$modules
mo <- rd("03_01_modules_by_fate.csv")
mo <- mo[mo$fate %in% fates_here & mo$module %in% MODS, ]
mo$x <- factor(lab_of(mo$module, "modules"), levels = lab_of(MODS, "modules"))
mo$row <- factor(SHORT[mo$fate], levels = SHORT[fates_here])
p_c <- tile_matrix(mo, "x", "row", "mean_z", anchors = ANCH) +
  scale_fill_div("Score (z)", 2)

# ---- D: origin scorecard (kidney, urothelium) -------------------------------------------------
REF_LAB <- c(kidney = "Kidney", urothelium = "Bladder")
sc <- rd("03_01_origin_scorecard.csv")
sc <- sc[sc$set == "depth_controlled" & sc$reference %in% names(REF_LAB), ]
sc$ref <- factor(REF_LAB[sc$reference], levels = REF_LAB)
med <- aggregate(frac_mapping_ok ~ ref, sc, stats::median)
p_d <- ggplot(sc, aes(ref, 100 * frac_mapping_ok)) +
  geom_errorbar(data = med, aes(ymin = 100 * frac_mapping_ok, ymax = 100 * frac_mapping_ok),
                width = 0.5, linewidth = LWD, colour = INK) +
  geom_point(aes(colour = donor), size = 1.8, position = position_jitter(width = 0.1, seed = 1)) +
  scale_colour_manual(values = PAL_DONOR, name = NULL) +
  scale_y_continuous(breaks = seq(0, 100, 25)) + coord_cartesian(ylim = c(0, 100)) +
  labs(x = NULL, y = "Cells represented (%)") + theme_grid() +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
  guides(colour = guide_legend(nrow = 2))

# ---- E: kidney identity per fate (SingleR) ---------------------------------------------------
KID_ORDER <- c("PEC", "PT_VCAM1", "PT", "TAL", "PC", "CNT", "PODO", "MES", "FIB", "ENDO")
kf <- rd("03_01_kidney_singler_by_fate.csv")
kf <- kf[kf$label %in% KID_ORDER & kf$fate %in% fates_here, ]
kf$x <- factor(sub("_", " ", kf$label), levels = sub("_", " ", KID_ORDER))
kf$row <- factor(SHORT[kf$fate], levels = SHORT[fates_here])
p_e <- tile_matrix(kf, "x", "row", "mean_relative_score", anchors = ANCH) +
  scale_fill_div("Relative similarity", 0.15, labels = c("-0.15", "0", "0.15"), bar = "horizontal") +
  legend_below() +
  guides(fill = guide_colourbar(title.position = "top", direction = "horizontal", theme = theme(   # title above: card width
    legend.key.width = unit(12, "mm"), legend.key.height = unit(2, "mm"), legend.ticks = element_blank(),
    legend.frame = element_blank(), legend.title = element_text(size = T_S, face = "bold", margin = margin(b = 2)))))

# ---- F: kidney label check on the fine labels (04_02) --------------------------------------
# recovery (%) of each fine label's KPMP markers (background-normalised per gene), undifferentiated
# cells per donor; the main-level "proximal tubule" pools mature and VCAM1+ PT. LEUK (leukocyte,
# excluded by PTPRC, panel I) calibrates what a wrong label reaches through shared generic genes.
KID_CHECK <- c(KID_ORDER, "LEUK")
kc <- utils::read.csv(file.path(paths$results, "04_lineage_fidelity", "04_02_kidney_fine_label_check.csv"))
kc <- kc[kc$fate == "all" & kc$label %in% KID_CHECK, ]
kc$col <- factor(sub("_", " ", kc$label), levels = sub("_", " ", KID_CHECK))
kc$donor <- factor(kc$donor, levels = sort(unique(kc$donor)))
kc$lab <- round(kc$recovery); kc$dark <- dark_seq(kc$recovery, c(0, 50))
p_f <- tile_matrix(kc, "col", "donor", "recovery", label = "lab", dark = "dark", x_vertical = TRUE) +
  scale_fill_seq("Marker\nrecovery (%)", limits = c(0, 50), bar = "horizontal") + legend_below()

# ---- G: mouse kidney after ischaemia (Kirita et al. 2020; 03_04) ------------------------------
kp <- params$kidney_injury$kirita
ki <- rd("03_04_kirita_similarity.csv")
ki <- ki[ki$unit_type == "all", ]                                   # mean profile of the four donors
ki$time <- factor(ki$time, levels = kp$times, labels = unlist(kp$time_labels[kp$times]))
g12 <- ki[ki$time == kp$time_labels[["12hours"]], ]
ki$cell_group <- factor(ki$cell_group, levels = g12$cell_group[order(g12$rho)])
GRP_S <- c("Healthy PT" = "PT, healthy", "Injured PT" = "PT, injured", "Thin limb and TAL" = "Loop / TAL",
           "Distal tubule" = "Distal tubule", "Collecting duct" = "Coll. duct", PEC = "PEC",
           Podocyte = "Podocyte", Urothelium = "Urothelium", Fibroblast = "Fibroblast",
           Endothelium = "Endothelium")
ki$cell_group <- factor(GRP_S[as.character(ki$cell_group)], levels = GRP_S[levels(ki$cell_group)])
p_g <- tile_matrix(ki, "time", "cell_group", "rho", x_vertical = TRUE) +
  scale_fill_seq(expression("Spearman " * rho), limits = c(0, 0.45), breaks = c(0, 0.2, 0.4), bar = "horizontal") +
  legend_below()

# ---- H-J: stem/progenitor features (details in Fig S4) ------------------------------------
pp  <- params$progenitor_features
POT <- unlist(pp$cytotrace2$potency_levels)
bu  <- rd("03_03_progenitor_by_unit.csv")

# G: predicted potency per fate (donor medians, pooled median as bar), potency bins shaded
gp <- bu[bu$level == "condition_donor_fate" & bu$condition == "undiff" & bu$fate %in% fates_here &
         bu$n_cells >= 20, ]
gm <- bu[bu$level == "condition_fate" & bu$condition == "undiff" & bu$fate %in% fates_here, ]
gp$row <- factor(SHORT[gp$fate], levels = rev(SHORT[fates_here]))
gm$row <- factor(SHORT[gm$fate], levels = rev(SHORT[fates_here]))
XMAX <- 0.5                                  # all fate medians lie in the lower three potency bins
bins <- data.frame(xmin = (0:2) / 6, xmax = (1:3) / 6, lab = c("Diff.", "Uni.", "Oligo."),
                   fill = c("#F7F7F5", "white", "#F7F7F5"))
p_h <- ggplot() +
  geom_rect(data = bins, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = bins$fill) +
  geom_point(data = gm, aes(ct2_median, row), shape = 124, size = 4, colour = INK) +     # pooled median
  geom_point(data = gp, aes(ct2_median, row, colour = donor), size = 1.3,
             position = position_jitter(width = 0, height = 0.12, seed = params$seed)) +
  annotate("text", x = (bins$xmin + bins$xmax) / 2, y = length(fates_here) + 0.9, label = bins$lab,
           size = gs(T_XS), family = FONT) +
  annotate("tile", x = 0.012, y = seq_along(fates_here), width = 0.016, height = 0.42,
           fill = rev(COL[fates_here])) +
  scale_colour_manual(values = PAL_DONOR, guide = "none") +                         # donor key in D
  scale_x_continuous(breaks = c(0, 0.25, 0.5), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, XMAX), ylim = c(0.5, length(fates_here) + 1.3), clip = "off") +
  labs(x = "CytoTRACE 2 potency score", y = NULL) + theme_grid() +
  theme(axis.text.y = element_text(margin = margin(r = 2)))

# H: on induction: potency and cycling per condition (paired per donor)
hd <- bu[bu$level == "condition_donor", ]
hd <- rbind(data.frame(hd[, c("condition", "donor")], metric = "Potency score (median)", value = hd$ct2_median),
            data.frame(hd[, c("condition", "donor")], metric = "Cycling cells (%)", value = 100 * hd$frac_cycling))
hd$metric <- factor(hd$metric, levels = c("Potency score (median)", "Cycling cells (%)"))
hd$cond <- factor(unlist(LABELS$conditions$letter)[hd$condition], levels = unlist(LABELS$conditions$letter))
p_i <- ggplot(hd, aes(cond, value, group = donor, colour = donor)) +
  geom_line(linewidth = LWD) + geom_point(size = 1.3) +
  scale_colour_manual(values = PAL_DONOR, guide = "none") +
  facet_wrap(~ metric, ncol = 1, scales = "free_y") +
  scale_y_continuous(expand = expansion(c(0.1, 0.15)), limits = c(0, NA)) +
  labs(x = NULL, y = NULL) + theme_grid() + theme(panel.spacing = unit(2.5, "mm"),
                                                  strip.text = element_text(margin = margin(b = 2)))

# J: MSC / PEC-progenitor / pluripotency transcripts per fate
pm <- rd("03_03_progenitor_markers.csv")
pm <- pm[pm$level == "condition_donor_fate" & pm$condition == "undiff" & pm$fate %in% fates_here, ]
pm <- stats::aggregate(cbind(pct_expressing, mean_log_expr) ~ fate + gene + role, pm, mean)
genes_i <- c(pp$isct_positive, c("PTPRC", "CD34", "HLA-DRA"), pp$renal_progenitor_pair, c("POU5F1", "NANOG"))
pm <- pm[pm$gene %in% genes_i, ]
pm$scaled <- ave(pm$mean_log_expr, pm$gene, FUN = function(v) {
  s <- stats::sd(v); if (is.na(s) || s == 0) 0 * v else (v - mean(v)) / s })
pm$scaled[ave(pm$pct_expressing, pm$gene, FUN = max) < 2] <- NA
ROLE_S <- c(isct_positive = "ISCT+", isct_negative = "ISCT−", renal_progenitor = "PEC",
            pluripotency = "Pluri.")
pm$block <- factor(ROLE_S[pm$role], levels = ROLE_S)
pm$gene <- factor(pm$gene, levels = genes_i)
pm$row <- factor(SHORT[pm$fate], levels = SHORT[fates_here])
p_j <- tile_matrix(pm, "gene", "row", "scaled", xblock = "block", size = "pct_expressing", max_size = 2.6,
                   anchors = ANCH, italic_x = TRUE) +
  scale_fill_div("Scaled mean", 2, na.value = "#D0D0D0", bar = "horizontal") +
  theme(legend.position = "bottom", legend.box = "vertical", legend.box.spacing = unit(1, "mm"),
        legend.spacing.y = unit(0.5, "mm"))

# ---- sheet --------------------------------------------------------------------------------------
row1 <- cards_row(card(p_a, "Fates", "A"), card(p_b, "Donors", "B"),
                  card(p_c, "Programmes per fate", "C"), widths = c(0.95, 0.75, 1.3))
row2 <- cards_row(card(p_d, "Reference fit", "D"), card(p_e, "Kidney cell types per fate", "E"),
                  card(p_f, "Kidney label check", "F"), card(p_g, "Mouse AKI time course", "G"),
                  widths = c(0.5, 1.05, 0.85, 0.85))
row3 <- cards_row(card(p_h, "Predicted potency", "H"), card(p_i, "On induction", "I"),
                  card(p_j, "Stem/progenitor markers", "J"), widths = c(0.9, 0.65, 1.45))
sheet <- header("Heterogeneity of undifferentiated UDCs") / row1 / header("Origin") / row2 /
  header("Stem/progenitor features") / row3 +
  plot_layout(heights = c(0.05, 0.62, 0.05, 0.6, 0.05, 0.62))
save_pub(sheet, fig_dir, "fig_2_undiff_identity", width = W2, height = 200)
