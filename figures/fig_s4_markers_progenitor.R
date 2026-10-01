# =============================================================================
# fig_s4_markers_progenitor.R -- Figure S4: marker panels and stem/progenitor
#                                features in detail (DRAFT, grid style)
# -----------------------------------------------------------------------------
# Reads result tables only. Style: skill usc-figure-style. Supports Fig 2.
# Inputs  : <results>/03_undiff_identity/03_01_markers_by_fate.csv
#           <results>/03_undiff_identity/03_03_progenitor_by_unit.csv, _potency_categories.csv,
#           _progenitor_markers.csv, _progenitor_cells.csv.gz, _cytotrace2_depth_check.csv,
#           _cycling_check.csv, 03_04_hox_code.csv, 03_04_urine_aki_scores.csv
#           config/state_names.yaml, config/labels.yaml, params$undiff_identity$marker_groups
# Outputs : <results>/figures/fig_s4_markers_progenitor.{pdf,png}
# Panels  : A  positional HOX code per donor: renal HOX10-11 vs. posterior HOX13 (03_04)
#           B  marker panels of undifferentiated UDCs per fate (formerly Fig 2G)
#           C  markers of urinary kidney-cell clusters in human AKI (Klocke et al. 2022; 03_04):
#              score over expression-matched random genes, per donor and all donors
#           D  CytoTRACE 2 potency categories per condition and donor
#           E  cycling threshold: max(S, G2M) score per cell, with MKI67/TOP2A detection
#           F  ISCT markers and the CD24/PROM1 pair across conditions (per donor)
#           G  CD24+ PROM1+ double-positive cells per undifferentiated fate and donor
#           H  depth check: potency score vs. detected genes within each sample
#           Order follows the first mention in the text.
#           F  depth check: potency score vs. detected genes within each sample
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(patchwork))

res     <- file.path(paths$results, "03_undiff_identity")
fig_dir <- out_dir("results", "figures")
cfg     <- yaml::read_yaml(here::here("config", "state_names.yaml"))
COL     <- vapply(cfg$fates, `[[`, "", "colour")
SHORT   <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
CLASS   <- vapply(cfg$fates, `[[`, "", "class")
COND_S  <- unlist(LABELS$conditions$short)
C_ABBR  <- unlist(LABELS$conditions$letter)
pp      <- params$progenitor_features
rd <- function(f) utils::read.csv(file.path(res, f))

bu <- rd("03_03_progenitor_by_unit.csv")
fates_u <- intersect(names(cfg$fates), unique(bu$fate[bu$condition == "undiff" & bu$fate != "all"]))
ANCH <- setNames(COL[fates_u], SHORT[fates_u])

# ---- A: positional HOX code per donor (03_04) -----------------------------------------------
hx <- utils::read.csv(file.path(res, "03_04_hox_code.csv"))
hx$set <- factor(c(renal = "HOX10-11", distal = "HOX13")[hx$set], levels = c("HOX10-11", "HOX13"))
hx$gene <- factor(hx$gene, levels = rev(unique(hx$gene)))
hx$lab <- ifelse(hx$logcpm >= 1, sprintf("%.1f", hx$logcpm), ""); hx$dark <- dark_seq(hx$logcpm, c(0, 6))
p_a <- tile_matrix(hx, "donor", "gene", "logcpm", yblock = "set", italic_y = TRUE, x_vertical = TRUE) +
  scale_fill_seq("log2 CPM", limits = c(0, 6), breaks = c(0, 3, 6), bar = "horizontal") + legend_below()

# ---- B: marker panels (undifferentiated, per fate) ----------------------------------------------
groups <- params$undiff_identity$marker_groups
mk <- rd("03_01_markers_by_fate.csv")
mk <- mk[mk$unit %in% fates_u, ]
gdf <- do.call(rbind, lapply(seq_along(groups), function(i)
  data.frame(gene = unlist(groups[[i]]), group = names(groups)[i])))
gdf <- gdf[!duplicated(gdf$gene) & gdf$gene %in% mk$gene, ]
mk$scaled <- ave(mk$mean_log_expr, mk$gene, FUN = function(v) {
  s <- stats::sd(v); if (is.na(s) || s == 0) 0 * v else (v - mean(v)) / s })
mk$scaled[ave(mk$pct_expressing, mk$gene, FUN = max) < 2] <- NA     # not detected: grey
mk <- mk[mk$gene %in% gdf$gene, ]
mk$gene <- factor(mk$gene, levels = gdf$gene)
mk$group <- factor(gdf$group[match(mk$gene, gdf$gene)], levels = names(groups))
mk$row <- factor(SHORT[mk$unit], levels = SHORT[fates_u])
p_b <- tile_matrix(mk, "gene", "row", "scaled", xblock = "group", size = "pct_expressing",
                   max_size = 2.9, anchors = ANCH, italic_x = TRUE, gap = 0.6) +
  scale_fill_div("Scaled mean", 2, na.value = "#D0D0D0", bar = "horizontal") + legend_below()

# ---- C: human AKI urine sediment (Klocke et al. 2022; 03_04) --------------------------------
ua <- utils::read.csv(file.path(res, "03_04_urine_aki_scores.csv"))
ua <- ua[ua$unit_type %in% c("donor", "all"), ]
ua$col <- ifelse(ua$unit_type == "all", "All", ua$unit)
ua$col <- factor(ua$col, levels = c(sort(unique(ua$col[ua$col != "All"])), "All"))
ord <- ua[ua$unit_type == "all", ]; ord <- ord$cluster[order(ord$effect)]
ua$cluster <- factor(ua$cluster, levels = ord)
ua$grp <- factor(ifelse(ua$col == "All", "all", "donor"), levels = c("donor", "all"))
ua$lab <- ifelse(abs(ua$effect) >= 1, sprintf("%.1f", ua$effect), ""); ua$dark <- dark_div(ua$effect, 4)
p_c <- tile_matrix(ua, "col", "cluster", "effect", xblock = "grp", xblock_labels = FALSE, x_vertical = TRUE) +
  scale_fill_div("Marker score
(log2 CPM over
matched genes)", 4, bar = "horizontal") + legend_below()

# ---- D: potency categories per condition and donor --------------------------------------------
POT <- unlist(pp$cytotrace2$potency_levels)
PAL_POT <- setNames(c("#E9E9E6", "#C9DDE0", "#8FC0C4", "#3E9A9E", "#0E6F73", "#073F42"), POT)
pc <- rd("03_03_potency_categories.csv")
pc$potency <- factor(pc$potency, levels = rev(POT))
pc$cond <- factor(C_ABBR[pc$condition], levels = C_ABBR)
p_d <- ggplot(pc, aes(cond, 100 * frac, fill = potency)) +
  geom_col(width = 0.75) +
  facet_grid(~ donor) +
  scale_fill_manual(values = PAL_POT, breaks = POT, drop = FALSE, name = "CytoTRACE 2") +
  scale_y_continuous(expand = expansion(c(0, 0.02))) +
  labs(x = NULL, y = "Cells (%)") + theme_grid() +
  theme(legend.position = "right", panel.spacing = unit(1.5, "mm"), strip.text = element_text(margin = margin(b = 2)))

# ---- E: cycling threshold ------------------------------------------------------------------------
pc_cells <- data.table::fread(file.path(res, "03_03_progenitor_cells.csv.gz"), data.table = FALSE)
pc_cells <- pc_cells[pc_cells$depth_ok & pc_cells$is_fate, ]
pc_cells$condition <- factor(pc_cells$condition, levels = names(PAL_CONDITION))
cy <- rd("03_03_cycling_check.csv")
cy$lab <- sprintf("%s: %.0f %% MKI67/TOP2A+", ifelse(cy$cycling, "above", "below"), 100 * cy$frac_proliferation_marker)
cy_lab <- stats::aggregate(lab ~ condition, cy[order(!cy$cycling), ], paste, collapse = "\n")
cy_lab$condition <- factor(cy_lab$condition, levels = names(PAL_CONDITION))
p_e <- ggplot(pc_cells, aes(cc_score)) +
  geom_histogram(aes(fill = condition), binwidth = 0.02, boundary = 0, colour = NA) +
  geom_vline(xintercept = pp$cycling_min_score, linetype = "22", linewidth = LW) +
  geom_text(data = cy_lab, aes(x = 0.95, y = Inf, label = lab), hjust = 1, vjust = 1.3, size = gs(T_XS),
            family = FONT, lineheight = 0.95) +
  scale_fill_manual(values = PAL_CONDITION, guide = "none") +
  scale_y_continuous(transform = "log1p", breaks = c(0, 10, 100, 1000, 5000), expand = expansion(c(0, 0.05))) +
  facet_wrap(~ condition, ncol = 1, labeller = as_labeller(unlist(LABELS$conditions$long))) +
  labs(x = "max(S, G2M) cell-cycle score", y = "Cells") + theme_grid() +
  theme(panel.spacing = unit(1.5, "mm"))

# ---- F: ISCT markers and the CD24/PROM1 pair across conditions ---------------------------------
pm <- rd("03_03_progenitor_markers.csv")
pm <- pm[pm$level == "condition_donor" & pm$role %in% c("isct_positive", "isct_negative", "renal_progenitor"), ]
ROLE_LAB <- c(isct_positive = "ISCT positive", isct_negative = "ISCT negative", renal_progenitor = "PEC progenitor")
genes_c <- c(pp$isct_positive, pp$isct_negative, pp$renal_progenitor_pair)
pm <- pm[pm$gene %in% genes_c, ]
pm$gene <- factor(pm$gene, levels = genes_c)
pm$role <- factor(ROLE_LAB[pm$role], levels = ROLE_LAB)
pm$don <- factor(pm$donor, levels = sort(unique(pm$donor)))
pm$cnd <- factor(C_ABBR[pm$condition], levels = C_ABBR)
pm$lab <- ifelse(pm$pct_expressing >= 10, round(pm$pct_expressing), "")
pm$dark <- dark_seq(pm$pct_expressing)
p_f <- tile_matrix(pm, "cnd", "gene", "pct_expressing", label = "lab", dark = "dark", xblock = "don",
                   yblock = "role", italic_y = TRUE) +
  scale_fill_seq("% expressing")

# ---- G: CD24+ PROM1+ cells per undifferentiated fate and donor ----------------------------------
dp <- bu[bu$level == "condition_donor_fate" & bu$condition == "undiff" & bu$fate %in% fates_u, ]
dp <- dp[dp$n_cells >= 20, ]
dp$row <- factor(SHORT[dp$fate], levels = SHORT[fates_u])
dp$donor <- factor(dp$donor, levels = sort(unique(dp$donor)))
dp$pct <- 100 * dp$frac_renal_progenitor
dp$lab <- ifelse(dp$pct >= 1, round(dp$pct), ""); dp$dark <- dark_seq(dp$pct, c(0, 40))
p_g <- tile_matrix(dp, "donor", "row", "pct", label = "lab", dark = "dark", complete = TRUE, anchors = ANCH) +
  scale_fill_seq("% of cells", limits = c(0, 40), breaks = c(0, 20, 40), bar = "horizontal") +
  legend_below()

# ---- H: depth check -----------------------------------------------------------------------------
dc <- rd("03_03_cytotrace2_depth_check.csv")
dc$cond <- factor(C_ABBR[dc$condition], levels = C_ABBR)
p_h <- ggplot(dc, aes(cond, rho_depth_controlled)) +
  geom_hline(yintercept = 0, linewidth = LW, colour = GREY) +
  geom_point(aes(colour = donor), size = 1.4, position = position_jitter(width = 0.12, height = 0, seed = params$seed)) +
  scale_colour_manual(values = PAL_DONOR, name = NULL) +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(x = NULL, y = "Spearman ρ, potency score\nvs. detected genes") + theme_grid() +
  theme(legend.position = "right")

# ---- sheet ----------------------------------------------------------------------------------------
row1 <- cards_row(card(p_a, "HOX code", "A"), card(p_b, "Marker panels of undifferentiated UDCs", "B"),
                  widths = c(0.4, 2))
row2 <- cards_row(card(p_c, "Urine cells in human AKI", "C"), card(p_d, "Predicted potency", "D"),
                  card(p_e, "Cycling cells", "E"), widths = c(0.8, 0.95, 1.25))
row3 <- cards_row(card(p_f, "MSC and PEC-progenitor markers", "F"), card(p_g, "CD24+ PROM1+ cells", "G"),
                  card(p_h, "Potency vs. depth", "H"), widths = c(1.35, 1, 0.65))
sheet <- header("Undifferentiated UDCs: kidney identity, markers and stem/progenitor features") / row1 /
  plot_spacer() / row2 / plot_spacer() / row3 + plot_layout(heights = c(0.04, 0.5, 0.015, 0.68, 0.015, 0.74))
save_pub(sheet, fig_dir, "fig_s4_markers_progenitor", width = W2, height = 200)
