# =============================================================================
# fig_s6_col2a1_supplement.R -- Figure S6: COL2A1 supplement (DRAFT)
# -----------------------------------------------------------------------------
# Reads result tables only.
# Inputs  : <results>/07_col2a1_igf1/07_06_short_report_qc.csv, _short_report_fates.csv
#           <results>/07_col2a1_igf1/07_05_rescue_vectors.csv, _split_half_control.csv
#           <results>/07_col2a1_igf1/07_03_off_atlas_modules.csv, _mapping_by_intronic.csv
#           <results>/07_col2a1_igf1/07_02_off_atlas_threshold.csv
#           config/state_names.yaml
# Outputs : <results>/figures/fig_s6_col2a1_supplement.{pdf,png}
# Panels  : a  mapping score along the intronic fraction (nucleus-like profile; moved from Fig 7)
#           b  off-atlas vs on-atlas cells of the same sample: module scores
#           c  pre-registered IGF1 rescue criterion with donor null and split-half control
#           d  short-report cell states (Schulz et al. 2026) through the QC applied here
#           e  retained short-report cells: transferred atlas fate (row %)
#           Order follows the first mention in the text.
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(patchwork))

res     <- file.path(paths$results, "07_col2a1_igf1")
fig_dir <- out_dir("results", "figures")
cfg     <- yaml::read_yaml(here::here("config", "state_names.yaml"))
LAB_FATE <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
LAB_SAMPLE <- unlist(LABELS$patient_samples)

# ---- a: mapping score along the intronic fraction --------------------------
bi <- utils::read.csv(file.path(res, "07_03_mapping_by_intronic.csv"))
thr <- utils::read.csv(file.path(res, "07_02_off_atlas_threshold.csv"))$threshold
bi$patient <- sub("-.*$", "", bi$sample)
bi$treatment <- factor(ifelse(grepl("IGF1", bi$sample), "IGF1", "none"), levels = c("none", "IGF1"))
p_a <- ggplot(bi, aes(median_intronic, median_mapping_score, colour = patient, linetype = treatment)) +
  geom_hline(yintercept = thr, linetype = "22", linewidth = LW, colour = GREY) +
  geom_line(linewidth = LWD) + geom_point(size = 0.8) +
  scale_colour_manual(values = PAL_DONOR[c("P1", "P2")], name = NULL) +
  scale_linetype_manual(values = c(none = "solid", IGF1 = "32"), labels = c("Untreated", "+ IGF1"),
                        name = NULL) +
  labs(x = "Intronic UMI fraction (decile median)", y = "Mapping score (median)") +
  theme_grid() + theme(legend.position = "right", legend.key.width = unit(4, "mm"))

# ---- b: off-atlas modules ------------------------------------------------------------------------

mo <- utils::read.csv(file.path(res, "07_03_off_atlas_modules.csv"))
avg <- tapply(mo$effect_size, mo$module, mean)
same <- tapply(sign(mo$effect_size), mo$module, function(s) length(unique(s)) == 1)
keep <- names(avg)[same[names(avg)] & abs(avg) >= 0.3]
mo <- mo[mo$module %in% keep, ]
mod_lab <- function(m) lab_of(m, "modules")
mo$module_lab <- factor(mod_lab(mo$module), levels = mod_lab(names(sort(avg[keep]))))
mo$sample_lab <- factor(LAB_SAMPLE[mo$sample], levels = LAB_SAMPLE)
p_b <- tile_matrix(mo, "sample_lab", "module_lab", "effect_size") +
  scale_fill_div("Off − on (SD)", 1, bar = "horizontal") + legend_below()

# ---- c: rescue criterion -------------------------------------------------------------------------

rv <- utils::read.csv(file.path(res, "07_05_rescue_vectors.csv"))
rv <- rv[rv$cell_set == "depth_ok", ]
sh <- utils::read.csv(file.path(res, "07_05_split_half_control.csv"))
sh <- sh[sh$level == "global", ]
rv$split_half <- ifelse(rv$vector == "composition",
                        sh$median_neg_cos_composition_global[match(rv$patient, sh$patient)],
                        sh$neg_cos_expression.median[match(rv$patient, sh$patient)])
rv$vector <- factor(rv$vector, levels = c("composition", "expression"),
                    labels = c("Composition", "Expression"))
cl <- rbind(data.frame(rv[, c("patient", "vector")], kind = "Primary", value = rv$neg_cos),
            data.frame(rv[, c("patient", "vector")], kind = "Split-half", value = rv$split_half))
p_c <- ggplot() +
  geom_col(data = rv, aes(patient, max_abs_donor_cos), fill = "#E3E3E0", width = 0.6) +
  geom_hline(yintercept = 0, linewidth = LW) +
  geom_point(data = cl, aes(patient, value, shape = kind), size = 1.4,
             position = position_dodge(width = 0.35)) +
  scale_shape_manual(values = c(Primary = 16, "Split-half" = 1), name = NULL) +
  facet_wrap(~ vector, nrow = 1) +
  labs(x = NULL, y = expression(-cos(Delta[disease] * "," ~ Delta[IGF1]))) +
  theme_grid() + theme(legend.position = "bottom")

# ---- d: short-report states through QC ----------------------------------------------------------

qc <- utils::read.csv(file.path(res, "07_06_short_report_qc.csv"))
qc <- qc[qc$Freq > 0, ]
tot <- tapply(qc$Freq, qc$state, sum)
kept <- tapply(qc$Freq * (qc$qc_status == "kept"), qc$state, sum)
ord <- names(sort(kept / tot))
qc$state <- factor(qc$state, levels = ord)
LAB_QC <- c(kept = "Retained", high_intronic = "High intronic fraction", high_mito = "High mitochondrial",
            doublet = "Doublet", fragment = "Fragment cluster", not_in_cell_calls = "Not in cell calls")
PAL_QC <- c(kept = "#3E5C76", high_intronic = "#D4A62A", high_mito = "#C8566B", doublet = "#9A9A9A",
            fragment = "#BDBDBD", not_in_cell_calls = "#E3E3E0")
qc$qc_status <- factor(qc$qc_status, levels = names(LAB_QC))
p_d <- ggplot(qc, aes(Freq, state, fill = qc_status)) +
  geom_col(position = "fill", width = 0.75) +
  geom_text(data = data.frame(state = factor(names(tot), levels = ord), n = as.vector(tot)),
            aes(1.02, state, label = fmt_n(n)), inherit.aes = FALSE, hjust = 0, size = gs(T_S),
            family = FONT) +
  scale_fill_manual(values = PAL_QC, labels = LAB_QC, name = NULL, drop = TRUE) +
  scale_x_continuous(labels = function(x) paste0(100 * x, "%"), breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = c(0, 1.12), clip = "off") +
  labs(x = "Cells of the short-report state", y = NULL) +
  theme_grid() + theme(legend.position = "top") +
  theme(legend.text = element_text(size = PTS), legend.margin = margin(0, 0, -2, 0)) +
  guides(fill = guide_legend(nrow = 2))

# ---- e: retained cells -> atlas fate -----------------------------------------------------------

fa <- utils::read.csv(file.path(res, "07_06_short_report_fates.csv"))
fa$pct <- 100 * fa$Freq / ave(fa$Freq, fa$state, FUN = sum)
fa$state <- factor(fa$state, levels = rev(ord))
fates <- names(sort(tapply(fa$Freq, fa$fate, sum), decreasing = TRUE))
fa$fate_lab <- factor(LAB_FATE[fa$fate], levels = LAB_FATE[fates])
fa$lab <- ifelse(fa$pct >= 10, round(fa$pct), ""); fa$dark <- dark_seq(fa$pct)
p_e <- tile_matrix(fa, "fate_lab", "state", "pct", label = "lab", dark = "dark", complete = TRUE) +
  scale_fill_seq("% of retained cells", bar = "horizontal") + legend_below()

# ---- sheet ------------------------------------------------------------------------------------
row1 <- cards_row(card(p_a, "Mapping vs. intronic fraction", "A"), card(p_b, "Off-atlas vs. on-atlas", "B"),
                  card(p_c, "IGF1 rescue criterion", "C"), widths = c(1, 1.25, 0.85))
row2 <- cards_row(card(p_d, "Short-report states through QC", "D"),
                  card(p_e, "Retained cells on atlas fates", "E"), widths = c(1, 1.1))
sheet <- header("COL2A1 supplement") / row1 / plot_spacer() / row2 +
  plot_layout(heights = c(0.04, 0.8, 0.015, 1.05))
save_pub(sheet, fig_dir, "fig_s6_col2a1_supplement", width = W2, height = 195)
