# =============================================================================
# fig_6_donor_variation.R -- Figure 6: each donor keeps its own expression pattern
#                            across conditions (DRAFT, grid style; descriptive)
# -----------------------------------------------------------------------------
# Reads result tables only. Style: skill usc-figure-style.
# Inputs  : <results>/06_donor_variation/06_01_variance_partition.csv.gz, _variance_summary.csv,
#           _deviation_correlation.csv, _persistent_gene_deviation.csv, _module_deviation.csv
#           <results>/05_dynamics/05_03_fate_correspondence.csv
#           config/state_names.yaml
# Outputs : <results>/figures/fig_6_donor_variation.{pdf,png}
# Panels  : A  variance fractions (donor, condition, residual) per gene set
#           B  correlation of donor deviations across the 12 donor x condition units
#           C  most similar undifferentiated fate of the same donor per induced fate
#              (Spearman on pseudobulk HVGs; descriptive similarity, not lineage)
#           D  persistent donor genes: deviation per donor x condition
#           E  module scores: donor deviation per condition
# Moved   : same- vs. other-donor summary -> Fig S5C; donor x fate composition
#           dropped (shown once, Fig 1E) -- plan 2026-09-24
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(patchwork))

res     <- file.path(paths$results, "06_donor_variation")
fig_dir <- out_dir("results", "figures")
cfg     <- yaml::read_yaml(here::here("config", "state_names.yaml"))
COL     <- vapply(cfg$fates, `[[`, "", "colour")
SHORT   <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
CONDS <- c("undiff", "chondro", "osteo")
C_ABBR <- c(undiff = "U", chondro = "C", osteo = "O")
SET_LAB <- c(hvg = "HVGs", responsive = "Responsive")

# ---- A: variance fractions ----------------------------------------------------------------
vp <- data.table::fread(file.path(res, "06_01_variance_partition.csv.gz"), data.table = FALSE)
vs <- utils::read.csv(file.path(res, "06_01_variance_summary.csv"))
va <- rbind(data.frame(set = "hvg", vp[vp$hvg, c("frac_donor", "frac_condition", "frac_residual")]),
            data.frame(set = "responsive", vp[vp$responsive, c("frac_donor", "frac_condition", "frac_residual")]))
va <- tidyr::pivot_longer(va, -set, names_to = "component", values_to = "frac")
va$component <- factor(va$component, levels = c("frac_donor", "frac_condition", "frac_residual"),
                       labels = c("Donor", "Condition", "Residual"))
va$set <- factor(SET_LAB[va$set], levels = SET_LAB)
nulls <- data.frame(component = factor(c("Donor", "Condition", "Residual"), levels = levels(va$component)),
                    y = c(vs$null_frac_donor[1], vs$null_frac_condition[1],
                          1 - vs$null_frac_donor[1] - vs$null_frac_condition[1]))
PAL_COMP <- c(Donor = "#3E5C76", Condition = "#7B5EA7", Residual = "#BDBDBD")
p_a <- ggplot(va, aes(component, 100 * frac, fill = component)) +
  geom_violin(scale = "width", linewidth = LW, colour = NA, alpha = 0.9) +
  geom_boxplot(width = 0.18, outlier.shape = NA, linewidth = LW, fill = "white") +
  geom_point(data = nulls, aes(component, 100 * y), inherit.aes = FALSE, shape = 95, size = 5,
             colour = PAL_DIV[["high"]]) +
  scale_fill_manual(values = PAL_COMP, guide = "none") +
  facet_wrap(~ set, ncol = 1) +
  labs(x = NULL, y = "Variance explained (%)") + theme_grid() +
  theme(panel.spacing = unit(3, "mm"), aspect.ratio = 0.8)

# ---- B: deviation correlation (12 x 12) -----------------------------------------------------
co <- utils::read.csv(file.path(res, "06_01_deviation_correlation.csv"))
co <- co[co$gene_set == "hvg", ]
split_unit <- function(u) do.call(rbind, strsplit(u, "|", fixed = TRUE))
DON <- sort(unique(split_unit(co$unit_a)[, 1]))
ua <- split_unit(co$unit_a); ub <- split_unit(co$unit_b)
co$da <- factor(ua[, 1], levels = DON); co$ca <- factor(C_ABBR[ua[, 2]], levels = C_ABBR)
co$db <- factor(ub[, 1], levels = DON); co$cb <- factor(C_ABBR[ub[, 2]], levels = C_ABBR)
p_b <- tile_matrix(co, "ca", "cb", "r", xblock = "da", yblock = "db", yblock_labels = "right") +
  scale_fill_div("r", 1, bar = "horizontal") + legend_below()
fr <- do.call(rbind, lapply(split(p_b$data, p_b$data$da), function(z) {
  z <- z[z$db == z$da[1], ]
  data.frame(xmin = min(z$.x) - 0.5, xmax = max(z$.x) + 0.5, ymin = min(z$.y) - 0.5, ymax = max(z$.y) + 0.5)
}))
p_b <- p_b + annotate("rect", xmin = fr$xmin, xmax = fr$xmax, ymin = fr$ymin, ymax = fr$ymax,
                      fill = NA, colour = INK, linewidth = 0.35)

# ---- C: fate correspondence (moved from Fig 5) -----------------------------------------------
fc <- utils::read.csv(file.path(paths$results, "05_dynamics", "05_03_fate_correspondence.csv"))
best <- fc[fc$rank_for_induced == 1, ]
undiff_fates <- intersect(names(cfg$fates), unique(best$undiff_fate))
best$block <- factor(c(chondro = "Chondrogenic", osteo = "Osteogenic")[best$induced_condition],
                     levels = c("Chondrogenic", "Osteogenic"))
ind_fates <- intersect(names(cfg$fates), unique(best$induced_fate))
best$row <- factor(SHORT[best$induced_fate], levels = unique(SHORT[ind_fates]))
best$donor <- factor(best$donor, levels = sort(unique(best$donor)))
best$undiff_fate <- factor(best$undiff_fate, levels = undiff_fates)
best$lab <- fmt_signed(best$spearman)
best$dark <- dark_colour(COL[as.character(best$undiff_fate)])
p_c <- tile_matrix(best, "donor", "row", "undiff_fate", label = "lab", dark = "dark", yblock = "block",
                   complete = TRUE, anchors = setNames(COL[ind_fates], SHORT[ind_fates])) +
  scale_fill_manual(values = COL[undiff_fates], labels = SHORT[undiff_fates], na.value = "white",
                    na.translate = FALSE, name = "Most similar undiff. fate") +
  guides(fill = guide_legend(ncol = 2, title.position = "top")) +
  theme(legend.position = "bottom", legend.margin = margin(2, 0, 0, 0),
        legend.title = element_text(size = T_S, face = "bold", margin = margin(b = 2)))

# ---- D: persistent donor genes (top 5 per donor; full list in the table) ----------------------
pg <- utils::read.csv(file.path(res, "06_01_persistent_gene_deviation.csv"))
top <- unique(pg[order(pg$top_donor, -pg$frac_donor), c("gene", "top_donor", "frac_donor")])
top <- do.call(rbind, lapply(split(top, top$top_donor), head, 5))
pg <- pg[pg$gene %in% top$gene, ]
pg$gene <- factor(pg$gene, levels = top$gene)
pg$gblock <- factor(pg$top_donor, levels = DON)
pg$don <- factor(pg$donor, levels = DON); pg$cnd <- factor(C_ABBR[pg$condition], levels = C_ABBR)
p_d <- tile_matrix(pg, "cnd", "gene", "deviation_logcpm", xblock = "don", yblock = "gblock",
                   yblock_labels = "none", italic_y = TRUE) +
  scale_fill_div(expression(bold(Delta~log[2]*CPM)), 3, bar = "horizontal") + legend_below()

# ---- E: modules ------------------------------------------------------------------------------
md <- utils::read.csv(file.path(res, "06_01_module_deviation.csv"))
keep <- unique(md$module[md$same_sign_all_conditions & abs(md$deviation_sd) >= 0.6])
md <- md[md$module %in% keep, ]
mo <- stats::aggregate(deviation_sd ~ module, md[md$donor == "D4", ], mean)
md$row <- factor(lab_of(md$module, "modules"), levels = lab_of(mo$module[order(-mo$deviation_sd)], "modules"))
md$don <- factor(md$donor, levels = DON); md$cnd <- factor(C_ABBR[md$condition], levels = C_ABBR)
p_e <- tile_matrix(md, "cnd", "row", "deviation_sd", xblock = "don") +
  scale_fill_div("Deviation\n(SD)", 1.5)

# ---- sheet -------------------------------------------------------------------------------------
row1 <- cards_row(card(p_a, "Variance explained", "A"), card(p_b, "Donor deviations", "B"),
                  card(p_c, "Undiff. state ↔ induced fates", "C"), widths = c(0.75, 1.02, 1.03))
row2 <- cards_row(card(p_d, "Persistent donor genes", "D"), card(p_e, "Programmes per donor", "E"),
                  widths = c(0.75, 1.25))
sheet <- header("Donor-specific patterns persist across conditions") / row1 / plot_spacer() / row2 +
  plot_layout(heights = c(0.05, 0.85, 0.015, 0.9))
save_pub(sheet, fig_dir, "fig_6_donor_variation", width = W2, height = 190)
