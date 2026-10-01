# =============================================================================
# fig_s2_genotype.R -- Supplementary Figure S2: genotype-based sample identity (DRAFT, grid style)
# -----------------------------------------------------------------------------
# Inputs  : <results>/01_qc/01_09_genotype_{assignment,concordance,calls_by_depth}.csv
# Outputs : <results>/figures/fig_s2_genotype.{pdf,png}
# Panels  : A  atlas libraries: genotype clusters (vireo, blind to labels) vs OCM sample labels
#           B  patient library: the same, two individuals in four samples
#           C  pseudobulk genotype concordance between all 16 samples; framed = same individual
#           D  cells not matching their label, by RNA content (UMI quartile within library)
# =============================================================================

source(here::here("figures", "helpers", "qc_panels.R"))

g_assign <- utils::read.csv(file.path(res, "01_09_genotype_assignment.csv"))
g_conc   <- utils::read.csv(file.path(res, "01_09_genotype_concordance.csv"))
g_depth  <- utils::read.csv(file.path(res, "01_09_genotype_calls_by_depth.csv"))

ATLAS <- sprintf("D%d", 1:4); PAT <- c("P1", "P2"); IND <- c(ATLAS, PAT)
CALL_SHORT <- c(doublet = "Mix", unassigned = "?")          # columns next to the clusters
lib_short <- c(atlas_undiff = "Undiff.", atlas_chondro = "Chondro.", atlas_osteo = "Osteo.",
               col2a1_run = "COL2A1")
pct_label <- function(v, from = 10) ifelse(!is.na(v) & v >= from, sprintf("%.0f", v), "")

# ---- A, B: genotype clusters vs sample labels (cells after QC) ------------------------

ga <- g_assign[g_assign$cells == "final", ]
ga$cl <- ifelse(ga$cluster %in% names(CALL_SHORT), CALL_SHORT[ga$cluster], ga$cluster)
ga$label <- pct_label(ga$pct); ga$dark <- dark_seq(ga$pct)

a <- ga[ga$library != "col2a1_run", ]
a$lib <- factor(lib_short[a$library], levels = lib_short[1:3])
a$cl  <- factor(a$cl, levels = c(ATLAS, CALL_SHORT))
a$row <- factor(a$donor, levels = ATLAS)
p_clusters <- tile_matrix(a, "cl", "row", "pct", label = "label", dark = "dark", xblock = "lib",
                          anchors = PAL_DONOR[ATLAS], complete = TRUE, x_vertical = FALSE) +
  scale_fill_seq("% of the\nsample's cells")

b <- ga[ga$library == "col2a1_run", ]
pat_ids <- c("P1-chondro", "P1-chondro-IGF1", "P2-chondro", "P2-chondro-IGF1")
b$lib <- factor("COL2A1")
b$cl  <- factor(b$cl, levels = c(PAT, CALL_SHORT))
b$row <- factor(lab_of(b$sample_id, "patient_samples"), levels = lab_of(pat_ids, "patient_samples"))
p_clusters_pat <- tile_matrix(b, "cl", "row", "pct", label = "label", dark = "dark", xblock = "lib",
                              complete = TRUE, x_vertical = FALSE,
                              anchors = stats::setNames(PAL_DONOR[c("P1", "P1", "P2", "P2")], levels(b$row))) +
  scale_fill_seq("% of the\nsample's cells") + theme(legend.position = "none")

# ---- C: pseudobulk genotype concordance, all samples ----------------------------------

ss_f <- read_sample_sheet()
cond_letter <- function(s) {
  x <- ss_f[match(s, ss_f$sample_id), ]
  l <- unname(unlist(LABELS$conditions$letter)[x$condition])
  ifelse(x$treatment == "none", l, paste0(l, "+I"))
}
cc <- rbind(g_conc, transform(g_conc, sample_a = sample_b, sample_b = sample_a,
                              donor_a = donor_b, donor_b = donor_a))
# diagonal: a sample against itself is identical by definition (not in the table, was drawn white)
self <- unique(cc[, c("sample_a", "donor_a")])
cc <- rbind(cc, data.frame(sample_a = self$sample_a, sample_b = self$sample_a, n_shared = NA,
                           n_informative = NA, nonref_concordance = 1, concordance = 1,
                           donor_a = self$donor_a, donor_b = self$donor_a, same_individual = TRUE))
lev_c <- c("U", "C", "O", "C+I")
cc$xa <- factor(cond_letter(cc$sample_a), levels = lev_c)
cc$xb <- factor(cond_letter(cc$sample_b), levels = lev_c)
cc$da <- factor(cc$donor_a, levels = IND); cc$db <- factor(cc$donor_b, levels = IND)
cc$pct <- 100 * cc$nonref_concordance
cc$label <- ifelse(cc$sample_a == cc$sample_b, "", sprintf("%.0f", cc$pct))   # self: filled, no number
cc$dark <- dark_seq(cc$pct)
p_conc <- tile_matrix(cc, "xa", "xb", "pct", label = "label", dark = "dark", xblock = "da",
                      yblock = "db", yblock_labels = "side", complete = TRUE, x_vertical = TRUE) +
  scale_fill_seq("Non-reference concordance (%)", bar = "horizontal") + legend_below() +
  theme(plot.margin = margin(1, 6, 1, 8))
frs <- do.call(rbind, lapply(split(p_conc$data, p_conc$data$da), function(z) {
  z <- z[!is.na(z$db) & z$db == z$da[1], ]
  data.frame(xmin = min(z$.x) - 0.5, xmax = max(z$.x) + 0.5, ymin = min(z$.y) - 0.5, ymax = max(z$.y) + 0.5)
}))
p_conc <- p_conc + annotate("rect", xmin = frs$xmin, xmax = frs$xmax, ymin = frs$ymin, ymax = frs$ymax,
                            fill = NA, colour = INK, linewidth = 0.35)

# ---- D: off-label calls by RNA content --------------------------------------------------

DEV <- c(`other individual` = "Other individual", doublet = "Mixed genotype", unassigned = "Unassigned")
d <- g_depth[g_depth$call %in% names(DEV), ]
q <- unique(g_depth[, c("library", "umi_quartile", "quartile_median_umi")])
grid_d <- merge(q, data.frame(call = names(DEV)), by = NULL)
d <- merge(grid_d, d[, c("library", "umi_quartile", "call", "pct")], all.x = TRUE)
d$pct[is.na(d$pct)] <- 0
d$lib <- factor(lib_short[d$library], levels = lib_short)
d$row <- factor(d$umi_quartile, levels = paste0("Q", 1:4))
d$col <- factor(DEV[d$call], levels = DEV)
d$label <- pct_label(d$pct, from = 1); d$dark <- dark_seq(d$pct, c(0, 20))
p_depth <- tile_matrix(d, "col", "row", "pct", label = "label", dark = "dark", yblock = "lib",
                       yblock_labels = "row", x_vertical = TRUE) +
  scale_fill_seq("% of cells in quartile", limits = c(0, 20), breaks = c(0, 10, 20), bar = "horizontal") +
  legend_below()
pos <- unique(p_depth$data[, c("lib", "row", ".y", "quartile_median_umi")])
x_umi <- max(p_depth$data$.x) + 0.7
p_depth <- p_depth +
  annotate("text", x = x_umi, y = pos$.y, label = formatC(pos$quartile_median_umi, format = "d", big.mark = ","),
           hjust = 0, size = gs(T_XS), family = FONT, colour = INK) +
  annotate("text", x = x_umi, y = max(pos$.y) + 1, label = "Median UMIs", hjust = 0,
           size = gs(T_XS), family = FONT, colour = INK) +
  theme(plot.margin = margin(1, 30, 1, 1))

# ---- layout -------------------------------------------------------------------------------

row1 <- cards_row(card(p_clusters, "Genotype clusters vs. sample labels (atlas)", "A"),
                  card(p_clusters_pat, "Patients", "B"), widths = c(2.6, 1))
row2 <- cards_row(card(p_conc, "Genotype concordance between samples", "C"),
                  card(p_depth, "Off-label calls by RNA content", "D"), widths = c(2.1, 1))
sheet <- header("Genotype-based sample identity") / row1 / plot_spacer() / row2 +
  plot_layout(heights = c(0.04, 0.5, 0.012, 1.3))
save_pub(sheet, fig_dir, "fig_s2_genotype", width = W2, height = 175)
