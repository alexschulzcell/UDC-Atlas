# =============================================================================
# fig_s2_donor_medium_robustness.R -- Additional file 2, Fig. S2 of the short report
# -----------------------------------------------------------------------------
# Purpose : Backs "the donor rivals the medium" (Fig. 1d) and "donor deviations
#           persist across media" (Fig. 3): (a) per-gene variance explained by
#           donor vs medium for all tested genes, with the df-corrected boundary
#           used to call a gene donor-led; (b) share of donor-led genes and
#           (c) same-donor persistence r for four gene sets, with all donors and
#           with each donor left out. Reads tables only.
# Inputs  : <results>/06_donor_variation/06_01_variance_partition.csv.gz
#           <results>/06_donor_variation/06_03_leave_one_donor_out_partition.csv
#           <results>/06_donor_variation/06_03_leave_one_donor_out_persistence.csv
# Outputs : <results>/figures/fig_s2_donor_medium_robustness.{pdf,png,tif}
# Feeds   : Fig S2a-c
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("figures", "helpers", "layout_scrt.R"))
fig_dir <- out_dir("results", "figures")

# ---- a: per-gene donor vs medium fractions ---------------------------------------------------------
vp <- data.table::fread(file.path(paths$results, "06_donor_variation", "06_01_variance_partition.csv.gz"),
                        data.table = FALSE)
part <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_03_leave_one_donor_out_partition.csv"))
led <- part$donor_led[part$left_out == "none" & part$gene_set == "all_tested"]
pA <- ggplot(vp, aes(100 * frac_condition, 100 * frac_donor)) +
  geom_bin_2d(binwidth = c(2.5, 2.5)) +
  # donor-led if fd / 3 df > fc / 2 df  <=>  fd > 1.5 fc  (balanced design, 11 df total)
  annotate("segment", x = 0, xend = 100 / 1.5, y = 0, yend = 100, colour = INK, linewidth = 0.4, linetype = "22") +
  annotate("text", x = 58, y = 97, label = sprintf("Donor-led\n%d%% of genes", round(100 * led)), hjust = 1,
           vjust = 1, size = gs(T_S), family = FONT, lineheight = 0.9) +
  annotate("text", x = 96, y = 50, label = sprintf("Medium-led\n%d%%", round(100 * (1 - led))), hjust = 1,
           size = gs(T_S), family = FONT, lineheight = 0.9) +
  scale_fill_seq(sprintf("Genes per bin (n = %s)", fmt_n(nrow(vp))), limits = c(0, 150), breaks = c(0, 75, 150),
                 bar = "horizontal") +
  scale_x_continuous("Variance explained by medium (%)", limits = c(0, 100), breaks = c(0, 50, 100),
                     expand = c(0, 0)) +
  scale_y_continuous("Variance explained by donor (%)", limits = c(0, 100), breaks = c(0, 50, 100),
                     expand = c(0, 0)) +
  coord_equal(clip = "off") + theme_grid() + legend_below() +
  theme(panel.border = element_rect(colour = CELL_GRID, fill = NA, linewidth = 0.3), plot.margin = margin(1, 5, 1, 1))
pA <- fix_panel(pA, 40)

# ---- b, c: leave one donor out ---------------------------------------------------------------------
SETS <- c(all_tested = "All expressed genes", hvg_original = "Most variable genes",
          hvg_reselected = "Most variable, reselected", responsive = "Medium-responsive genes")
LEFT <- c(none = "None", D1 = "D1", D2 = "D2", D3 = "D3", D4 = "D4")
prep <- function(d, v) {
  d <- d[d$gene_set %in% names(SETS), ]
  d$row <- factor(SETS[d$gene_set], levels = SETS); d$col <- factor(LEFT[d$left_out], levels = LEFT)
  d$block <- factor(ifelse(d$left_out == "none", "All", "Donor left out"), levels = c("All", "Donor left out"))
  d$v <- d[[v]]; d
}
b <- prep(part, "donor_led"); b$v <- 100 * b$v
b$lab <- sprintf("%d", round(b$v)); b$dark <- dark_seq(b$v)
pB <- tile_matrix(b, "col", "row", "v", label = "lab", dark = "dark", xblock = "block") +
  scale_fill_seq("Donor-led (%)", bar = "horizontal") + legend_below()
pB <- fix_tiles(pB)

pers <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_03_leave_one_donor_out_persistence.csv"))
cc <- prep(pers, "same_donor"); cc$lab <- fmt_signed(cc$v); cc$dark <- dark_seq(cc$v, c(0, 1))
pC <- tile_matrix(cc, "col", "row", "v", label = "lab", dark = "dark", xblock = "block") +
  scale_fill_seq("Same-donor r", limits = c(0, 1), bar = "horizontal") + legend_below() +
  theme(axis.text.y = element_blank())
pC <- fix_tiles(pC)

# ---- sheet (mm) --------------------------------------------------------------------------------------
wA <- 56; wB <- 61
r1 <- row_mm(list(card2(pA, "Each gene: donor vs medium", "A"),
                  card2(pB, "Donor-led genes", "B"),
                  card2(pC, "Donor persistence", "C")), c(wA, wB, rest(wA, wB)))
H <- c(HDR, 72)
sheet <- sheet_mm(list(header2("Fig. S2  The donor effect does not depend on one donor or one gene set"), r1), H)
save_pub(sheet, fig_dir, "fig_s2_donor_medium_robustness", width = W_SCRT, height = sum(H) + 2)
