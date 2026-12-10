# =============================================================================
# fig_s5_control_numbers.R -- Additional file 2, Fig. S5 of the short report
# -----------------------------------------------------------------------------
# Purpose : How many healthy donors? Estimates from the donor variation of
#           this atlas.
#           (a) Healthy variation per cell state expected by the donor model
#               (central 50% / 95%) with the observed donors and patients.
#           (b) False alarms vs number of healthy controls: simulated (line,
#               95% bootstrap band) and observed leave-out rates (points).
#           (c) Detection of a simulated patient shift in the DCN+ matrix
#               state vs number of controls.
#           (d) Gene level: share of genes with 80% power vs donors per group.
#           Reads tables only.
# Inputs  : <results>/07_col2a1_igf1/07_07_{model_check,curves,validation,fit,patient_tail}.csv
#           <results>/06_donor_variation/06_05_{power,bcv_summary}.csv
#           config/state_names.yaml
# Outputs : <results>/figures/fig_s5_control_numbers.{pdf,png,tif}
# Feeds   : Fig S5a-d
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("figures", "helpers", "layout_scrt.R"))
fig_dir <- out_dir("results", "figures")
rd <- function(f) utils::read.csv(file.path(paths$results, if (startsWith(f, "06_")) "06_donor_variation" else "07_col2a1_igf1", f))

cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
SHORT <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
COL   <- vapply(cfg$fates, `[[`, "", "colour")
DON <- paste0("D", 1:4); HIT <- "dcn_matrix"
GREY <- "grey55"; BAND <- "#DDE5E5"
base_theme <- theme_grid() + theme(panel.grid.major.y = element_line(colour = CELL_GRID, linewidth = 0.2),
                                   legend.margin = margin(0, 0, 0, 0), plot.margin = margin(1, 4, 1, 1))

# ---- a: model vs observed, per state ---------------------------------------------------------------
mc <- rd("07_07_model_check.csv")
FAT <- names(SHORT)[names(SHORT) %in% unique(mc$fate)]
yy <- function(f) -match(f, FAT)
md <- unique(mc[, c("fate", "q025", "q25", "q75", "q975")]); md$y <- yy(md$fate)
hd <- mc[mc$kind == "healthy", ]; hd$y <- yy(hd$fate)
pdt <- mc[mc$unit %in% c("P1-chondro", "P2-chondro"), ]; pdt$y <- yy(pdt$fate) + ifelse(grepl("P1", pdt$unit), 0.17, -0.17)
pdt$pat <- sub("-chondro", "", pdt$unit)
tl <- rd("07_07_patient_tail.csv"); tl <- tl[tl$unit %in% c("P1-chondro", "P2-chondro"), ]
tl_lab <- sprintf("Simulated healthy donors with\nat least the patients' share:\n%s",
                  paste(sprintf("%s %.1f%%", sub("-chondro", "", tl$unit), 100 * tl$share_healthy_at_least), collapse = ", "))
pA <- ggplot() +
  geom_rect(data = md, aes(xmin = 100 * q025, xmax = 100 * q975, ymin = y - 0.2, ymax = y + 0.2), fill = BAND) +
  geom_rect(data = md, aes(xmin = 100 * q25, xmax = 100 * q75, ymin = y - 0.2, ymax = y + 0.2), fill = "#A9BDBD") +
  geom_point(data = hd, aes(100 * frac, y, colour = unit), shape = 124, size = 2.6) +
  geom_point(data = pdt, aes(100 * frac, y, shape = pat), fill = INK, colour = INK, size = 1.6) +
  annotate("tile", x = -5, y = yy(FAT), width = 2.4, height = 0.45, fill = COL[FAT]) +
  scale_colour_manual("Healthy donors", values = PAL_DONOR[DON]) +
  scale_shape_manual(expression(bolditalic("COL2A1")), values = c(P1 = 21, P2 = 24)) +
  scale_y_continuous(breaks = yy(FAT), labels = lab_expr(SHORT[FAT]), expand = c(0, 0)) +
  scale_x_continuous("Cells (%)", breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  coord_cartesian(xlim = c(-7, 100), ylim = c(-length(FAT) - 0.6, -0.4), clip = "off") +
  labs(y = NULL, caption = gsub("
", " ", sub("with
", "with ", tl_lab))) + base_theme + legend_below() +
  guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(size = 2.2)),
         shape = guide_legend(order = 2, nrow = 1)) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = CELL_GRID, linewidth = 0.2), legend.box = "vertical",
        legend.key.size = unit(2.4, "mm"), plot.caption = element_text(size = T_S, hjust = 1, family = FONT))
pA <- fix_panel(pA, 52, length(FAT) * 5.2)

# ---- b: false alarms vs number of controls ---------------------------------------------------------
cv <- rd("07_07_curves.csv"); vl <- rd("07_07_validation.csv")
RL <- c(strict = "any difference", rule = "≥ 5 points (Fig. 4)")
fb <- cv[cv$metric == "fa_state" & cv$rule %in% names(RL), ]; fb$r <- factor(RL[fb$rule], RL)
vl$r <- factor(RL[vl$rule], RL)
pB <- ggplot(fb, aes(n, 100 * value)) +
  geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi, group = r), fill = BAND) +
  geom_line(aes(linetype = r), linewidth = 0.45, colour = INK) +
  geom_point(data = vl, aes(k, 100 * observed, shape = r), size = 1.7, colour = INK, fill = "white", stroke = 0.5) +
  scale_linetype_manual("Simulated", values = c("22", "solid")) +
  scale_shape_manual("Observed (leave-out)", values = c(21, 16)) +
  scale_x_continuous("Healthy control donors", breaks = c(1, 4, 10, 15, 20), expand = c(0, 0), limits = c(1, 20)) +
  scale_y_continuous("Cell states called different\nin a further healthy donor (%)", limits = c(0, 100),
                     breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  base_theme + legend_below() + guides(linetype = guide_legend(nrow = 1, order = 2), shape = guide_legend(nrow = 1, order = 1)) +
  theme(legend.box = "vertical", legend.key.width = unit(5, "mm"))
pB <- fix_panel(pB, 42, 34)

# ---- c: detecting a patient shift ------------------------------------------------------------------
pw <- cv[cv$rule == "rule" & grepl("^power_one_", cv$metric), ]
pw$shift <- factor(sprintf("+%s points", sub("power_one_", "", pw$metric)),
                   sprintf("+%s points", sort(unique(as.integer(sub("power_one_", "", pw$metric))), decreasing = TRUE)))
SH <- c("#0E8C8C", "#5FB3B3", "#B5D9D9")
pC <- ggplot(pw, aes(n, 100 * value, colour = shift, fill = shift)) +
  geom_ribbon(data = pw[pw$shift == "+40 points", ], aes(ymin = 100 * lo, ymax = 100 * hi), colour = NA, alpha = 0.3) +
  geom_line(linewidth = 0.5) +
  scale_colour_manual("Simulated patient shift\n(DCN+ matrix)", values = SH) +
  scale_fill_manual("Simulated patient shift\n(DCN+ matrix)", values = SH) +
  scale_x_continuous("Healthy control donors", breaks = c(1, 4, 10, 15, 20), expand = c(0, 0), limits = c(1, 20)) +
  labs(caption = "Band: 95% bootstrap interval for +40 points") +
  scale_y_continuous("Patients detected (%)", limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  base_theme + legend_below() + guides(colour = guide_legend(ncol = 1), fill = "none") +
  theme(legend.key.width = unit(5, "mm"), plot.caption = element_text(size = T_S, hjust = 0, family = FONT))
pC <- fix_panel(pC, 42, 34)

# ---- d: gene level ---------------------------------------------------------------------------------
ep <- rd("06_05_power.csv"); bs <- rd("06_05_bcv_summary.csv")
ep <- ep[ep$alpha == min(ep$alpha[ep$alpha >= 0.05]) & ep$n <= 20, ]
ep$fc <- factor(sprintf("%s-fold", ep$fc), sprintf("%s-fold", sort(unique(ep$fc), decreasing = TRUE)))
FCC <- c("#3E3E3E", "#6E6E6E", "#9E9E9E", "#C8C8C8")
pD <- ggplot(ep, aes(n, 100 * share_genes, colour = fc)) +
  geom_vline(xintercept = 4, colour = GREY, linewidth = 0.3, linetype = "22") +
  geom_line(linewidth = 0.5) +
  annotate("text", x = 4.4, y = 3, label = "this atlas", hjust = 0, vjust = 0, size = gs(T_S), family = FONT) +
  scale_colour_manual("Fold change", values = FCC) +
  scale_x_continuous("Donors per group", breaks = c(2, 4, 10, 15, 20), expand = c(0, 0), limits = c(2, 20)) +
  scale_y_continuous("Genes with 80% power (%)", limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  labs(caption = sprintf("Donor BCV %.2f (residual without donor %.2f); α = 0.05",
                         bs$common_bcv[1], bs$common_bcv[2])) +
  base_theme + legend_below() + guides(colour = guide_legend(nrow = 2)) +
  theme(plot.caption = element_text(size = T_S, hjust = 0, family = FONT), legend.key.width = unit(5, "mm"))
pD <- fix_panel(pD, 42, 34)

# ---- sheet -------------------------------------------------------------------------------------------
fit <- rd("07_07_fit.csv"); s <- fit[fit$term == "sigma", ]
wA <- 84
r1 <- row_mm(list(card2(pA, "Healthy variation expected by the donor model", "a"),
                  card2(pB, "The model reproduces the observed false alarms", "b")), c(wA, rest(wA)))
r2 <- row_mm(list(card2(pC, "Detecting a patient shift", "c"),
                  card2(pD, "Gene expression: power per donor number", "d")), c(wA, rest(wA)))
H <- c(HDR, 82, GUT, 70)
sheet <- sheet_mm(list(header2("Fig. S5  How many healthy donors? Estimates from the donor variation of this atlas"), r1,
                       plot_spacer(), r2), H)
save_pub(sheet, fig_dir, "fig_s5_control_numbers", width = W_SCRT, height = sum(H) + 2)
