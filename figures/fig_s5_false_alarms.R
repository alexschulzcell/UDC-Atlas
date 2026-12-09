# =============================================================================
# fig_s5_false_alarms.R -- Additional file 2, Fig. S5 of the short report
# -----------------------------------------------------------------------------
# Purpose : How many healthy controls does a patient comparison need?
#           (a) False alarms: share of cell states in which a healthy donor is
#               called different from k other healthy donors, observed (with
#               the Fig. 4 rules and without tolerance) and expected without
#               tolerance for exchangeable donors, 2 / (k + 1).
#           (b) Signed distance beyond the healthy range: each healthy donor
#               against the other three, each patient sample against all four.
#           Reads tables only.
# Inputs  : <results>/07_col2a1_igf1/07_06_false_alarm_curve.csv
#           <results>/07_col2a1_igf1/07_06_beyond_range.csv
#           config/state_names.yaml (names, colours, order)
# Outputs : <results>/figures/fig_s5_false_alarms.{pdf,png,tif}
# Feeds   : Fig S5a, b
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("figures", "helpers", "layout_scrt.R"))
fig_dir <- out_dir("results", "figures")

res <- file.path(paths$results, "07_col2a1_igf1")
cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
SHORT <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
DON  <- paste0("D", 1:4)
SAMP <- c(`P1-chondro` = "P1", `P1-chondro-IGF1` = "P1 +IGF1", `P2-chondro` = "P2", `P2-chondro-IGF1` = "P2 +IGF1")
K_SHOW <- 20
LIM <- 75

# ---- a: false alarms vs number of healthy controls -----------------------------------------------
cv <- utils::read.csv(file.path(res, "07_06_false_alarm_curve.csv"))
SER <- c(theory = "Expected, any difference: 2 / (k + 1)", strict = "Observed, any difference",
         rule = "Observed, ≥ 5 points beyond (Fig. 4 rule)")
th <- cv[cv$source == "theory" & cv$k <= K_SHOW, ]; th$ser <- "theory"
em <- cv[cv$source == "empirical" & cv$rule %in% c("strict", "rule"), ]; em$ser <- em$rule
d <- rbind(th[, c("k", "rate_state", "ser")], em[, c("k", "rate_state", "ser")])
d$ser <- factor(d$ser, names(SER), SER); d$pct <- 100 * d$rate_state
mark <- th[th$k %in% c(4, 19), ]
lab_rule <- em[em$rule == "rule", ]
pA <- ggplot(d, aes(k, pct)) +
  geom_line(aes(linetype = ser, colour = ser), linewidth = 0.45) +
  geom_point(data = d[d$ser != SER[["theory"]], ], aes(shape = ser), size = 1.7, fill = "white", colour = INK,
             stroke = 0.5) +
  geom_point(data = mark, aes(k, 100 * rate_state), shape = 21, size = 1.5, fill = "grey55", colour = "grey55") +
  annotate("text", x = mark$k + c(0.6, 0.4), y = 100 * mark$rate_state + c(5, 7), hjust = c(0, 1),
           size = gs(T_S), family = FONT,
           label = sprintf("%d donors: %d%%", mark$k, round(100 * mark$rate_state))) +
  annotate("text", x = lab_rule$k + 0.35, y = 100 * lab_rule$rate_state + 1, hjust = 0, vjust = 0.5,
           size = gs(T_S), family = FONT, label = sprintf("%d%%", round(100 * lab_rule$rate_state))) +
  scale_linetype_manual(NULL, values = c("22", "solid", "solid")) +
  scale_colour_manual(NULL, values = c("grey55", INK, INK)) +
  scale_shape_manual(NULL, values = c(21, 16), drop = FALSE, limits = SER[c("theory", "strict", "rule")][-1]) +
  guides(shape = "none") +
  scale_x_continuous("Healthy control donors (k)", breaks = c(1, 2, 3, 4, 10, 19), limits = c(0.5, K_SHOW + 0.5),
                     expand = c(0, 0)) +
  scale_y_continuous("Cell states in which a healthy\ndonor is called different (%)", limits = c(0, 100),
                     breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  theme_grid() + legend_below() +
  theme(panel.grid.major.y = element_line(colour = CELL_GRID, linewidth = 0.2),
        legend.key.width = unit(5, "mm"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(1, 4, 1, 1))
# the legend shows line + point together: draw the points into the line keys
pA <- pA + geom_point(data = d[0, ], aes(k, pct, colour = ser), inherit.aes = FALSE) +
  guides(linetype = guide_legend(order = 1, ncol = 1),
         colour = guide_legend(order = 1, ncol = 1,
                               override.aes = list(shape = c(NA, 21, 16), size = 1.5, fill = "white")))
pA <- fix_panel(pA, 62, 40)

# ---- b: signed distance beyond the range ---------------------------------------------------------
br <- utils::read.csv(file.path(res, "07_06_beyond_range.csv"))
FAT <- names(SHORT)[names(SHORT) %in% unique(br$fate)]
br$col <- factor(SHORT[br$fate], levels = SHORT[FAT])
br$row <- factor(ifelse(br$kind == "patient", SAMP[br$unit], br$unit), levels = c(DON, SAMP))
br$yb  <- factor(ifelse(br$kind == "patient", "COL2A1 vs all four", "Healthy vs the other three"),
                 levels = c("Healthy vs the other three", "COL2A1 vs all four"))
br$v   <- pmax(pmin(br$signed_pp, LIM), -LIM)
br$lab <- ifelse(br$call, sprintf("%d", round(br$signed_pp)), "")
br$lab <- sub("^-", "−", br$lab)
br$dark <- dark_div(br$v, LIM)
pB <- tile_matrix(br, "col", "row", "v", label = "lab", dark = "dark", yblock = "yb", yblock_labels = "row",
                  x_vertical = TRUE, anchors = NULL)
# block titles: replace the plain text layer by plotmath, so COL2A1 is italic
yl <- pB$layers[[length(pB$layers)]]$data
pB$layers[[length(pB$layers)]] <- NULL
pB <- pB + annotate("text", x = yl$x, y = yl$y, label = gene_pm(levels(br$yb), bold = TRUE), parse = TRUE,
                    hjust = 0, size = gs(T_S), family = FONT, colour = INK)
xB <- unique(pB$data[, c(".x", ".xl")]); xB <- xB[order(xB$.x), ]
pB <- fix_tiles(pB + scale_x_continuous(breaks = xB$.x, labels = lab_expr(as.character(xB$.xl)), expand = c(0, 0)) +
                  scale_fill_div("Beyond the\nrange (points)", LIM,
                                 labels = c(sprintf("−%d", LIM), "0", sprintf("+%d", LIM))))

# ---- sheet (mm) --------------------------------------------------------------------------------------
wA <- 84
r1 <- row_mm(list(card2(pA, "False alarms fall with every added healthy control", "A"),
                  card2(pB, "Healthy and patient deviations from the range", "B")), c(wA, rest(wA)))
H <- c(HDR, 84)
sheet <- sheet_mm(list(header2("Fig. S5  How many healthy controls? False alarms among healthy donors"), r1), H)
save_pub(sheet, fig_dir, "fig_s5_false_alarms", width = W_SCRT, height = sum(H) + 2)
