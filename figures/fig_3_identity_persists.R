# =============================================================================
# fig_3_identity_persists.R -- Figure 3 of the short report
# -----------------------------------------------------------------------------
# Purpose : "Donor identity persists while media add a shared matrix programme".
#           Row 1: a donor's deviation from the others is kept in every medium, and
#           each donor keeps its own family of cell states in every medium (this
#           also introduces the induced states used in Fig. 4).
#           Row 2: what both media add on top (condition-associated; medium and run
#           coincide). Reads tables only. Layout rules: figures/helpers/layout_scrt.R.
# Inputs  : <results>/06_donor_variation/06_01_deviation_correlation.csv
#           <results>/06_donor_variation/06_01_deviation_persistence.csv
#           <results>/06_donor_variation/06_01_fate_composition.csv
#           <results>/06_donor_variation/06_03_leave_one_donor_out_persistence.csv
#           <results>/05_dynamics/05_03_inducer_response_genes.csv
#           <results>/05_dynamics/05_03_inducer_response_set_median.csv
#           <results>/05_dynamics/05_02_response_summary.csv
#           config/state_names.yaml, config/labels.yaml
# Outputs : <results>/figures/fig_3_identity_persists.{pdf,png,tif}
# Feeds   : Fig 3a-d
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("figures", "helpers", "layout_scrt.R"))
fig_dir <- out_dir("results", "figures")

DON <- paste0("D", 1:4)
MEDS <- c(undiff = "E", chondro = "C", osteo = "O")
cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
COL   <- vapply(cfg$fates, `[[`, "", "colour")
SHORT <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
units <- as.vector(t(outer(DON, names(MEDS), paste, sep = "|")))
ypos  <- function(u) { d <- match(sub("\\|.*", "", u), DON); m <- match(sub(".*\\|", "", u), names(MEDS))
  -(3 * (d - 1) + m + 0.5 * (d - 1)) }
YLIM <- c(-14, 0.6)                                  # same row grid in A and B

ps <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_01_deviation_persistence.csv"))
ps <- ps[ps$gene_set == "hvg", ]
r_same <- stats::median(ps$r[grepl("^same", ps$comparison)])
lp <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_03_leave_one_donor_out_persistence.csv"))
lp <- lp[lp$left_out %in% DON & lp$gene_set == "hvg_original", ]

# ---- A: correlation of each donor's deviation across media (most variable genes) ---------------
dc <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_01_deviation_correlation.csv"))
dc <- dc[dc$gene_set == "hvg" & dc$unit_a %in% units & dc$unit_b %in% units, ]
dc$xl <- factor(MEDS[sub(".*\\|", "", dc$unit_b)], levels = MEDS)
dc$yl <- factor(MEDS[sub(".*\\|", "", dc$unit_a)], levels = MEDS)
dc$xb <- factor(sub("\\|.*", "", dc$unit_b), levels = DON)
dc$yb <- factor(sub("\\|.*", "", dc$unit_a), levels = DON)
dc$r[dc$unit_a == dc$unit_b] <- NA                                   # self-correlation: grey
pA <- tile_matrix(dc, "xl", "yl", "r", xblock = "xb", yblock = "yb", yblock_labels = "none") +
  scale_fill_div("Correlation (r)", 1, bar = "horizontal", na.value = SOFT) + legend_below() +
  labs(caption = sprintf("Same donor, other medium: median r = %.2f\n(%.2f to %.2f with any one donor left out)",
                         r_same, min(lp$same_donor), max(lp$same_donor))) +
  theme(plot.caption = element_text(size = T_S, hjust = 0.5, family = FONT, margin = margin(t = 2)))
ydon <- stats::aggregate(.y ~ yb, data = pA$data, FUN = mean)
pA <- pA + annotate("text", x = pA$coordinates$limits$x[1] - 1.4, y = ydon$.y, label = as.character(ydon$yb),
                    hjust = 1, fontface = "bold", colour = PAL_DONOR[as.character(ydon$yb)], size = gs(T_S),
                    family = FONT) + theme(plot.margin = margin(8, 6, 6, 18))
# frame the same-donor 3 x 3 blocks
fb <- do.call(rbind, lapply(DON, function(d) { z <- pA$data[pA$data$.xb == d & pA$data$.yb == d, ]
  data.frame(x0 = min(z$.x) - 0.5, x1 = max(z$.x) + 0.5, y0 = min(z$.y) - 0.5, y1 = max(z$.y) + 0.5) }))
pA <- pA + annotate("rect", xmin = fb$x0, xmax = fb$x1, ymin = fb$y0, ymax = fb$y1, fill = NA, colour = INK,
                    linewidth = 0.4)
pA <- fix_tiles(pA)


# ---- B: the cell states of each donor in every medium (introduces the induced states) -----------
co <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_01_fate_composition.csv"))
co <- co[co$fate_class == "fate", ]
st <- intersect(names(cfg$fates), names(which(tapply(co$frac_of_donor, co$fate, max) >= 0.05)))
co$state <- ifelse(co$fate %in% st, co$fate, "other")
co <- aggregate(frac_of_donor ~ donor + condition + state, co, sum)
rest_ <- aggregate(frac_of_donor ~ donor + condition, co, function(v) 1 - sum(v))   # cycling, stress, low-complexity
rest_$state <- "other"; co <- aggregate(frac_of_donor ~ donor + condition + state, rbind(co, rest_), sum)
co$unit <- paste(co$donor, co$condition, sep = "|"); co$y <- ypos(co$unit)
co$state <- factor(co$state, levels = rev(c(st, "other")))
co <- co[order(co$y, co$state), ]
co$xmax <- ave(100 * co$frac_of_donor, co$unit, FUN = cumsum); co$xmin <- co$xmax - 100 * co$frac_of_donor
co$lab <- ifelse(100 * co$frac_of_donor >= 15 & co$state != "other", round(100 * co$frac_of_donor), "")
pal_b <- c(COL[st], other = "#E4E4E4")
co$tc <- ifelse(dark_colour(pal_b[as.character(co$state)]), "white", "black")
yb <- data.frame(d = DON, y = ypos(paste(DON, "chondro", sep = "|")))
pB <- ggplot(co) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.45, ymax = y + 0.45, fill = state), colour = "white",
            linewidth = 0.3) +
  geom_text(aes((xmin + xmax) / 2, y, label = lab, colour = tc), size = gs(T_XS), family = FONT) +
  annotate("text", x = -11, y = yb$y, label = yb$d, fontface = "bold", colour = PAL_DONOR[DON], size = gs(T_S),
           family = FONT, hjust = 1) +
  scale_colour_identity() +
  scale_fill_manual(values = pal_b, labels = lab_expr(c(SHORT[st], "Other")), breaks = c(st, "other"),
                    name = "Cell state") +
  scale_y_continuous(breaks = ypos(units), labels = unname(MEDS[sub(".*[|]", "", units)]), expand = c(0, 0)) +
  scale_x_continuous("Cells (%)", breaks = c(0, 50, 100), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 100), ylim = YLIM, clip = "off") + labs(y = NULL) + theme_grid() +
  guides(fill = guide_legend(ncol = 1, title.position = "top")) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "right",
        legend.key.size = unit(2.6, "mm"), plot.margin = margin(1, 4, 1, 26))
pB <- fix_panel(pB, 42, diff(YLIM) * TILE)

# ---- C: the media's signals arrive (canonical response genes, cited sets) ---------------------------
# genes named in the sources of 02_references/gene_sets/inducer_response.yaml (Reddy 2009; Massague 2012)
GC <- c("FKBP5", "TSC22D3", "ZBTB16", "PER1"); TG <- c("SERPINE1", "SMAD7", "SKIL"); MX <- c("DCN", "LUM")
ir <- utils::read.csv(file.path(paths$results, "05_dynamics", "05_03_inducer_response_genes.csv"))
ir <- ir[(ir$set == "glucocorticoid_response" & ir$gene %in% GC) | (ir$set == "tgfb_response" & ir$gene %in% TG) |
            (ir$set == "fibrous_matrix" & ir$gene %in% MX), c("set", "gene", "donor", "medium", "log2fc")]
# first column of each block: median over the whole set (all genes, not only the examples shown)
MED <- "Set median"
sm <- utils::read.csv(file.path(paths$results, "05_dynamics", "05_03_inducer_response_set_median.csv"))
sm <- sm[sm$set %in% c("glucocorticoid_response", "tgfb_response", "fibrous_matrix"), ]
sm$gene <- MED
ir <- rbind(sm[, c("set", "gene", "donor", "medium", "log2fc")], ir)
ir$gene <- factor(ir$gene, levels = c(MED, GC, TG, MX))
BLK <- c(glucocorticoid_response = "Glucocorticoid", tgfb_response = "TGF-β", fibrous_matrix = "Matrix")
ir$block <- factor(BLK[ir$set], levels = BLK)
ir$yl <- factor(MEDS[ir$medium], levels = MEDS[c("chondro", "osteo")]); ir$yb <- factor(ir$donor, levels = DON)
ir$lab <- formatC(ir$log2fc, format = "f", digits = 1); ir$dark <- abs(ir$log2fc) >= 2.4
pC <- tile_matrix(ir, "gene", "yl", "log2fc", label = "lab", dark = "dark", xblock = "block", yblock = "yb",
                  yblock_labels = "none", x_vertical = TRUE) +
  scale_fill_div("log2 change vs.
expansion", 4)
sx <- pC$scales$get_scales("x")
xl <- sx$labels
pC <- suppressMessages(pC + scale_x_continuous(breaks = sx$breaks, expand = c(0, 0),
  labels = parse(text = ifelse(xl == MED, "bold('Set median')", paste0("italic(", xl, ")")))))
ydC <- stats::aggregate(.y ~ yb, data = pC$data, FUN = mean)
pC <- fix_tiles(pC + annotate("text", x = pC$coordinates$limits$x[1] - 1.4, y = ydC$.y, label = as.character(ydC$yb),
                              hjust = 1, fontface = "bold", colour = PAL_DONOR[as.character(ydC$yb)],
                              size = gs(T_S), family = FONT) + theme(plot.margin = margin(1, 6, 1, 30)))

# ---- D: genes that respond, and how consistently across the four donors --------------------------
rs <- utils::read.csv(file.path(paths$results, "05_dynamics", "05_02_response_summary.csv"))
CLS <- c("shared up" = "Both media, up", "shared down" = "Both media, down",
         "chondro-specific up" = "Chondro. only, up", "chondro-specific down" = "Chondro. only, down",
         "osteo-specific up" = "Osteo. only, up", "osteo-specific down" = "Osteo. only, down")
rs <- rs[rs$class %in% names(CLS), ]
rs$row <- factor(CLS[rs$class], levels = rev(CLS))
rs$grp <- ifelse(grepl("^shared", rs$class), "shared", ifelse(grepl("^chondro", rs$class), "chondro", "osteo"))
fillD <- c(shared = "#4A5560", chondro = PAL_CONDITION[["chondro"]], osteo = PAL_CONDITION[["osteo"]])
pD <- ggplot(rs, aes(Freq, row, fill = grp)) +
  geom_col(width = 0.7, aes(alpha = grepl("up$", class))) +
  geom_text(aes(label = sprintf("%s  (%d%%)", fmt_n(Freq), round(100 * consistent_4_of_4))),
            hjust = 0, nudge_x = 15, size = gs(T_S), family = FONT) +
  scale_fill_manual(values = fillD, guide = "none") + scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.55), guide = "none") +
  scale_x_continuous("Genes (in brackets: same
direction in all four donors)", limits = c(0, 1150), breaks = c(0, 400, 800), expand = c(0, 0)) +
  labs(y = NULL) + theme_grid() +
  theme(plot.caption = element_text(size = T_S, hjust = 0.5, family = FONT, margin = margin(t = 2))) + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
pD <- fix_panel(pD, 38, 11 * TILE)

# ---- sheet (mm) -----------------------------------------------------------------------------------
wA <- 76
r1 <- row_mm(list(card2(pA, "Each donor's fingerprint persists across media", "A"),
                  card2(pB, "States change, each donor's mix stays distinct", "B")), c(wA, rest(wA)))
wC <- 94
r2 <- row_mm(list(card2(pC, "Every donor responds to both media", "C"),
                  card2(pD, "Most responses are shared by all four donors", "D")), c(wC, rest(wC)))
H <- c(HDR, 90, HDR, 70)
sheet <- sheet_mm(list(header2("Each donor keeps its identity in every medium"), r1,
                       header2("On top, all four donors share the media's response"), r2), H)
save_pub(sheet, fig_dir, "fig_3_identity_persists", width = W_SCRT, height = sum(H) + 2)
