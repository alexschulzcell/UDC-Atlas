# =============================================================================
# fig_4_atlas_yardstick.R -- Figure 4 of the short report
# -----------------------------------------------------------------------------
# Purpose : "A patient difference counts only if it exceeds healthy donor
#           variation." COL2A1 patient cells (P1, P2; chondrogenic medium, no
#           IGF1) projected onto the healthy chondrogenic atlas (no integration)
#           and read against the range of the four healthy donors (held out,
#           transferred labels). Descriptive, n = 2 patients. Reads tables only.
#           IGF1 samples, off-atlas calibration and minor states -> supplement.
#           Layout rules: figures/helpers/layout_scrt.R.
# Inputs  : <results>/07_col2a1_igf1/07_01_reference_umap.csv.gz
#           <results>/07_col2a1_igf1/07_02_patient_off_atlas_cells.csv.gz
#           <results>/07_col2a1_igf1/07_04_fate_composition.csv
#           <results>/07_col2a1_igf1/07_05_single_donor_calls.csv
#           config/state_names.yaml
# Outputs : <results>/figures/fig_4_atlas_yardstick.{pdf,png,tif}
# Feeds   : Fig 4a-c
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("figures", "helpers", "layout_scrt.R"))
fig_dir <- out_dir("results", "figures")

res <- file.path(paths$results, "07_col2a1_igf1")
DON <- paste0("D", 1:4)
cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
COL   <- vapply(cfg$fates, `[[`, "", "colour")
SHORT <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
SAMPLES <- c(P1 = "P1-chondro", P2 = "P2-chondro")                 # main figure: no IGF1
FATES <- c("epithelial_pec_like", "spp1_fxyd2_tubular_like", "thy1_krt19_stromal", "dcn_matrix", "fn1_matrix")
HIT <- "dcn_matrix"
PAT_INK <- "#2E2E2E"; PAT_SHAPE <- c(P1 = 21, P2 = 24)
BAND <- "#DDE5E5"; MUTE <- "#8C8C8C"
txt <- function(x, y, lab, size = gs(T_S), ...) annotate("text", x = x, y = y, label = lab, size = size,
                                                         family = FONT, lineheight = 0.95, ...)

# ---- A: the rule, as a picture -------------------------------------------------------------------
scene <- function(x0, px, beyond, title, sub) {
  dx <- x0 + c(0.6, 1.25, 2.05, 2.6)                                  # four healthy donors
  list(annotate("segment", x = x0, xend = x0 + 4.6, y = 1, yend = 1, colour = RULE, linewidth = 0.3),
       annotate("rect", xmin = min(dx), xmax = max(dx), ymin = 0.82, ymax = 1.18,
                fill = if (beyond) COL[[HIT]] else BAND, alpha = if (beyond) 0.25 else 1),
       annotate("point", x = dx, y = 1, colour = PAL_DONOR[DON], size = 2.4),
       annotate("segment", x = min(dx), xend = max(dx), y = 1.42, yend = 1.42, linewidth = 0.3, colour = INK),
       annotate("segment", x = c(min(dx), max(dx)), xend = c(min(dx), max(dx)), y = 1.42, yend = 1.32,
                linewidth = 0.3, colour = INK),
       txt(mean(range(dx)), 1.62, "healthy variation", size = gs(T_XS)),
       annotate("point", x = x0 + px, y = 1, shape = 23, fill = PAT_INK, colour = PAT_INK, size = 2.6),
       txt(x0 + px, 0.62, "patient", size = gs(T_XS)),
       txt(x0 + 2.3, 2.15, title, fontface = "bold"), txt(x0 + 2.3, 0.22, sub))
}
pA <- ggplot() + coord_cartesian(xlim = c(0, 16), ylim = c(0, 2.4), expand = FALSE) + theme_void() +
  scene(0.3, 1.6, FALSE, "Within healthy variation", "donor difference, not a patient effect") +
  scene(5.6, 4.1, TRUE, "Beyond healthy variation", "a candidate patient-associated change") +
  annotate("rect", xmin = 11.1, xmax = 15.8, ymin = 0.3, ymax = 2.1, fill = "#F1F3F4") +
  txt(13.45, 1.75, "Applied here", fontface = "bold") +
  annotate("text", x = 13.45, y = 1.42, label = gene_pm("COL2A1 patient cells (P1, P2)"), parse = TRUE,
           size = gs(T_S), family = FONT) +
  txt(13.45, 0.9, "projected onto the healthy atlas;\nrange = four healthy donors,\nchondrogenic medium")

# ---- B: the yardstick: five main states, two patients -----------------------------------------------
comp <- utils::read.csv(file.path(res, "07_04_fate_composition.csv"))
comp <- comp[comp$label_set == "transferred" & comp$fate %in% FATES, ]
h <- comp[comp$kind == "healthy", ]
p <- comp[comp$unit %in% SAMPLES, ]; p$pat <- names(SAMPLES)[match(p$unit, SAMPLES)]
sc <- utils::read.csv(file.path(paths$results, "07_col2a1_igf1", "07_05_single_donor_calls.csv"))
sc <- sc[sc$sample %in% SAMPLES & sc$fate %in% FATES, ]
beyond <- sc[sc$reference == "range", ]
p$beyond <- beyond$different[match(paste(p$unit, p$fate), paste(beyond$sample, beyond$fate))]
yy <- function(f) -match(f, FATES)
rg <- data.frame(fate = FATES, lo = tapply(h$frac, h$fate, min)[FATES], hi = tapply(h$frac, h$fate, max)[FATES])
rg$y <- yy(rg$fate); h$y <- yy(h$fate)
p$y <- yy(p$fate) + ifelse(p$pat == "P1", 0.18, -0.18)
hit_y <- yy(HIT)
lab_col <- rep(INK, length(FATES))                                 # all text black; the hit is bold
pB <- ggplot() +
  annotate("rect", xmin = -9, xmax = 100, ymin = hit_y - 0.5, ymax = hit_y + 0.5, fill = COL[[HIT]], alpha = 0.08) +
  geom_rect(data = rg, aes(xmin = 100 * lo, xmax = 100 * hi, ymin = y - 0.22, ymax = y + 0.22),
            fill = ifelse(rg$fate == HIT, COL[[HIT]], BAND), alpha = ifelse(rg$fate == HIT, 0.3, 1)) +
  geom_point(data = h, aes(100 * frac, y, colour = unit), shape = 124, size = 2.6) +
  geom_point(data = p, aes(100 * frac, y, shape = pat, fill = beyond), colour = PAT_INK, size = 2, stroke = 0.5) +
  annotate("tile", x = -6, y = yy(FATES), width = 2.8, height = 0.5, fill = COL[FATES]) +
  scale_colour_manual(values = PAL_DONOR[DON], name = "Healthy donors") +
  scale_shape_manual(values = PAT_SHAPE, name = expression(bolditalic("COL2A1"))) +
  scale_fill_manual(values = c(`TRUE` = PAT_INK, `FALSE` = "white"), breaks = c("TRUE", "FALSE"),
                    labels = c("beyond range", "within range"), name = NULL) +
  scale_y_continuous(breaks = yy(FATES), labels = parse(text = mapply(gene_pm, SHORT[FATES], FATES == HIT)),
                     expand = c(0, 0)) +
  scale_x_continuous("Cells (%)", breaks = c(0, 50, 100), expand = c(0, 0)) +
  coord_cartesian(xlim = c(-8, 100), ylim = c(-length(FATES) - 0.6, -0.25), clip = "off") +
  labs(y = NULL) + theme_grid() +
  guides(colour = guide_legend(order = 1, ncol = 2, override.aes = list(size = 2.2)),
         shape = guide_legend(order = 2, ncol = 1, override.aes = list(size = 1.8, fill = PAT_INK)),
         fill = guide_legend(order = 3, ncol = 1, override.aes = list(shape = 21, size = 1.8))) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(colour = lab_col, face = ifelse(FATES == HIT, "bold", "plain")),
        legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(3, "mm"),
        legend.key.size = unit(2.6, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.title = element_text(size = T_S, face = "bold"),
        panel.grid.major.x = element_line(colour = CELL_GRID, linewidth = 0.2))
pB <- fix_panel(pB, 58, length(FATES) * 6.6)

# ---- C: which control you pick changes the answer (per patient x state: call vs each single donor and vs all four)
REFS <- c(D1 = "D1", D2 = "D2", D3 = "D3", D4 = "D4", range = "All\nfour")
GREY <- "#A6A6A6"
cc <- sc[sc$reference %in% names(REFS), ]
rng <- sc[sc$reference == "range", c("sample", "fate", "different")]
cc <- merge(cc, rng, by = c("sample", "fate"), suffixes = c("", "_range"))
cc$pat <- names(SAMPLES)[match(cc$sample, SAMPLES)]
cc$x <- match(cc$reference, names(REFS)) + ifelse(cc$reference == "range", 0.35, 0) +   # gap before "All four"
  (match(cc$pat, names(SAMPLES)) - 1) * (length(REFS) + 1.35)
cc$y <- yy(cc$fate)
cc$sym <- ifelse(!cc$different, "", ifelse(cc$direction == "higher", "▲", "▼"))
# black = also beyond all four donors; grey = single-donor call inside healthy variation
cc$tone <- ifelse(cc$different & cc$different_range, "real", ifelse(cc$different, "spurious", "none"))
miss <- cc[!cc$different & cc$different_range & cc$reference != "range", ]
xs <- unique(cc[, c("x", "reference", "pat")]); pat_x <- tapply(xs$x, xs$pat, mean)
fr <- cc[cc$reference == "range", ]
nF <- length(FATES)
pE <- ggplot(cc) +
  geom_tile(aes(x, y), fill = "white", colour = CELL_GRID, linewidth = 0.4, width = 0.95, height = 0.95) +
  geom_tile(data = cc[cc$tone == "real", ], aes(x, y), fill = COL[[HIT]], alpha = 0.12, colour = NA,
            width = 0.9, height = 0.9) +
  annotate("rect", xmin = unique(fr$x) - 0.5, xmax = unique(fr$x) + 0.5, ymin = -nF - 0.5, ymax = -0.5,
           fill = NA, colour = INK, linewidth = 0.5) +
  geom_text(aes(x, y, label = sym, colour = tone), size = gs(7), family = FONT) +
  geom_text(data = miss, aes(x, y), label = "–", colour = INK, size = gs(8), family = FONT) +
  annotate("text", x = pat_x, y = -0.1, label = names(pat_x), fontface = "bold", size = gs(T_S), family = FONT) +
  annotate("text", x = xs$x, y = -nF - 0.85, label = REFS[xs$reference], vjust = 1, lineheight = 0.85,
           size = gs(T_S), family = FONT, fontface = ifelse(xs$reference == "range", "bold", "plain"),
           colour = ifelse(xs$reference == "range", INK, PAL_DONOR[xs$reference])) +
  annotate("text", x = mean(range(xs$x)), y = -nF - 2.6, label = "Healthy control used", size = gs(T_S),
           family = FONT) +
  annotate("text", x = -4.6, y = -nF - 3.8, hjust = 0, size = gs(T_S), family = FONT,
           label = "▲▼ more / fewer cells than the control;  – missed") +
  annotate("text", x = -4.6, y = -nF - 4.7, hjust = 0, size = gs(T_S), family = FONT, colour = INK,
           label = "▲") +
  annotate("text", x = -3.7, y = -nF - 4.7, hjust = 0, size = gs(T_S), family = FONT,
           label = "also beyond all four donors (patient-associated)") +
  annotate("text", x = -4.6, y = -nF - 5.6, hjust = 0, size = gs(T_S), family = FONT, colour = GREY,
           label = "▲") +
  annotate("text", x = -3.7, y = -nF - 5.6, hjust = 0, size = gs(T_S), family = FONT,
           label = "within healthy variation (donor difference)") +
  scale_colour_manual(values = c(real = INK, spurious = GREY, none = INK), guide = "none") +
  scale_y_continuous(breaks = yy(FATES), labels = parse(text = mapply(gene_pm, SHORT[FATES], FATES == HIT)),
                     expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  coord_equal(xlim = c(0.5, max(xs$x) + 0.5), ylim = c(-nF - 6.0, 0.4), clip = "off") +
  theme_void() +
  theme(axis.text.y = element_text(size = T_S, family = FONT, hjust = 1, margin = margin(r = 2),
                                   face = ifelse(FATES == HIT, "bold", "plain")),
        plot.margin = margin(1, 2, 1, 2))
pE <- fix_panel(pE, max(xs$x) * 3.6, (nF + 6.4) * 3.6)

# ---- sheet (mm) -----------------------------------------------------------------------------------
r1 <- row_mm(list(card2(pA, "The rule", "A")), W_SCRT)
wB <- 88
r2 <- row_mm(list(card2(pB, "DCN+ matrix exceeds the healthy range in both patients", "B"),
                  card2(pE, "Which control you pick changes the answer", "C")), c(wB, rest(wB)))
H <- c(HDR, 30, HDR, 68)
sheet <- sheet_mm(list(header2("A patient difference counts only if it exceeds healthy donor variation"), r1,
                       header2("COL2A1 patient cells read against four healthy donors"), r2), H)
save_pub(sheet, fig_dir, "fig_4_atlas_yardstick", width = W_SCRT, height = sum(H) + 2)
