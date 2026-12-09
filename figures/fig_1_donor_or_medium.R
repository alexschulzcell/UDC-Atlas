# =============================================================================
# fig_1_donor_or_medium.R -- Figure 1 of the short report
# -----------------------------------------------------------------------------
# Purpose : "Donor or medium?" Design, an uncorrected overview of the 12 donor x
#           medium profiles (PCA), and the share of genes led by donor vs medium
#           with its leave-one-donor-out range. Reads tables only.
# Inputs  : <results>/06_donor_variation/06_04_pseudobulk_pca{,_variance}.csv
#           <results>/06_donor_variation/06_02_gene_dominance_summary.csv
#           <results>/06_donor_variation/06_03_leave_one_donor_out_partition.csv
# Outputs : <results>/figures/fig_1_donor_or_medium.{pdf,png,tif}
# Feeds   : Fig 1a-d
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("figures", "helpers", "layout_scrt.R"))
fig_dir <- out_dir("results", "figures")

DON <- paste0("D", 1:4)
MED <- c(undiff = "Expansion", chondro = "Chondrogenic induction", osteo = "Osteogenic induction")
MED_SHAPE <- c(undiff = 21, chondro = 24, osteo = 22)
COL_DON_LED <- "#3D4752"; COL_MED_LED <- "#D3D8DD"
txt <- function(x, y, lab, ...) annotate("text", x = x, y = y, label = lab, size = gs(T_S), family = FONT,
                                         lineheight = 0.95, ...)

# ---- A: design -------------------------------------------------------------------------------------
person <- function(x, y, col, s = 1) {
  th <- seq(0, pi, length.out = 30)
  list(annotate("polygon", x = x + 0.2 * s * cos(th), y = y - 0.34 * s + 0.22 * s * sin(th), fill = col),
       annotate("point", x = x, y = y, colour = col, size = 2.7 * s))
}
dish <- function(x, y, col) {
  th <- seq(0, 2 * pi, length.out = 60)
  list(annotate("polygon", x = x + 0.42 * cos(th), y = y - 0.06 + 0.15 * sin(th), fill = col, alpha = 0.35),
       annotate("polygon", x = x + 0.42 * cos(th), y = y + 0.06 + 0.15 * sin(th), fill = "white",
                colour = col, linewidth = 0.5),
       annotate("point", x = x + c(-0.18, 0.02, 0.2, -0.06, 0.12), y = y + 0.06 + c(0.03, 0.06, -0.02, -0.05, 0.03),
                colour = col, size = 0.75))
}
arr <- function(x0, x1, y = 2.0) annotate("segment", x = x0, xend = x1, y = y, yend = y, linewidth = 0.4,
                                          colour = RULE, arrow = arrow(length = unit(1.2, "mm"), type = "closed"))
hd <- function(x, lab) txt(x, 3.62, lab, fontface = "bold", vjust = 0.5)

dy <- c(2.95, 2.3, 1.65, 1.0); my <- c(2.75, 2.0, 1.25)
pA <- ggplot() + coord_cartesian(xlim = c(0, 12), ylim = c(0.55, 3.95), expand = FALSE) + theme_void() +
  hd(0.95, "4 healthy donors") + hd(3.55, "3 media, 14 days") +
  hd(7.15, "scRNA-seq: 4 donors\npooled in each run") + hd(10.375, "Two comparisons") +
  arr(1.75, 2.3) + arr(5.55, 6.0) + arr(8.3, 8.7)
for (i in 1:4) pA <- pA + person(0.7, dy[i], PAL_DONOR[[DON[i]]], 0.9) +
  txt(1.05, dy[i] - 0.12, DON[i], hjust = 0, fontface = "bold")
for (i in 1:3) pA <- pA + dish(2.85, my[i], PAL_CONDITION[[i]]) +
  annotate("point", x = 3.5, y = my[i] + 0.04, shape = MED_SHAPE[[i]], fill = "#7F7F7F", colour = "white", size = 2, stroke = 0.3) +
  txt(3.68, my[i] + 0.04, MED[[i]], hjust = 0) +
  annotate("rect", xmin = 6.25, xmax = 8.05, ymin = my[i] - 0.27, ymax = my[i] + 0.27,
           fill = PAL_CONDITION[[i]], alpha = 0.14) +
  annotate("rect", xmin = 6.25, xmax = 6.32, ymin = my[i] - 0.27, ymax = my[i] + 0.27, fill = PAL_CONDITION[[i]]) +
  annotate("point", x = 6.62 + 0.42 * (0:3), y = my[i], colour = PAL_DONOR[DON], size = 2.4)
# the two comparisons: donor within a run (batch-free), medium between runs (medium = run)
cmp <- function(y, title, sub) list(
  annotate("rect", xmin = 8.95, xmax = 11.8, ymin = y - 0.42, ymax = y + 0.42, fill = SOFT),
  txt(10.375, y + 0.17, title, fontface = "bold"), txt(10.375, y - 0.17, sub))
pA <- pA + cmp(2.55, "Donor: within each run", "free of run effects") +
  cmp(1.45, "Medium: between runs", "medium and run coincide")

# ---- B, C: uncorrected PCA of the 12 donor x medium profiles --------------------------------------
pc <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_04_pseudobulk_pca.csv"))
ve <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_04_pseudobulk_pca_variance.csv"))
pc$donor <- factor(pc$donor, levels = DON); pc$medium <- factor(pc$medium, levels = names(MED))
axl <- function(k) sprintf("PC%d (%d%%)", k, round(100 * ve$frac[k]))
h <- 0.56 * max(diff(range(pc$PC1)), diff(range(pc$PC2)), diff(range(pc$PC3)))
lim_ <- function(v) mean(range(v)) + c(-h, h)
P_SIZE <- 33                                                         # square PCA panels (mm)
pca_base <- function(y) {
  ggplot(pc, aes(PC1, .data[[y]])) +
    scale_shape_manual(values = MED_SHAPE, labels = MED, name = NULL) +
    scale_fill_manual(values = PAL_DONOR[DON], guide = "none") +
    scale_x_continuous(axl(1), breaks = NULL) +
    scale_y_continuous(axl(as.integer(sub("PC", "", y))), breaks = NULL) +
    coord_equal(xlim = lim_(pc$PC1), ylim = lim_(pc[[y]]), expand = FALSE, clip = "off") + theme_grid() +
    theme(legend.position = "none")
}
hull <- do.call(rbind, lapply(DON, function(d) pc[pc$donor == d, ]))
# donor labels placed by hand beside each donor's triangle, clear of the points (layout only)
cen <- data.frame(donor = DON, lx = c(8, -24, 47, -4), ly = c(-2, 46, -22, -50), hj = c(0, 0, 1, 0))
pB <- pca_base("PC2") +
  geom_polygon(data = hull, aes(group = donor, fill = donor), alpha = 0.18, colour = NA) +
  geom_point(aes(shape = medium, fill = donor), size = 2.1, colour = "white", stroke = 0.3) +
  geom_text(data = cen, aes(lx, ly, label = donor, hjust = hj), size = gs(T_S), family = FONT, fontface = "bold")
pB <- fix_panel(pB, P_SIZE)

seg <- merge(pc[pc$medium == "undiff", c("donor", "PC1", "PC3")],
             pc[pc$medium != "undiff", c("donor", "medium", "PC1", "PC3")], by = "donor", suffixes = c("", "_to"))
pC <- pca_base("PC3") +
  geom_segment(data = seg, aes(x = PC1, y = PC3, xend = PC1_to, yend = PC3_to, colour = donor),
               linewidth = LW, inherit.aes = FALSE) +
  geom_point(aes(shape = medium, fill = donor), size = 2.1, colour = "white", stroke = 0.3) +
  scale_colour_manual(values = PAL_DONOR[DON], guide = "none") +
  annotate("text", x = lim_(pc$PC1)[1] + 3, y = c(lim_(pc$PC3)[2] - 4, lim_(pc$PC3)[1] + 6),
           label = c("Expansion", "Induction"), hjust = 0, size = gs(T_S), family = FONT, fontface = "italic")
pC <- fix_panel(pC, P_SIZE)

# ---- D: share of genes led by donor vs medium, with leave-one-donor-out range ----------------------
gs_ <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_02_gene_dominance_summary.csv"))
lo <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_03_leave_one_donor_out_partition.csv"))
SETS <- c(hvg = "Most variable\ngenes", all_tested = "All expressed\ngenes")
LO_SET <- c(hvg = "hvg_original", all_tested = "all_tested")
don <- sapply(names(SETS), function(s) 100 * sum(gs_$frac[gs_$gene_set == s & gs_$key %in% DON]))
bar <- rbind(data.frame(set = names(SETS), part = "donor", y0 = 0, y1 = don),
             data.frame(set = names(SETS), part = "medium", y0 = don, y1 = 100))
bar$x <- match(bar$set, names(SETS))
bar$lab <- sprintf("%d%%", round(ifelse(bar$part == "donor", bar$y1, 100 - bar$y0)))
bar$ly <- ifelse(bar$part == "donor", bar$y1 / 2, (bar$y0 + 100) / 2)
loo <- lo[lo$left_out %in% DON & lo$gene_set %in% LO_SET, ]
loo$set <- names(LO_SET)[match(loo$gene_set, LO_SET)]; loo$x <- match(loo$set, names(SETS))
loo$y <- 100 * loo$donor_led
BW <- 0.32
pD <- ggplot() +
  geom_rect(data = bar, aes(xmin = x - BW, xmax = x + BW, ymin = y0, ymax = y1, fill = part), colour = "white",
            linewidth = 0.3) +
  geom_text(data = bar, aes(x, ly, label = lab, colour = part), size = gs(T_S), family = FONT,
            fontface = "bold", lineheight = 0.9) +
  annotate("segment", x = 0.5, xend = 2.5, y = 50, yend = 50, linetype = "22", linewidth = LW, colour = RULE) +
  # leave-one-donor-out: one tick per left-out donor, right of the bar
  geom_segment(data = loo, aes(x = x + BW + 0.04, xend = x + BW + 0.16, y = y, yend = y, colour = left_out),
               linewidth = 0.6) +
  scale_fill_manual(values = c(donor = COL_DON_LED, medium = COL_MED_LED), breaks = c("donor", "medium"),
                    labels = c("Donor-led", "Medium-led"), name = NULL) +
  scale_colour_manual(values = c(donor = "white", medium = INK, PAL_DONOR[DON]), breaks = DON,
                      labels = DON, name = "Left out") +
  scale_x_continuous(NULL, breaks = 1:2, labels = unname(SETS), expand = c(0, 0)) +
  scale_y_continuous("Genes (%)", limits = c(0, 100), breaks = c(0, 50, 100), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.5, 2.6), clip = "off") + theme_grid() +
  guides(fill = guide_legend(order = 1, nrow = 1),
         colour = guide_legend(order = 2, nrow = 1, override.aes = list(linewidth = 0.8))) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.box.spacing = unit(1, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0.5, "mm"), legend.key.width = unit(2.6, "mm"),
        legend.title = element_text(size = T_S, face = "plain"),
        axis.ticks.x = element_blank(), axis.line.x = element_blank())
pD <- fix_panel(pD, 36, 24)

# ---- sheet (mm) --------------------------------------------------------------------------------------
wB <- 50; wC <- 50
r1 <- row_mm(list(card2(pA, "Study design", "A")), W_SCRT)
r2 <- row_mm(list(card2(pB, "Donors separate first", "B"), card2(pC, "Media separate next", "C"),
                  card2(pD, "Which factor leads each gene", "D")), c(wB, wC, rest(wB, wC)))
H <- c(HDR, 42, HDR, 54)
sheet <- sheet_mm(list(header2("Donor or medium?"), r1,
                       header2("The donor matters as much as the medium"), r2), H)
save_pub(sheet, fig_dir, "fig_1_donor_or_medium", width = W_SCRT, height = sum(H) + 2)
