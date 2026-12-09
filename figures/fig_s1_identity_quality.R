# =============================================================================
# fig_s1_identity_quality.R -- Additional file 2, Fig. S1 of the short report
# -----------------------------------------------------------------------------
# Purpose : Backs the Methods sentence "sample identity was confirmed genetically
#           and cells were quality-filtered". (a) pseudobulk genotype concordance
#           between all 16 samples (non-reference alleles), framed = same
#           individual; (b) cells per sample before filtering, by fate in QC.
#           Reads tables only.
# Inputs  : <results>/01_qc/01_09_genotype_concordance.csv
#           <results>/01_qc/01_05_filter_summary.csv
# Outputs : <results>/figures/fig_s1_identity_quality.{pdf,png,tif}
# Feeds   : Fig S1a, b
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("figures", "helpers", "layout_scrt.R"))
fig_dir <- out_dir("results", "figures")

IND <- c(paste0("D", 1:4), "P1", "P2")
SAMPLES <- c(as.vector(t(outer(paste0("D", 1:4), c("undiff", "chondro", "osteo"), paste, sep = "-"))),
             "P1-chondro", "P1-chondro-IGF1", "P2-chondro", "P2-chondro-IGF1")
SHORT_S <- c(undiff = "E", chondro = "C", osteo = "O", `chondro-IGF1` = "I")
ind_of  <- function(s) sub("-.*", "", s)
cond_of <- function(s) SHORT_S[sub("^[^-]+-", "", s)]
PAL_IND <- c(PAL_DONOR[paste0("D", 1:4)], P1 = "#4D4D4D", P2 = "#4D4D4D")

# ---- a: genotype concordance, all 16 samples ------------------------------------------------------
gc <- utils::read.csv(file.path(paths$results, "01_qc", "01_09_genotype_concordance.csv"))
gc <- rbind(gc[, c("sample_a", "sample_b", "nonref_concordance")],
            setNames(gc[, c("sample_b", "sample_a", "nonref_concordance")], c("sample_a", "sample_b", "nonref_concordance")))
full <- expand.grid(sample_a = SAMPLES, sample_b = SAMPLES, stringsAsFactors = FALSE)
gc <- merge(full, gc, all.x = TRUE)
gc$pct <- 100 * gc$nonref_concordance                                    # diagonal stays NA (grey)
gc$xl <- factor(cond_of(gc$sample_b), levels = SHORT_S); gc$yl <- factor(cond_of(gc$sample_a), levels = SHORT_S)
gc$xb <- factor(ind_of(gc$sample_b), levels = IND);      gc$yb <- factor(ind_of(gc$sample_a), levels = IND)
pA <- tile_matrix(gc, "xl", "yl", "pct", xblock = "xb", yblock = "yb", yblock_labels = "side") +
  scale_fill_seq("Genotype concordance (%)", na.value = SOFT, bar = "horizontal") + legend_below()
fb <- do.call(rbind, lapply(IND, function(d) { z <- pA$data[pA$data$.xb == d & pA$data$.yb == d, ]
  data.frame(x0 = min(z$.x) - 0.5, x1 = max(z$.x) + 0.5, y0 = min(z$.y) - 0.5, y1 = max(z$.y) + 0.5) }))
yd <- stats::aggregate(.y ~ yb, data = pA$data, FUN = mean)
pA <- pA + annotate("rect", xmin = fb$x0, xmax = fb$x1, ymin = fb$y0, ymax = fb$y1, fill = NA, colour = INK,
                    linewidth = 0.4) +
  theme(plot.margin = margin(1, 4, 1, 2))
pA <- fix_tiles(pA, 3.6)

# ---- b: cells per sample before filtering, by QC outcome --------------------------------------------
fs <- utils::read.csv(file.path(paths$results, "01_qc", "01_05_filter_summary.csv"))
REASON <- c(kept = "Kept", doublet = "Doublet", high_intronic = "High intronic fraction",
            high_mito = "High mitochondrial", low_quality = "Few genes")
PAL_R <- c(kept = "#0E8C8C", doublet = "#4D4D4D", high_intronic = "#8C8C8C", high_mito = "#BDBDBD",
           low_quality = "#E0E0E0")
long <- do.call(rbind, lapply(names(REASON), function(r) data.frame(sample = fs$sample_id, reason = r, n = fs[[r]])))
long$reason <- factor(long$reason, levels = rev(names(REASON)))
# same row grid as panel a: one row per sample, gaps between individuals
ypos <- stats::setNames(-(seq_along(SAMPLES) + 0.5 * (match(ind_of(SAMPLES), IND) - 1)), SAMPLES)
long$y <- ypos[long$sample]
long <- long[order(long$y, long$reason), ]
long$x1 <- ave(long$n, long$sample, FUN = cumsum); long$x0 <- long$x1 - long$n
kept <- fs[, c("sample_id", "kept", "frac_kept")]; kept$y <- ypos[kept$sample_id]
tot <- stats::aggregate(n ~ sample, long, sum); kept$tot <- tot$n[match(kept$sample_id, tot$sample)]
yb <- stats::aggregate(y ~ ind, data.frame(ind = ind_of(SAMPLES), y = ypos), mean)
pB <- ggplot(long) +
  geom_rect(aes(xmin = x0 / 1000, xmax = x1 / 1000, ymin = y - 0.4, ymax = y + 0.4, fill = reason), colour = NA) +
  geom_text(data = kept, aes(tot / 1000 + 0.25, y, label = sprintf("%d%%", round(100 * frac_kept))), hjust = 0,
            size = gs(T_S), family = FONT) +
  annotate("text", x = -2.6, y = yb$y, label = yb$ind, hjust = 1, fontface = "bold", size = gs(T_S), family = FONT,
           colour = PAL_IND[yb$ind]) +
  scale_fill_manual(values = PAL_R, breaks = names(REASON), labels = REASON, name = NULL) +
  scale_y_continuous(breaks = ypos, labels = unname(cond_of(SAMPLES)), expand = c(0, 0)) +
  scale_x_continuous("Cells before filtering (thousands)", expand = c(0, 0), breaks = c(0, 5, 10)) +
  coord_cartesian(xlim = c(0, 12.5), ylim = c(min(ypos) - 0.6, max(ypos) + 0.6), clip = "off") +
  labs(y = NULL) + theme_grid() +
  guides(fill = guide_legend(ncol = 2)) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom",
        legend.key.size = unit(2.4, "mm"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(1, 8, 1, 14))
pB <- fix_panel(pB, 46, diff(range(ypos)) * TILE + 1.2 * TILE)

# ---- sheet (mm) --------------------------------------------------------------------------------------
wA <- 92
r1 <- row_mm(list(card2(pA, "Genotype concordance between samples", "A"),
                  card2(pB, "Cells per sample and quality filtering", "B")), c(wA, rest(wA)))
H <- c(HDR, 112)
sheet <- sheet_mm(list(header2("Fig. S1  Sample identity and cell quality"), r1), H)
save_pub(sheet, fig_dir, "fig_s1_identity_quality", width = W_SCRT, height = sum(H) + 2)
