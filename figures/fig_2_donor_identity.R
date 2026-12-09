# =============================================================================
# fig_2_donor_identity.R -- Figure 2 of the short report
# -----------------------------------------------------------------------------
# Purpose : "Each donor contributes a distinct, kidney-like identity".
# Inputs  : <results>/03_undiff_identity/03_04_hox_code.csv
#           <results>/03_undiff_identity/03_01_origin_scorecard.csv
#           <results>/03_undiff_identity/03_04_urine_aki_scores.csv
#           <results>/03_undiff_identity/03_01_undiff_cells.csv.gz
#           <results>/06_donor_variation/06_01_fate_composition.csv
#           <results>/03_undiff_identity/03_01_markers_by_donor.csv
#           config/state_names.yaml
# Outputs : <results>/figures/fig_2_donor_identity.{pdf,png,tif}
# Feeds   : Fig 2a-e
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("figures", "helpers", "layout_scrt.R"))
fig_dir <- out_dir("results", "figures")

res <- file.path(paths$results, "03_undiff_identity")
rd  <- function(f) utils::read.csv(file.path(res, f))
DON <- paste0("D", 1:4)
cfg <- yaml::read_yaml(here::here("config", "state_names.yaml"))
COL   <- vapply(cfg$fates, `[[`, "", "colour")
SHORT <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
rows_donor <- function(d) { d$donor <- factor(d$donor, levels = DON); d }
donor_rows <- theme(axis.text.y = element_text(face = "bold", colour = PAL_DONOR[DON]))

# ---- A: renal HOX code ----------------------------------------------------------------------
hx <- rows_donor(rd("03_04_hox_code.csv")); hx <- hx[!is.na(hx$logcpm), ]
GENES <- c("HOXA10", "HOXC10", "HOXD10", "HOXA11", "HOXC11", "HOXD11", "HOXA13", "HOXB13")
hx$gene <- factor(hx$gene, levels = GENES)
hx$block <- factor(ifelse(hx$set == "renal", "Kidney", "Lower tract"), levels = c("Kidney", "Lower tract"))
hx$lab <- formatC(hx$logcpm, format = "f", digits = 1); hx$dark <- hx$logcpm >= 3
pA <- fix_tiles(tile_matrix(hx, "gene", "donor", "logcpm", label = "lab", dark = "dark", xblock = "block",
                            italic_x = TRUE, x_vertical = TRUE) +
                  scale_fill_seq("log2 CPM", limits = c(0, 5), breaks = c(0, 2.5, 5)) + donor_rows)

# ---- B: kidney vs. bladder reference (% of cells matched) -------------------------------------
REF <- c(kidney = "Kidney", urothelium = "Bladder")
sc <- rd("03_01_origin_scorecard.csv")
sc <- rows_donor(sc[sc$set == "depth_controlled" & sc$reference %in% names(REF), ])
sc$ref <- factor(REF[sc$reference], levels = REF)
sc$block <- "Reference"; sc$pct <- 100 * sc$frac_mapping_ok; sc$lab <- round(sc$pct); sc$dark <- dark_seq(sc$pct)
pB <- fix_tiles(tile_matrix(sc, "ref", "donor", "pct", label = "lab", dark = "dark", xblock = "block", x_vertical = TRUE) +
                  scale_fill_seq("Cells\nmapped (%)") + donor_rows + theme(plot.margin = margin(1, 4, 1, 5)))

# ---- C: kidney cells shed into urine (Klocke et al. 2022) --------------------------------------
CL <- c(TEC_MMP7 = "MMP7+", TEC_TXNRD1 = "TXNRD1+", TEC_IL32 = "IL32+", ATL = "Thin limb",
        PCT = "Prox. tubule", TAL = "Thick limb", `CD-PC` = "Coll. duct", PDC = "Podocyte")
ak <- rd("03_04_urine_aki_scores.csv")
ak <- ak[ak$unit_type == "donor" & ak$cluster %in% names(CL), ]
ak$donor <- ak$unit; ak <- rows_donor(ak)
ak$col <- factor(CL[ak$cluster], levels = CL)
ak$block <- factor(ifelse(grepl("^TEC", ak$cluster), "Injured tubular", "Other kidney cells"),
                   levels = c("Injured tubular", "Other kidney cells"))
ak$lab <- formatC(ak$effect, format = "f", digits = 1); ak$dark <- ak$effect >= 4.2
pC <- tile_matrix(ak, "col", "donor", "effect", label = "lab", dark = "dark", xblock = "block", x_vertical = TRUE)
xC <- unique(pC$data[, c(".x", ".xl")]); xC <- xC[order(xC$.x), ]
pC <- fix_tiles(pC + scale_x_continuous(breaks = xC$.x, labels = lab_expr(as.character(xC$.xl)), expand = c(0, 0)) +
                  scale_fill_seq("Excess over\nrandom genes\n(log2 CPM)", limits = c(0, 7), breaks = c(0, 3.5, 7)) + donor_rows)

# ---- D: per donor, cells coloured by state (grey = other donors); 2 x 2 squares, one shared legend --
cells <- data.table::fread(file.path(res, "03_01_undiff_cells.csv.gz"), data.table = FALSE)
set.seed(params$seed); cells <- cells[sample(nrow(cells)), ]
fc <- utils::read.csv(file.path(paths$results, "06_donor_variation", "06_01_fate_composition.csv"))
fc <- fc[fc$condition == "undiff" & fc$fate_class == "fate", ]
main <- intersect(names(cfg$fates), names(which(tapply(fc$frac_of_donor, fc$fate, max) >= 0.05)))
cells$state <- factor(ifelse(cells$is_fate & cells$fate %in% main, cells$fate, "other"), levels = c(main, "other"))
pal_f <- c(COL[main], other = "#C9C9C9")
lim <- square_limits(cells$umap_cond_1, cells$umap_cond_2)
bg <- cells[, c("umap_cond_1", "umap_cond_2")]
U_SMALL <- 32
umap_donor <- function(d) {
  x <- cells[cells$donor == d, ]
  p <- ggplot(x, aes(umap_cond_1, umap_cond_2)) +
    raster(geom_point(data = bg, colour = "#EDEDED", size = 0.1, stroke = 0)) +
    raster(geom_point(aes(colour = state), size = 0.25, stroke = 0)) +
    scale_colour_manual(values = pal_f, breaks = c(main, "other"), labels = lab_expr(c(SHORT[main], "Other")),
                        name = NULL, drop = FALSE) +
    annotate("text", x = mean(lim$x), y = lim$y[2] + 0.03 * diff(lim$y),
             label = sprintf('bold("%s")~~"%s cells"', d, fmt_n(nrow(x))), parse = TRUE, vjust = 0,
             size = gs(T_S), family = FONT) +
    coord_equal(xlim = lim$x, ylim = lim$y, expand = FALSE, clip = "off") + theme_tile() +
    guides(colour = guide_legend(nrow = 3, byrow = FALSE, override.aes = list(size = 1.8))) +
    theme(plot.margin = margin(11, 4, 2, 4), panel.border = element_rect(colour = CELL_GRID, fill = NA, linewidth = 0.3))
  fix_panel(p, U_SMALL)
}
pD <- wrap_plots(lapply(DON, umap_donor), ncol = 2) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.5, "mm"),
        legend.key.size = unit(2.4, "mm"), legend.key.spacing.x = unit(1.5, "mm"))

# ---- F: markers that set the donors apart -------------------------------------------------------
MK <- list(Kidney = c("PAX8", "PAX2"), Tubular = c("FXYD2", "VCAM1"), PEC = c("CD24", "PROM1", "CLDN1"),
           Epithelial = c("EPCAM", "KRT19"), Mesenchymal = c("VIM", "THY1", "NT5E"))
mk <- rd("03_01_markers_by_donor.csv")
gdf <- data.frame(gene = unlist(MK), grp = rep(names(MK), lengths(MK)))
mk <- mk[mk$unit %in% DON & mk$gene %in% gdf$gene, ]
mk <- mk[!duplicated(mk[, c("unit", "gene")]), ]
mk$z <- ave(mk$mean_log_expr, mk$gene, FUN = function(v) (v - mean(v)) / (stats::sd(v) + 1e-9))
mk$gene <- factor(mk$gene, levels = gdf$gene)
mk$block <- factor(gdf$grp[match(mk$gene, gdf$gene)], levels = names(MK))
mk$donor <- mk$unit; mk <- rows_donor(mk)
# genes as rows (blocks labelled at the side), donors as columns: fills the tall card
pF <- fix_tiles(tile_matrix(mk, "donor", "gene", "z", yblock = "block", yblock_labels = "right",
                            size = "pct_expressing", max_size = 3, italic_y = TRUE) +
                  scale_fill_div("Scaled mean", 1.5) +
                  theme(axis.text.x = element_text(face = "bold", colour = PAL_DONOR[DON]),
                        legend.box = "vertical", legend.spacing.y = unit(1.5, "mm"),
                        legend.box.spacing = unit(16, "mm")))  # room for the block labels right of the tiles

# ---- sheet (mm) -----------------------------------------------------------------------------------
wA <- 63; wB <- 31
r1 <- row_mm(list(card2(pA, "Renal HOX code", "A"), card2(pB, "Atlas mapping", "B"),
                  card2(pC, "Resemblance to kidney cells in urine", "C")), c(wA, wB, rest(wA, wB)))
wD <- 88
r2 <- row_mm(list(card2(pD, "Cell states of each donor", "D"),
                  card2(pF, "Markers that set the donors apart", "E")), c(wD, rest(wD)))
H <- c(HDR, 47, HDR, 103)
sheet <- sheet_mm(list(header2("All donors carry a kidney-like identity"), r1,
                       header2("Each donor brings its own mix of cell states"), r2), H)
save_pub(sheet, fig_dir, "fig_2_donor_identity", width = W_SCRT, height = sum(H) + 2)
