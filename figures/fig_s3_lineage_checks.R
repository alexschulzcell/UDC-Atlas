# =============================================================================
# fig_s3_lineage_checks.R -- Additional file 2, Fig. S3 of the short report
# -----------------------------------------------------------------------------
# Purpose : Two checks of what the cells are and are not.
#           (a) Kidney identity at fine resolution (backs Fig. 2): recovery of the
#               reference marker sets of 15 fine kidney labels in each donor's
#               expansion-medium cells (positive control of the label check).
#           (b) Canonical chondrocyte and osteoblast genes (backs the one sentence
#               in the Fig. 3 text): % of cells expressing each gene per donor and
#               medium. Terminal genes (COL2A1, ACAN, SP7 ...) stay absent.
#           Reads tables only.
# Inputs  : <results>/04_lineage_fidelity/04_02_kidney_fine_label_check.csv
#           <results>/04_lineage_fidelity/04_01_markers.csv
#           config/params.yaml (lineage marker lists, display order only)
# Outputs : <results>/figures/fig_s3_lineage_checks.{pdf,png,tif}
# Feeds   : Fig S3a, b
# =============================================================================

source(here::here("R", "setup.R"))
source(here::here("figures", "helpers", "layout_scrt.R"))
fig_dir <- out_dir("results", "figures")
DONORS <- paste0("D", 1:4)

# ---- a: fine kidney labels ---------------------------------------------------------------------------
KL <- c(PODO = "Podocyte", PEC = "Parietal epithelial", MES = "Mesangial",
        PT = "Proximal tubule", PT_VCAM1 = "VCAM1+ proximal tubule",
        TAL = "Thick limb", DCT1 = "Distal convoluted 1", DCT2 = "Distal convoluted 2",
        CNT = "Connecting tubule", PC = "Principal cell", ICA = "Intercalated A", ICB = "Intercalated B",
        ENDO = "Endothelial", FIB = "Fibroblast", LEUK = "Leukocyte")
KB <- c(PODO = "Glomerulus", PEC = "Glomerulus", MES = "Glomerulus", PT = "Proximal", PT_VCAM1 = "Proximal",
        TAL = "Distal nephron", DCT1 = "Distal nephron", DCT2 = "Distal nephron", CNT = "Distal nephron",
        PC = "Distal nephron", ICA = "Distal nephron", ICB = "Distal nephron",
        ENDO = "Other", FIB = "Other", LEUK = "Other")
kf <- utils::read.csv(file.path(paths$results, "04_lineage_fidelity", "04_02_kidney_fine_label_check.csv"))
kf <- kf[kf$fate == "all" & kf$label %in% names(KL), ]
kf$col <- factor(KL[kf$label], levels = KL); kf$block <- factor(KB[kf$label], levels = unique(KB))
kf$row <- factor(kf$donor, levels = DONORS)
kf$lab <- sprintf("%d", round(kf$recovery)); kf$dark <- dark_seq(kf$recovery, c(0, 40))
pA <- tile_matrix(kf, "col", "row", "recovery", label = "lab", dark = "dark", xblock = "block", x_vertical = TRUE,
                  anchors = PAL_DONOR[DONORS])
xA <- unique(pA$data[, c(".x", ".xl")]); xA <- xA[order(xA$.x), ]
pA <- fix_tiles(pA + scale_x_continuous(breaks = xA$.x, labels = lab_expr(as.character(xA$.xl)), expand = c(0, 0)) +
                  scale_fill_seq("Marker\nrecovery (%)", limits = c(0, 40), breaks = c(0, 20, 40)))

# ---- b: canonical skeletal genes --------------------------------------------------------------------
lin <- params$lineage_fidelity$lineages
GENES <- c(lin$chondro$markers, lin$osteo$markers)
GB <- c(stats::setNames(rep("Chondrocyte", length(lin$chondro$markers)), lin$chondro$markers),
        stats::setNames(rep("Osteoblast", length(lin$osteo$markers)), lin$osteo$markers))
COND <- c(undiff = "E", chondro = "C", osteo = "O")
mk <- utils::read.csv(file.path(paths$results, "04_lineage_fidelity", "04_01_markers.csv"))
mk <- mk[mk$gene %in% GENES, ]
mk$col <- factor(mk$gene, levels = GENES); mk$block <- factor(GB[mk$gene], levels = c("Chondrocyte", "Osteoblast"))
mk$row <- factor(COND[mk$condition], levels = COND); mk$yb <- factor(mk$donor, levels = DONORS)
mk$lab <- ifelse(mk$pct_expressing >= 10, sprintf("%d", round(mk$pct_expressing)), "")
mk$dark <- dark_seq(mk$pct_expressing)
pB <- fix_tiles(tile_matrix(mk, "col", "row", "pct_expressing", label = "lab", dark = "dark", xblock = "block",
                            yblock = "yb", yblock_labels = "side", x_vertical = TRUE, italic_x = TRUE) +
                  scale_fill_seq("Cells\nexpressing (%)"))

# ---- sheet (mm) --------------------------------------------------------------------------------------
r1 <- card2(pA, "Fine kidney labels: which reference marker sets the cells carry", "A")
r2 <- card2(pB, "Canonical chondrocyte and osteoblast genes after 14 days", "B")
H <- c(HDR, 54, GUT, 90)
sheet <- sheet_mm(list(header2("Fig. S3  Fine kidney identity, and canonical skeletal genes after 14 days"), r1, plot_spacer(), r2), H)
save_pub(sheet, fig_dir, "fig_s3_lineage_checks", width = W_SCRT, height = sum(H) + 2)
