# =============================================================================
# helpers/fidelity_panels.R -- the shared panel grammar of Fig 3 and Fig 4 (grid style)
# -----------------------------------------------------------------------------
# Sourced by figures/fig_3_chondro_fidelity.R and figures/fig_4_osteo_fidelity.R.
# build_fidelity_sheet(lineage) returns the composed sheet for "chondro" or
# "osteo". Reads result tables only. Style: skill usc-figure-style.
# Panels : A  condition UMAP by fate (low-complexity in grey)
#          B  where cells land on the embryonic limb atlas: share of cells per
#             limb lineage group, undifferentiated vs. induced, per donor
#          C  label check: do the cells carry the markers that define their transferred
#             label in its own reference? (04_02; kidney PEC / proximal tubule as controls)
#          D  on-target reference labels (undiff -> induced, per donor)
#          E  module shifts vs. undifferentiated: modules x donors (+ median),
#             blocks "intended" and "drift / response"
#          F  canonical lineage markers (+ response markers, e.g. fibrous-matrix proteoglycans
#             for chondro): % of cells expressing (U vs. induced per donor)
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(patchwork))

fid_res <- file.path(paths$results, "04_lineage_fidelity")
fig_dir <- out_dir("results", "figures")
cfg     <- yaml::read_yaml(here::here("config", "state_names.yaml"))
COL     <- vapply(cfg$fates, `[[`, "", "colour")
SHORT   <- vapply(cfg$fates, function(f) f$short %||% f$label, "")
CLASS   <- vapply(cfg$fates, `[[`, "", "class")
COND_S  <- c(undiff = "Undiff.", chondro = "Chondro.", osteo = "Osteo.")

REF_LAB <- setNames(lab_of(c("limb_zhang2023", "bone_marrow_msc", "cartilage_ji2019"), "references"),
                    c("limb_zhang2023", "bone_marrow_msc", "cartilage_ji2019"))
LIMB_GROUP_LAB <- c(chondrogenic = "Chondrogenic lineage", osteogenic = "Osteogenic lineage",
                    limb_mesenchyme = "Limb mesenchyme", fibroblast_tendon = "Fibroblast / tendon",
                    mural = "Mural")
ON_TARGET_LAB <- list(
  chondro = list(limb_zhang2023 = "chondrogenic lineage", cartilage_ji2019 = "chondrocyte states"),
  osteo   = list(limb_zhang2023 = "osteogenic lineage", bone_marrow_msc = "osteo-like MSC states"))
# paired undiff -> induced slopes per donor, one facet per reference
paired_panel <- function(d, value, facet, ylab, lineage) {
  d$condition <- factor(d$condition, levels = c("undiff", lineage), labels = COND_S[c("undiff", lineage)])
  ggplot(d, aes(condition, 100 * .data[[value]], group = donor)) +
    geom_line(aes(colour = donor), linewidth = LWD) +
    geom_point(aes(colour = donor), size = 1.6) +
    scale_colour_manual(values = PAL_DONOR, name = NULL) +
    facet_wrap(stats::as.formula(paste("~", facet)), nrow = 1) +
    coord_cartesian(ylim = c(0, 100), clip = "off") +
    scale_y_continuous(breaks = seq(0, 100, 25)) +
    labs(x = NULL, y = ylab) + theme_grid() +
    theme(panel.spacing = unit(3, "mm"), legend.position = "right", strip.clip = "off")
}

build_fidelity_sheet <- function(lineage) {
  L <- params$lineage_fidelity$lineages[[lineage]]
  cells <- data.table::fread(file.path(fid_res, "04_01_cells.csv.gz"), data.table = FALSE)

  # ---- A: condition UMAP by fate ----------------------------------------------------------
  ca <- cells[cells$condition == lineage, ]
  set.seed(params$seed); ca <- ca[sample(nrow(ca)), ]
  fates_here <- intersect(names(cfg$fates), unique(ca$fate[CLASS[ca$fate] != "low_complexity"]))
  ca$fate_plot <- factor(ifelse(CLASS[ca$fate] == "low_complexity", "low_complexity", ca$fate),
                         levels = c(fates_here, "low_complexity"))
  p_a <- umap_tile(ca, "umap_cond_1", "umap_cond_2", "fate_plot",
                   c(COL[fates_here], low_complexity = "#DCDCDC"),
                   labels = c(SHORT[fates_here], low_complexity = "Low-complexity"))

  # ---- B: limb lineage groups (matrix) ------------------------------------------------------
  lg <- utils::read.csv(file.path(fid_res, "04_01_limb_groups.csv"))
  lg <- lg[lg$condition %in% c("undiff", lineage), ]
  lg$frac <- lg$frac_labelled
  lg$row <- factor(LIMB_GROUP_LAB[lg$limb_group], levels = LIMB_GROUP_LAB)
  lg$cond <- factor(COND_S[lg$condition], levels = COND_S[c("undiff", lineage)])
  lg$pct <- 100 * lg$frac; lg$lab <- ifelse(lg$pct >= 10, round(lg$pct), ""); lg$dark <- dark_seq(lg$pct)
  p_b <- tile_matrix(lg, "donor", "row", "pct", label = "lab", dark = "dark", xblock = "cond") +
    scale_fill_seq(bar = "horizontal") + legend_below()

  # ---- C: label check (04_02) --------------------------------------------------------
  # recovery (%) of the assigned label's reference markers (background-normalised per gene, 04_02);
  # grey tick = median recovery of the other labels' markers in the same cells. Labels carried by
  # >= display_min_frac of a donor's cells, plus the kidney controls (PEC, proximal tubule)
  pc <- params$lineage_fidelity$label_check
  lc <- utils::read.csv(file.path(fid_res, "04_02_label_check.csv"))
  lc <- lc[lc$condition %in% c("undiff", lineage) & !is.na(lc$recovery), ]
  ctrl <- utils::stack(pc$control_labels); names(ctrl) <- c("label", "reference")
  is_ctrl <- paste(lc$reference, lc$label) %in% paste(ctrl$reference, ctrl$label)
  skel <- lc[!lc$reference %in% names(pc$control_labels), ]
  shown <- unique(skel[skel$frac_of_unit >= pc$display_min_frac, c("reference", "label")])
  lc <- rbind(merge(skel, shown), lc[is_ctrl, ])
  ref_order <- c(params$lineage_fidelity$references, names(pc$control_labels))
  CTRL_BLK <- "Kidney\n(control)"
  two_line <- function(r) sub(" ", "\n", lab_of(r, "references"))
  blk <- ifelse(lc$reference %in% names(pc$control_labels), CTRL_BLK, two_line(lc$reference))
  blk_lev <- unique(c(two_line(params$lineage_fidelity$references), CTRL_BLK))
  lc$block <- factor(blk, levels = intersect(blk_lev, unique(blk)))
  lc <- lc[order(match(lc$reference, ref_order), -stats::ave(lc$recovery, lc$reference, lc$label, FUN = mean)), ]
  lc$row <- factor(lab_of(lc$label, "reference_labels"), levels = unique(lab_of(lc$label, "reference_labels")))
  lc$cond <- factor(lc$condition, levels = c("undiff", lineage), labels = COND_S[c("undiff", lineage)])
  lc$donor <- factor(lc$donor, levels = sort(unique(lc$donor)))
  bgc <- stats::aggregate(background_median ~ row + block + cond, lc, stats::median)
  pd_c <- position_dodge(width = 0.8)
  p_c <- ggplot(lc, aes(row, recovery, group = interaction(donor, cond))) +
    geom_errorbar(data = bgc, aes(x = row, ymin = background_median, ymax = background_median, group = cond),
                  inherit.aes = FALSE, position = position_dodge(width = 0.8), width = 0.4,
                  linewidth = LWD, colour = "grey70") +
    geom_point(aes(colour = donor, shape = cond), position = pd_c, size = 1.1, stroke = 0.45) +
    scale_shape_manual(values = stats::setNames(c(1, 16), COND_S[c("undiff", lineage)]), name = NULL) +
    scale_colour_manual(values = PAL_DONOR, name = NULL) +
    scale_y_continuous(breaks = seq(0, 50, 10)) + coord_cartesian(ylim = c(0, 50)) +
    facet_grid(. ~ block, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = "Reference-marker recovery (%)") + theme_grid() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.spacing = unit(3.5, "mm"),
          strip.clip = "off",
          strip.text = element_text(size = T_S, lineheight = 0.9), legend.position = "right",
          legend.box.spacing = unit(1, "mm"), legend.spacing.y = unit(1, "mm")) +
    guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2))

  # ---- D: on-target labels ------------------------------------------------------------------
  lt <- utils::read.csv(file.path(fid_res, "04_01_reference_labels.csv"))
  on <- do.call(rbind, lapply(names(L$target_labels), function(r) {
    x <- lt[lt$reference == r & lt$label %in% L$target_labels[[r]] &
            lt$condition %in% c("undiff", lineage), ]
    s <- aggregate(frac_labelled ~ donor + condition, x, sum)
    s$panel <- paste0(REF_LAB[r], "\n(", ON_TARGET_LAB[[lineage]][[r]], ")"); s
  }))
  on$panel <- factor(on$panel, levels = unique(on$panel))
  target_txt <- vapply(names(L$target_labels), function(r) paste(L$target_labels[[r]], collapse = ", "), "")
  p_d <- paired_panel(on, "frac_labelled", "panel", "On-target label (%)", lineage)

  # ---- E: module shifts (modules x donors + median) -----------------------------------------
  mo <- utils::read.csv(file.path(fid_res, "04_01_modules.csv"))
  mo <- mo[mo$condition == lineage & mo$module %in% c(L$intended_modules, L$drift_modules), ]
  med <- aggregate(delta_vs_undiff ~ module, mo, stats::median)
  med$donor <- "Median"
  mo <- rbind(mo[, c("module", "donor", "delta_vs_undiff")], med[, c("module", "donor", "delta_vs_undiff")])
  mo$block <- factor(ifelse(mo$module %in% L$intended_modules, "Intended", "Drift / response"),
                     levels = c("Intended", "Drift / response"))
  ord_mod <- med$module[order(med$delta_vs_undiff)]
  mo$row <- factor(lab_of(mo$module, "modules"), levels = lab_of(rev(ord_mod), "modules"))
  mo$col <- factor(mo$donor, levels = c(sort(setdiff(unique(mo$donor), "Median")), "Median"))
  mo$grp <- factor(ifelse(mo$donor == "Median", "b", "a"), levels = c("a", "b"))
  lim <- 0.8
  mo$lab <- ifelse(abs(mo$delta_vs_undiff) >= 0.1, fmt_signed(mo$delta_vs_undiff), "")
  mo$dark <- dark_div(mo$delta_vs_undiff, lim)
  p_e <- tile_matrix(mo, "col", "row", "delta_vs_undiff", label = "lab", dark = "dark",
                     xblock = "grp", yblock = "block", xblock_labels = FALSE, x_vertical = FALSE) +
    scale_fill_div("Δ score vs.\nundiff.", lim, breaks = c(-0.8, 0, 0.8))

  # ---- F: canonical markers (% expressing) --------------------------------------------------
  mk <- utils::read.csv(file.path(fid_res, "04_01_markers.csv"))
  genes_f <- c(L$markers, L$response_markers)
  mk <- mk[mk$gene %in% genes_f & mk$condition %in% c("undiff", lineage), ]
  mk$gene <- factor(mk$gene, levels = genes_f)
  mk$gblock <- factor(ifelse(mk$gene %in% L$markers, "Lineage", "Fibrous matrix"),
                      levels = c("Lineage", "Fibrous matrix"))
  mk$cond <- factor(COND_S[mk$condition], levels = COND_S[c("undiff", lineage)])
  mk$donor <- factor(mk$donor, levels = sort(unique(mk$donor)))        # D1 on top
  mk$cond_key <- mk$condition
  # genes across (wide card), donors x condition down
  p_f <- tile_matrix(mk, "gene", "donor", "cond_key", yblock = "cond", size = "pct_expressing",
                     xblock = if (length(L$response_markers)) "gblock", italic_x = TRUE,
                     x_vertical = TRUE) +
    scale_fill_manual(values = PAL_CONDITION, guide = "none")
  p_f <- p_f + geom_point(data = p_f$data[p_f$data$pct_expressing %in% 0, ], shape = 4, size = 0.8,
                          stroke = 0.25, colour = GREY)

  head_txt <- c(chondro = "Chondrogenic induction", osteo = "Osteogenic induction")[[lineage]]
  row1 <- cards_row(card(p_a, paste(COND_S[[lineage]], "fates"), "A"),
                    card(p_b, "Nearest limb-atlas lineage", "B"), widths = c(1, 1.1))
  row2 <- cards_row(card(p_c, "Label check: reference markers", "C"),
                    card(p_d, "On-target reference labels", "D"), widths = c(1.25, 1))
  f_title <- if (length(L$response_markers)) "Lineage and matrix markers" else "Canonical markers"
  row3 <- cards_row(card(p_e, "Programme shifts vs. undifferentiated", "E"),
                    card(p_f, f_title, "F"), widths = c(1.1, 1.15))
  sheet <- header(paste(head_txt, "— fates")) / row1 / header("Checking reference labels") /
    row2 / plot_spacer() / row3 + plot_layout(heights = c(0.05, 0.75, 0.05, 0.7, 0.015, 0.8))
  list(sheet = sheet, target_txt = target_txt)
}
