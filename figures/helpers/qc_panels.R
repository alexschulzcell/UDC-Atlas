# =============================================================================
# helpers/qc_panels.R -- panels shared by Fig S1 and Fig S3
# -----------------------------------------------------------------------------
# Sourced by figures/fig_s1_qc.R and figures/fig_s3_filtering.R (not a figure
# itself; run_all.R does not run files in figures/helpers/). Reads result
# tables only.
# Panels : p_meta (donor table), p_cells, p_sex, p_gstm1, p_violins,
#          p_landscape, p_removed, p_ambient
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(patchwork)
  library(ggrepel)
})

res <- file.path(paths$results, "01_qc")
fig_dir <- out_dir("results", "figures")

cells <- data.table::fread(file.path(res, "01_01_cell_qc.csv.gz"), data.table = FALSE)
intr  <- data.table::fread(file.path(res, "01_04_cell_intronic_fraction.csv.gz"), data.table = FALSE)
cells$intronic_fraction <- intr$intronic_fraction[match(cells$barcode, intr$barcode)]
summ  <- utils::read.csv(file.path(res, "01_01_sample_summary.csv"))
amb   <- utils::read.csv(file.path(res, "01_02_ambient_per_library.csv"))
thr   <- utils::read.csv(file.path(res, "01_05_thresholds_per_library.csv"))
filt  <- utils::read.csv(file.path(res, "01_05_filter_summary.csv"))
frag  <- data.table::fread(file.path(res, "01_06_cell_fragment_flag.csv.gz"), data.table = FALSE)
filt$fragment  <- as.vector(tapply(frag$fragment, frag$sample_id, sum)[filt$sample_id])
filt$kept      <- filt$kept - filt$fragment
filt$frac_kept <- filt$kept / filt$n_before
thr$library <- factor(thr$library, levels = names(LAB_LIBRARY))

# ---- shared encodings --------------------------------------------------------

x_label <- function(d) ifelse(d$treatment == "none", d$donor, paste0(d$donor, "\n+IGF1"))
# x order: donors as they appear in the sample sheet, IGF1 arm after its patient
x_order <- unique(unlist(lapply(unique(read_sample_sheet()$donor), function(d)
  c(d, paste0(d, "\n+IGF1")))))

tint <- function(col, a = 0.55) {
  r <- grDevices::col2rgb(col) / 255
  grDevices::rgb(t(r + (1 - r) * a))
}

prep <- function(d) {
  d$x       <- factor(x_label(d), levels = x_order)
  d$library <- factor(d$library, levels = names(LAB_LIBRARY))
  d$igf1    <- d$treatment != "none"
  d
}
cells <- prep(cells)
summ  <- prep(summ)

lib_strip <- as_labeller(LAB_LIBRARY)
facet_lib <- facet_grid(. ~ library, scales = "free_x", space = "free_x",
                        labeller = lib_strip)

# fill: tinted condition colour; IGF1-treated samples open (white)
fill_key <- function(d) ifelse(d$igf1, "open", as.character(d$library))
PAL_FILL <- c(vapply(PAL_LIBRARY, tint, ""), open = "white")

# ---- cells per sample -----------------------------------------------------

summ$fill_key <- fill_key(summ)
p_cells <- ggplot(summ, aes(x, n_cells)) +
  geom_col(aes(fill = fill_key, colour = library), width = 0.72, linewidth = LW) +
  geom_text(aes(label = fmt_n(n_cells)), vjust = -0.5, size = gs(PTS),
            family = FONT) +
  scale_fill_manual(values = PAL_FILL) +
  scale_colour_manual(values = PAL_LIBRARY) +
  scale_y_continuous(labels = scales::label_comma(), expand = expansion(c(0, 0.12))) +
  facet_lib +
  labs(x = NULL, y = "Cells") +
  theme_grid() +
  theme(axis.text.x = element_text(lineheight = 0.9, vjust = 1))

# ---- sex check ------------------------------------------------------------

# one point per sample; one direct label per donor at the donor's centroid
summ$lx <- log10(summ$xist_cpm + 1)
summ$ly <- log10(summ$chrY_cpm + 1)
donor_lab <- do.call(rbind, lapply(split(summ, summ$donor), function(d)
  data.frame(donor = d$donor[1], lx = mean(d$lx), ly = mean(d$ly),
             lab = paste0(d$donor[1], " (", substr(d$sex[1], 1, 1), ", n = ", nrow(d), ")"))))

p_sex <- ggplot(summ, aes(lx, ly)) +
  geom_abline(slope = 1, intercept = 0, linewidth = LW, linetype = "22",
              colour = GREY) +
  geom_point(aes(colour = donor, shape = sex), size = 1.4, stroke = 0.4,
             alpha = 0.9) +
  # labels pushed away from the clusters: male group to the right, female
  # group to the left, stacked vertically
  geom_text_repel(data = donor_lab[donor_lab$ly > donor_lab$lx, ],
                  aes(label = lab, colour = donor), nudge_x = 0.9, direction = "y",
                  hjust = 0, size = gs(PTS), family = FONT, segment.size = LW,
                  box.padding = 0.15, min.segment.length = 0, max.overlaps = Inf, seed = 3) +
  geom_text_repel(data = donor_lab[donor_lab$ly <= donor_lab$lx, ],
                  aes(label = lab, colour = donor), nudge_x = -1.25, direction = "y",
                  hjust = 1, size = gs(PTS), family = FONT, segment.size = LW,
                  box.padding = 0.15, min.segment.length = 0, max.overlaps = Inf, seed = 3) +
  annotate("text", x = 0.12, y = 1.9, label = "called male", hjust = 0,
           angle = 0, size = gs(PTS), family = FONT, colour = GREY) +
  annotate("text", x = 1.3, y = 0.25, label = "called female", hjust = 0,
           size = gs(PTS), family = FONT, colour = GREY) +
  scale_colour_manual(values = PAL_DONOR) +
  scale_shape_manual(values = c(male = 16, female = 17)) +
  scale_x_continuous(breaks = 0:2) +
  coord_cartesian(xlim = c(0, 2.7), ylim = c(0, 3.4), clip = "off") +
  labs(x = expression(italic(XIST)~"(log"[10]*" CPM)"),
       y = expression("chrY genes (log"[10]*" CPM)")) +
  theme_grid()

# ---- per-cell distributions -----------------------------------------------

cells$fill_key <- fill_key(cells)

med_iqr <- function(d, v) {
  do.call(rbind, lapply(split(d, d$sample_id), function(s) data.frame(
    x = s$x[1], library = s$library[1], fill_key = s$fill_key[1],
    med = stats::median(s[[v]]),
    lo  = stats::quantile(s[[v]], 0.25, names = FALSE),
    hi  = stats::quantile(s[[v]], 0.75, names = FALSE))))
}

violin_panel <- function(v, ylab, log = FALSE, log1p = FALSE, strip = FALSE,
                         xaxis = FALSE, cut = NULL) {
  mi <- med_iqr(cells, v)
  p <- ggplot(cells, aes(x, .data[[v]]))
  if (!is.null(cut)) p <- p +
    geom_hline(data = thr, aes(yintercept = .data[[cut]]), linewidth = LW,
               linetype = "22", colour = INK)
  p <- p +
    geom_violin(aes(fill = fill_key, colour = library), scale = "width",
                width = 0.8, linewidth = LW) +
    geom_linerange(data = mi, aes(x = x, ymin = lo, ymax = hi), inherit.aes = FALSE,
                   linewidth = LWD) +
    geom_point(data = mi, aes(x = x, y = med), inherit.aes = FALSE, size = 0.7) +
    scale_fill_manual(values = PAL_FILL) +
    scale_colour_manual(values = PAL_LIBRARY) +
    facet_lib +
    labs(x = NULL, y = ylab) +
    theme_grid()
  if (log) p <- p + scale_y_log10(labels = scales::label_comma(),
                                  breaks = c(100, 300, 1000, 3000, 10000, 30000))
  if (log1p) p <- p + scale_y_continuous(transform = "log1p",
                                         breaks = c(0, 2, 5, 10, 20, 50, 100))
  if (!strip) p <- p + theme(strip.text = element_blank())
  if (!xaxis) p <- p + theme(axis.text.x = element_blank())
  else p <- p + theme(axis.text.x = element_text(lineheight = 0.9, vjust = 1))
  p
}

p_violins <- violin_panel("nCount_RNA", "UMIs per cell", log = TRUE, strip = TRUE) /
       violin_panel("nFeature_RNA", "Genes per cell", log = TRUE, cut = "min_genes") /
       violin_panel("percent_mt", "Mitochondrial\nreads (%)", log1p = TRUE, cut = "max_mt") /
       violin_panel("intronic_fraction", "Intronic UMI\nfraction", xaxis = TRUE,
                    cut = "max_intronic")

# ---- QC landscape ---------------------------------------------------------

set.seed(params$seed)
cells_d <- cells[sample(nrow(cells)), ]            # random draw order
cells_d$mt_capped <- pmin(cells_d$percent_mt, 30)

p_landscape <- ggplot(cells_d, aes(nCount_RNA, nFeature_RNA, colour = mt_capped)) +
  raster(geom_point(size = 0.05, stroke = 0, shape = 16)) +
  geom_hline(data = thr, aes(yintercept = min_genes), linewidth = LW,
             linetype = "22", colour = INK) +
  scale_x_log10(labels = scales::label_comma(), breaks = c(1000, 10000)) +
  scale_y_log10(labels = scales::label_comma(), breaks = c(300, 1000, 3000)) +
  scale_colour_gradientn(colours = viridisLite::rocket(256, direction = -1, end = 0.92),
                         limits = c(0, 30), breaks = c(0, 10, 20, 30),
                         labels = c("0", "10", "20", "≥30"),
                         name = "Mito (%)") +
  facet_grid(. ~ library, labeller = lib_strip) +
  labs(x = "UMIs per cell", y = "Genes per cell") +
  theme_grid() + theme(legend.position = "right") +
  theme(legend.key.width = unit(1.6, "mm"), legend.key.height = unit(5, "mm"),
        legend.title = element_text(size = PTS), legend.text = element_text(size = PTS),
        legend.box.margin = margin(0, 0, 0, -4))

# ---- cells removed, by reason ---------------------------------------------

REASONS <- c(low_quality = "< 300 genes", high_mito = "High mitochondrial",
             high_intronic = "High intronic", doublet = "Doublet",
             fragment = "Fragment cluster")
PAL_REASON <- c(low_quality = "#4D4D4D", high_mito = "#B03A48",
                high_intronic = "#C9A0DC", doublet = "#5B7DB1", fragment = "#B8AD96")

rm_long <- do.call(rbind, lapply(names(REASONS), function(r)
  data.frame(sample_id = filt$sample_id, reason = r,
             pct = 100 * filt[[r]] / filt$n_before)))
rm_long <- merge(rm_long, summ[, c("sample_id", "x", "library")], by = "sample_id")
rm_long$reason <- factor(rm_long$reason, levels = rev(names(REASONS)))
kept_lab <- merge(filt, summ[, c("sample_id", "x", "library")], by = "sample_id")
kept_lab$removed <- 100 * (1 - kept_lab$frac_kept)

p_removed <- ggplot(rm_long, aes(x, pct)) +
  geom_col(aes(fill = reason), width = 0.72) +
  geom_text(data = kept_lab, aes(x, removed, label = sprintf("%.0f", 100 * frac_kept)),
            vjust = -0.5, size = gs(PTS), family = FONT) +
  scale_fill_manual(values = PAL_REASON, labels = REASONS,
                    breaks = names(REASONS), name = NULL) +
  scale_y_continuous(expand = expansion(c(0, 0.15))) +
  facet_lib +
  labs(x = NULL, y = "Cells removed (%)") +
  theme_grid() + theme(legend.position = "top") +
  theme(axis.text.x = element_text(lineheight = 0.9, vjust = 1),
        legend.key.size = unit(2, "mm"), legend.text = element_text(size = PTS),
        legend.margin = margin(0, 0, -2, 0), legend.justification = "left")

# ---- ambient RNA ----------------------------------------------------------

amb$library <- factor(amb$library, levels = names(LAB_LIBRARY))
p_ambient <- ggplot(amb, aes(library, 100 * rho)) +
  geom_col(aes(fill = library), width = 0.65) +
  geom_text(aes(label = sprintf("%.1f", 100 * rho)), vjust = -0.5,
            size = gs(PTS), family = FONT) +
  scale_fill_manual(values = PAL_LIBRARY) +
  scale_x_discrete(labels = c(atlas_undiff = "Undiff.", atlas_chondro = "Chondro.",
                              atlas_osteo = "Osteo.", col2a1_run = "COL2A1")) +
  scale_y_continuous(expand = expansion(c(0, 0.18))) +
  labs(x = NULL, y = "Ambient RNA (%)") +
  theme_grid() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

# ---- donor fingerprint ------------------------------------------------------

summ$donor_f <- factor(summ$donor, levels = unique(read_sample_sheet()$donor))
p_gstm1 <- ggplot(summ, aes(donor_f, gstm1_cpm)) +
  geom_point(aes(colour = library, shape = igf1), size = 1.3, stroke = 0.5,
             position = position_jitter(width = 0.18, height = 0, seed = 2)) +
  scale_colour_manual(values = PAL_LIBRARY) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1)) +
  scale_y_continuous(breaks = c(0, 0.5, 1, 1.5), expand = expansion(c(0.08, 0.1))) +
  labs(x = NULL, y = expression(italic(GSTM1)~"(CPM)")) +
  theme_grid() +
  theme(axis.text.x = element_text(lineheight = 0.9, vjust = 1))


# ---- donor metadata table ------------------------------------------------------

ss <- read_sample_sheet()
don <- ss[!duplicated(ss$donor), c("donor", "cohort", "status", "sex", "age", "col2a1_variant")]
don$group   <- ifelse(don$cohort == "atlas", "Healthy donor",
                      paste0("COL2A1, ", ifelse(grepl("Stickler", don$status), "Stickler",
                                                "short stature")))
don$variant <- ifelse(is.na(don$col2a1_variant), "–", sub(" .*$", "", don$col2a1_variant))
don$samples <- vapply(don$donor, function(d) {
  x <- ss[ss$donor == d, ]
  paste(ifelse(x$treatment == "none", c(undiff = "U", chondro = "C", osteo = "O")[x$condition],
               "C+IGF1"), collapse = ", ")
}, "")
don$sex <- ifelse(don$sex == "male", "M", "F")
cols <- c(donor = "ID", group = "Group", sex = "Sex", age = "Age (y)",
          variant = "Variant", samples = "Samples")
xpos <- c(donor = 0, group = 7, sex = 45, age = 53, variant = 65, samples = 83)
tab_long <- do.call(rbind, lapply(names(cols), function(k)
  data.frame(col = k, x = xpos[[k]], y = -seq_len(nrow(don)), lab = as.character(don[[k]]))))
hdr <- data.frame(x = xpos, y = 0.2, lab = cols)
p_meta <- ggplot() +
  geom_text(data = hdr, aes(x, y, label = lab), hjust = 0, vjust = 0, size = gs(PTS),
            family = FONT) +
  annotate("segment", x = 0, xend = 100, y = -0.25, yend = -0.25, linewidth = LW) +
  geom_text(data = tab_long, aes(x, y, label = lab), hjust = 0, size = gs(PTS), family = FONT) +
  geom_point(data = data.frame(y = -seq_len(nrow(don)), donor = don$donor),
             aes(x = -2.2, y = y, colour = donor), size = 1.3) +
  scale_colour_manual(values = PAL_DONOR) +
  coord_cartesian(xlim = c(-3, 100), ylim = c(-nrow(don) - 0.5, 1), clip = "off") +
  theme_void(base_family = FONT) + theme(legend.position = "none",
                                         plot.margin = margin(2, 2, 2, 2))

# ---- p_fingerprint, p_pairing: expression fingerprint of individuals (01_07) ----

conc <- utils::read.csv(file.path(res, "01_07_identity_concordance.csv"))
conc <- conc[conc$gene_set == "without_genotype_genes", ]
C_ABBR <- c(undiff = "U", chondro = "C", osteo = "O")
lab_s <- function(s) paste(sub("-.*$", "", s), C_ABBR[sub("^[^-]+-", "", s)])
ord_s <- as.vector(t(outer(sprintf("D%d", 1:4), names(C_ABBR), paste, sep = "-")))
fp <- rbind(conc, transform(conc, sample_a = sample_b, sample_b = sample_a))
# diagonal: a sample against itself agrees by definition (not in the table, was drawn white);
# the other same-library tiles stay white (calls are made within a library, not compared)
self <- fp[!duplicated(fp$sample_a), ]
self <- transform(self, sample_b = sample_a, donor_b = donor_a, same_donor = TRUE,
                  n_genes = NA, concordance = 1)
fp <- rbind(fp, self)
sp <- function(v) do.call(rbind, strsplit(v, "-", fixed = TRUE))
fa <- sp(fp$sample_a); fb <- sp(fp$sample_b)
fp$da <- factor(fa[, 1], levels = sprintf("D%d", 1:4)); fp$ca <- factor(C_ABBR[fa[, 2]], levels = C_ABBR)
fp$db <- factor(fb[, 1], levels = sprintf("D%d", 1:4)); fp$cb <- factor(C_ABBR[fb[, 2]], levels = C_ABBR)
fp$pct <- 100 * fp$concordance
p_fingerprint <- tile_matrix(fp, "ca", "cb", "pct", xblock = "da", yblock = "db", yblock_labels = "side",
                             complete = TRUE) +
  scale_fill_seq("On/off\nconcordance (%)")
frs <- do.call(rbind, lapply(split(p_fingerprint$data, p_fingerprint$data$da), function(z) {
  z <- z[!is.na(z$db) & z$db == z$da[1], ]
  data.frame(xmin = min(z$.x) - 0.5, xmax = max(z$.x) + 0.5, ymin = min(z$.y) - 0.5, ymax = max(z$.y) + 0.5)
}))
p_fingerprint <- p_fingerprint + annotate("rect", xmin = frs$xmin, xmax = frs$xmax, ymin = frs$ymin,
                                          ymax = frs$ymax, fill = NA, colour = INK, linewidth = 0.35)

pair <- utils::read.csv(file.path(res, "01_07_identity_patient_pairings.csv"))
pair <- pair[pair$gene_set == "without_genotype_genes", ]
pair$pairing <- factor(gsub(" | ", "\n", pair$pairing, fixed = TRUE),
                       levels = gsub(" | ", "\n", pair$pairing, fixed = TRUE))
p_pairing <- ggplot(pair, aes(pairing, n_supporting_genes)) +
  geom_col(width = 0.6, fill = "#4D4D4D") +
  geom_text(aes(label = n_supporting_genes), vjust = -0.4, size = gs(PTS), family = FONT) +
  labs(x = NULL, y = "Supporting on/off genes") +
  theme_grid() +
  theme(axis.text.x = element_text(size = PTS))
