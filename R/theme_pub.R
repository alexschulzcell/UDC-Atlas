# Publication style for all figures.
#
# Rules (adapted from the lab's figure rules):
#   * Arial; 7 pt for labels (PT), 6 pt for statistics / secondary text (PTS),
#     8 pt bold only for panel letters (PTL).
#   * Type and axes black. Colour carries data, never text.
#   * Axis lines and outward ticks, no grid, no frame, no title in the image.
#   * Widths in mm: 85 (one column), 114 (1.5 columns), 174 (two columns).
#   * Every panel as vector PDF (Arial embedded), PNG and LZW-TIFF at 600 dpi.
#   * Cell Press / Stem Cell Reports: no text below 6 pt, lines 0.5-1.5 pt, grey fills
#     >= 10 %, palettes that stay distinct under red-green colour-vision deficiency.
#   * Dense point clouds (UMAPs, per-cell scatters) are rasterised inside the
#     PDF so files stay small while text and axes stay vector.
#   * Always aes() + scale_*_manual(), never a colour vector passed to a geom.
#   * View limits via coord_cartesian(), never scale limits (drops data).

suppressPackageStartupMessages({
  library(ggplot2)
  library(ragg)
  library(systemfonts)
})

# ---- palettes ----------------------------------------------------------------

PAL_CONDITION <- c(undiff  = "#7B5EA7",
                   chondro = "#0E8C8C",
                   osteo   = "#E07B12")

LAB_CONDITION <- c(undiff  = "Undifferentiated",
                   chondro = "Chondrogenic",
                   osteo   = "Osteogenic")

# Donors: muted, distinct from the condition hues
PAL_DONOR <- c(D1 = "#3E5C76", D2 = "#C8566B", D3 = "#7A9E3B", D4 = "#D4A62A",
               P1 = "#5B4636", P2 = "#A07855")

# Libraries (= GEM wells): condition colours, patient run in neutral dark grey
PAL_LIBRARY <- c(atlas_undiff  = "#7B5EA7",
                 atlas_chondro = "#0E8C8C",
                 atlas_osteo   = "#E07B12",
                 col2a1_run    = "#4D4D4D")

LAB_LIBRARY <- c(atlas_undiff  = "Undifferentiated",
                 atlas_chondro = "Chondrogenic",
                 atlas_osteo   = "Osteogenic",
                 col2a1_run    = "COL2A1 ± IGF1")

GREY  <- "#9A9A9A"   # confounders, unassigned
SOFT  <- "#E6E6E3"   # zebra stripes, backgrounds, empty tiles (Cell Press: grey fills >= 10 %)
INK   <- "#000000"

# ---- dimensions and type -----------------------------------------------------

W1  <- 85; W15 <- 114; W2 <- 174      # column widths, mm
DPI <- 600
PT  <- 7; PTS <- 6; PTL <- 8
LW  <- 0.25                            # axis / thin lines (~0.5 pt)
LWD <- 0.45                            # data lines (~1 pt)

FONT <- local({
  fams <- unique(systemfonts::system_fonts()$family)
  c("Arial", "Helvetica", "Liberation Sans", "sans")[
    c("Arial", "Helvetica", "Liberation Sans", "sans") %in% c(fams, "sans")][1]
})

mm_to_in <- function(x) x / 25.4
gs <- function(pt) pt / .pt            # pt -> ggplot text size units

# ---- theme -------------------------------------------------------------------

theme_pub <- function(base = PT, legend = "none") {
  theme_minimal(base_size = base, base_family = FONT) +
    theme(
      text              = element_text(colour = INK),
      plot.title        = element_blank(),
      plot.subtitle     = element_blank(),
      panel.grid        = element_blank(),
      panel.background  = element_blank(),
      plot.background   = element_rect(fill = "white", colour = NA),
      axis.line         = element_line(colour = INK, linewidth = LW),
      axis.ticks        = element_line(colour = INK, linewidth = LW),
      axis.ticks.length = unit(1.4, "pt"),
      axis.text         = element_text(colour = INK, size = base),
      axis.text.x       = element_text(margin = margin(t = 1.2)),
      axis.text.y       = element_text(margin = margin(r = 1.2)),
      axis.title        = element_text(colour = INK, size = base),
      axis.title.x      = element_text(margin = margin(t = 2.5)),
      axis.title.y      = element_text(margin = margin(r = 2.5)),
      strip.text        = element_text(colour = INK, size = base, hjust = 0,
                                       margin = margin(b = 1.5)),
      strip.placement   = "outside",
      panel.spacing     = unit(2.5, "mm"),
      legend.position   = legend,
      legend.title      = element_text(size = base),
      legend.text       = element_text(size = base),
      legend.key.size   = unit(2.5, "mm"),
      plot.margin       = margin(2, 2, 1.5, 2)
    )
}

# Theme for embeddings (UMAP): no axes, a small arrow-free corner label is
# added by the figure script if wanted.
theme_embedding <- function(base = PT) {
  # the x/y-specific elements must be blanked too: theme_pub sets them
  # explicitly and they would override the generic ones
  theme_pub(base) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text = element_blank(), axis.text.x = element_blank(),
          axis.text.y = element_blank(), axis.title = element_blank(),
          axis.title.x = element_blank(), axis.title.y = element_blank())
}

# Rasterise a dense layer inside a vector PDF
raster <- function(layer, dpi = DPI) ggrastr::rasterise(layer, dpi = dpi)

# ---- labels ------------------------------------------------------------------

# Compact number format: 12,345
fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")

# ---- saving ------------------------------------------------------------------

# Save one panel (or a composed sheet) as PDF + PNG.
#   p        ggplot / patchwork object
#   dir      output directory
#   name     file stem
#   width    mm; height mm
#   letters  optional data.frame(lab, x, y) in mm from the top-left corner;
#            drawn with grid so they never collide with axis titles
save_pub <- function(p, dir, name, width = W1, height = 60, letters = NULL) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  draw <- function() {
    print(p)
    if (!is.null(letters)) {
      grid::grid.text(letters$lab,
                      x = grid::unit(letters$x, "mm"),
                      y = grid::unit(1, "npc") - grid::unit(letters$y, "mm"),
                      just = c("left", "top"),
                      gp = grid::gpar(fontfamily = FONT, fontface = "bold",
                                      fontsize = PTL, col = INK))
    }
  }
  grDevices::cairo_pdf(file.path(dir, paste0(name, ".pdf")),
                       width = mm_to_in(width), height = mm_to_in(height),
                       family = FONT)
  draw(); invisible(grDevices::dev.off())
  ragg::agg_png(file.path(dir, paste0(name, ".png")),
                width = mm_to_in(width), height = mm_to_in(height),
                units = "in", res = DPI, background = "white")
  draw(); invisible(grDevices::dev.off())
  # TIFF (LZW): the format Stem Cell Reports prefers for submission and production
  ragg::agg_tiff(file.path(dir, paste0(name, ".tif")),
                 width = mm_to_in(width), height = mm_to_in(height),
                 units = "in", res = DPI, background = "white", compression = "lzw")
  draw(); invisible(grDevices::dev.off())
  message(sprintf("  saved %-34s %3.0f x %3.0f mm", name, width, height))
  invisible(file.path(dir, paste0(name, c(".pdf", ".png", ".tif"))))
}

# ---- grid / card design system (skill usc-figure-style, agreed 2026-09-24) ----
# Every panel is a card: the container draws frame, title and panel letter, so
# cards in a row have equal size and aligned titles whatever the plot's aspect.

T_S <- 6; T_M <- 7                              # the two text sizes (+ PTL letters)
FRAME <- "#A6A6A6"; RULE <- "#7F7F7F"; LW_F <- 0.5   # card frame ~1.4 pt
CELL_GRID <- "#EDEDED"
PAL_DIV <- c(low = "#3B6FB6", mid = "white", high = "#C0392B")   # scaled expression, deltas
PAL_SEQ <- c(low = "#F5F5F3", high = "#0E8C8C")                  # fractions / composition

theme_grid <- function() {
  theme_pub(base = T_S) + theme(
    text = element_text(colour = INK, size = T_S), axis.text = element_text(colour = INK, size = T_S),
    axis.title = element_text(size = T_S), legend.text = element_text(size = T_S),
    legend.title = element_text(size = T_S, face = "bold"), legend.key.size = unit(2.2, "mm"),
    legend.background = element_blank(), legend.margin = margin(2, 3, 2, 3),
    strip.text = element_text(size = T_S, hjust = 0.5),
    plot.background = element_blank(), plot.margin = margin(1, 6, 1, 1))
}

theme_tile <- function() {
  theme_grid() + theme(
    axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank(),
    axis.text.x = element_blank(), axis.text.y = element_blank(), axis.title = element_blank(),
    axis.title.x = element_blank(), axis.title.y = element_blank(), aspect.ratio = 1)
}

# square x/y window around an embedding, so every UMAP tile is a true square
square_limits <- function(x, y, pad = 0.05) {
  cx <- mean(range(x)); cy <- mean(range(y)); h <- max(diff(range(x)), diff(range(y))) * (0.5 + pad)
  list(x = c(cx - h, cx + h), y = c(cy - h, cy + h))
}

# square UMAP tile: larger points, no axes, cell count bottom right, legend right
umap_tile <- function(d, x, y, colour, pal, labels = waiver(), n_col = 1, pt = 0.32,
                      show_n = TRUE, legend = TRUE) {
  lim <- square_limits(d[[x]], d[[y]])
  p <- ggplot(d, aes(.data[[x]], .data[[y]], colour = .data[[colour]])) +
    raster(geom_point(size = pt, stroke = 0)) +
    scale_colour_manual(values = pal, labels = labels, name = NULL) +
    coord_equal(xlim = lim$x, ylim = lim$y, expand = FALSE, clip = "off") + theme_tile() +
    theme(legend.position = if (legend) "right" else "none", legend.box.spacing = unit(1, "mm"),
          legend.margin = margin(0, 0, 0, 0)) +
    guides(colour = guide_legend(ncol = n_col, override.aes = list(size = 1.6)))
  # cell count above the square's top-right corner, outside the data (never covers points) and
  # clear of legends placed right or below
  if (show_n) p <- p + annotate("text", x = lim$x[2], y = lim$y[2] + 0.015 * diff(lim$y),
                                label = paste(fmt_n(nrow(d)), "cells"), hjust = 1, vjust = 0,
                                size = gs(T_XS), family = FONT) +
    theme(plot.margin = margin(3.5, 6, 1, 1))
  p
}

# section header: thin rule with a centred bold title
header <- function(label) {
  half <- 0.006 * nchar(label) + 0.015
  p <- ggplot() + annotate("segment", x = 0, xend = 1, y = 0, yend = 0, colour = RULE, linewidth = LW_F) +
    annotate("rect", xmin = 0.5 - half, xmax = 0.5 + half, ymin = -0.9, ymax = 0.9, fill = "white") +
    annotate("text", x = 0.5, y = 0, label = label, size = gs(T_M), family = FONT, fontface = "bold") +
    coord_cartesian(xlim = c(0, 1), ylim = c(-1, 1), expand = FALSE) + theme_void()
  patchwork::wrap_elements(full = p)
}

# card: frame + title + panel letter drawn by the container. The title sits in
# a fixed 4-mm strip above the plot, centred on the card, reserved and aligned in every card
card <- function(p, title = NULL, tag = NULL) {
  inner <- p
  if (!is.null(title)) {
    strip <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = title, size = gs(T_M), family = FONT,
               fontface = "bold", colour = INK) +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void()
    # p is wrapped so the title strip spans the whole card (title centred on the frame)
    inner <- strip / patchwork::wrap_elements(full = p) +
      patchwork::plot_layout(heights = grid::unit(c(4, 1), c("mm", "null"))) +
      patchwork::plot_annotation(theme = theme(plot.background = element_blank()))
  }
  patchwork::wrap_elements(full = inner) + labs(tag = tag) +
    theme(plot.background = element_rect(colour = FRAME, fill = "white", linewidth = LW_F),
          plot.margin = margin(5, 10, 6, 6),
          plot.tag = element_text(size = PTL, face = "bold", family = FONT, colour = INK),
          plot.tag.position = c(0.02, 0.975))
}

# equal gutters between cards in a row: cards_row(c1, c2, c3, widths = c(1, 1, 1))
cards_row <- function(..., widths = NULL, gutter = 0.025) {
  cs <- list(...); n <- length(cs)
  w <- if (is.null(widths)) rep(1, n) else widths
  parts <- list(); ww <- c()
  for (i in seq_len(n)) {
    parts <- c(parts, list(cs[[i]])); ww <- c(ww, w[i])
    if (i < n) { parts <- c(parts, list(patchwork::plot_spacer())); ww <- c(ww, gutter) }
  }
  patchwork::wrap_plots(parts, nrow = 1, widths = ww)
}

# colour anchors: small squares in front of row labels (y = factor column),
# placed at x = x_pos; add after the discrete layers of a plot. `extra` adds
# columns to the anchor data, e.g. list(cond = "Undiff.") to draw them only in
# the first facet.
colour_anchors <- function(levels_y, keys, pal, x_pos, size = 1.8, extra = NULL) {
  d <- data.frame(yy = factor(levels_y, levels = levels_y), key = keys)
  for (nm in names(extra)) d[[nm]] <- extra[[nm]]
  geom_point(data = d, aes(x = x_pos, y = yy, colour = key), shape = 15, size = size,
             inherit.aes = FALSE, show.legend = FALSE)
}

# ---- one visual language for all matrices and colour bars (2026-09-24, "klare Linie") ----
T_XS <- 6                                        # numbers inside tiles and cell counts (Cell Press: text 6-8 pt)

# display labels shared by all figures (config/labels.yaml)
LABELS <- local({ f <- here::here("config", "labels.yaml"); if (file.exists(f)) yaml::read_yaml(f) else list() })
lab_of <- function(x, set) {
  m <- unlist(LABELS[[set]]); out <- unname(m[x]); out[is.na(out)] <- x[is.na(out)]; out
}

# colour bar in the same format everywhere: vertical, 2 x 12 mm, title on top
guide_bar <- function(direction = "vertical") {
  v <- direction == "vertical"
  guide_colourbar(title.position = if (v) "top" else "left", direction = direction, theme = theme(
    legend.key.width = unit(if (v) 2 else 12, "mm"), legend.key.height = unit(if (v) 12 else 2, "mm"),
    legend.ticks = element_blank(), legend.frame = element_blank(),
    legend.title = element_text(size = T_S, face = "bold", margin = if (v) margin(b = 5) else margin(r = 4),
                                vjust = if (v) 0.5 else 0.9)))
}
# Legend placement: right of a matrix by default. When the width limits the tiles (narrow card,
# tall matrix), the bar goes below, horizontal, title left, so the square tiles can grow.
# Use together with scale_fill_*(bar = "horizontal").
legend_below <- function() theme(legend.position = "bottom", legend.box.spacing = unit(1.5, "mm"),
                                 legend.margin = margin(0, 0, 0, 0))
# fractions and compositions (0-100 %)
scale_fill_seq <- function(name = "% of cells", limits = c(0, 100), breaks = NULL, na.value = "white",
                           bar = "vertical", ...) {
  if (is.null(breaks)) breaks <- c(limits[1], mean(limits), limits[2])
  scale_fill_gradient(low = PAL_SEQ[["low"]], high = PAL_SEQ[["high"]], limits = limits, breaks = breaks,
                      oob = scales::squish, na.value = na.value, name = name, guide = guide_bar(bar), ...)
}
# signed values (scaled expression, deltas, deviations, correlations): symmetric
scale_fill_div <- function(name, lim, breaks = c(-lim, 0, lim), labels = waiver(), na.value = "white",
                           bar = "vertical", ...) {
  scale_fill_gradient2(low = PAL_DIV[["low"]], mid = PAL_DIV[["mid"]], high = PAL_DIV[["high"]],
                       midpoint = 0, limits = c(-lim, lim), breaks = breaks, labels = labels,
                       oob = scales::squish, na.value = na.value, name = name, guide = guide_bar(bar), ...)
}
# white text on dark tiles
dark_seq <- function(v, limits = c(0, 100)) (v - limits[1]) / diff(limits) >= 0.55
dark_div <- function(v, lim) abs(v) / lim >= 0.6
dark_colour <- function(hex) {
  rgb <- grDevices::col2rgb(hex) / 255
  (0.2126 * rgb[1, ] + 0.7152 * rgb[2, ] + 0.0722 * rgb[3, ]) < 0.45
}

# Square-tile matrix with blocks. d holds one row per tile; x / y are the
# column / row labels, xblock / yblock optional block columns (blocks and
# labels follow factor level order; rows run top to bottom). Blocks are set
# apart by gaps: x-block titles above, y-block titles as a text row at the
# block's top left (yblock_labels = "row"), left of the row labels ("side"),
# right of the matrix inside the panel ("right") or not at all ("none", gaps
# only). label = column with the text in the tile, dark = logical column for
# white text, frame = column with "solid"/"dashed"/NA (tile marked),
# anchors = named colours keyed by the row label (colour squares). complete =
# TRUE draws missing tiles white; size = column switches to a dot plot (circle
# area, e.g. % expressing). The returned plot's data has the tile
# positions in .x / .y, so callers can add layers (e.g. block frames).
tile_matrix <- function(d, x, y, fill, label = NULL, dark = NULL, xblock = NULL, yblock = NULL,
                        frame = NULL, anchors = NULL, complete = FALSE, gap = 0.5, size = NULL,
                        max_size = 3, xblock_labels = TRUE, yblock_labels = c("row", "side", "right", "none"),
                        x_vertical = NULL, y_right = FALSE, italic_x = FALSE, italic_y = FALSE) {
  as_f <- function(v) if (is.factor(v)) v else factor(v, levels = unique(v))
  yblock_labels <- match.arg(yblock_labels)
  d <- as.data.frame(d)
  d$.xl <- as_f(d[[x]]); d$.yl <- as_f(d[[y]])
  d$.xb <- if (is.null(xblock)) factor("") else as_f(d[[xblock]])
  d$.yb <- if (is.null(yblock)) factor("") else as_f(d[[yblock]])
  kx <- unique(d[, c(".xb", ".xl")]); kx <- kx[order(as.integer(kx$.xb), as.integer(kx$.xl)), ]
  kx$.x <- seq_len(nrow(kx)) + (as.integer(droplevels(kx$.xb)) - 1) * gap
  ky <- unique(d[, c(".yb", ".yl")]); ky <- ky[order(as.integer(ky$.yb), as.integer(ky$.yl)), ]
  ybl <- NULL; cur <- 0; bprev <- NULL
  ky$.y <- NA_real_
  for (i in seq_len(nrow(ky))) {
    b <- as.character(ky$.yb[i])
    if (!identical(b, bprev)) {
      if (!is.null(bprev)) cur <- cur - gap
      if (!is.null(yblock) && yblock_labels == "row") { cur <- cur - 1; ybl <- rbind(ybl, data.frame(lab = b, y = cur)) }
      bprev <- b
    }
    cur <- cur - 1; ky$.y[i] <- cur
  }
  if (complete) {
    grid <- merge(kx, ky, by = NULL)
    grid <- grid[as.character(grid$.xb) != "" | TRUE, ]
    have <- paste(d$.xb, d$.xl, d$.yb, d$.yl)
    miss <- grid[!paste(grid$.xb, grid$.xl, grid$.yb, grid$.yl) %in% have, c(".xb", ".xl", ".yb", ".yl")]
    if (nrow(miss)) {
      add <- d[rep(1, nrow(miss)), , drop = FALSE]; add[] <- NA
      add[, c(".xb", ".xl", ".yb", ".yl")] <- miss
      d <- rbind(d, add)
    }
  }
  d$.x <- kx$.x[match(paste(d$.xb, d$.xl), paste(kx$.xb, kx$.xl))]
  d$.y <- ky$.y[match(paste(d$.yb, d$.yl), paste(ky$.yb, ky$.yl))]
  top <- max(c(ky$.y, ybl$y)) + 0.5
  xlim <- c(if (!is.null(anchors) && !y_right) -0.2 else 0.5,
            max(kx$.x) + (if (!is.null(anchors) && y_right) 1.2 else 0.5) +
              if (!is.null(yblock) && yblock_labels == "right") 1.4 else 0)
  ylim <- c(min(ky$.y) - 0.5, top + if (!is.null(xblock) && xblock_labels) 1.1 else 0)
  if (is.null(x_vertical)) x_vertical <- max(nchar(as.character(kx$.xl))) > 3
  p <- ggplot(d, aes(.x, .y))
  if (is.null(size)) {
    p <- p + geom_tile(aes(fill = .data[[fill]]), width = 1, height = 1, colour = "white", linewidth = 0.4)
  } else {                                      # dot mode: grid box + circle (size = column)
    p <- p + geom_tile(fill = NA, colour = CELL_GRID, linewidth = 0.2, width = 1, height = 1) +
      geom_point(data = d[!is.na(d[[size]]), ], aes(size = .data[[size]], fill = .data[[fill]]),
                 shape = 21, stroke = 0.2, colour = "grey30") +
      scale_size_area(max_size = max_size, limits = c(0, 100), breaks = c(10, 50, 90),
                      name = "% expressing")
  }
  if (!is.null(frame)) {
    fr <- d[!is.na(d[[frame]]), ]
    p <- p + geom_tile(data = fr[fr[[frame]] == "solid", ], fill = NA, colour = INK, linewidth = 0.45,
                       width = 0.84, height = 0.84) +
      geom_tile(data = fr[fr[[frame]] == "dashed", ], fill = NA, colour = INK, linewidth = 0.35,
                linetype = "22", width = 0.84, height = 0.84)
  }
  if (!is.null(label)) {
    dl <- d[!is.na(d[[label]]) & d[[label]] != "", ]
    txt_col <- if (is.null(dark)) INK else ifelse(dl[[dark]] %in% TRUE, "white", INK)
    p <- p + geom_text(data = dl, aes(label = .data[[label]]), size = gs(T_XS), family = FONT,
                       colour = txt_col)
  }
  if (!is.null(xblock) && xblock_labels) {
    xb <- stats::aggregate(.x ~ .xb, data = kx, FUN = mean)
    p <- p + annotate("text", x = xb$.x, y = top + 0.55, label = as.character(xb$.xb), size = gs(T_S),
                      family = FONT, colour = INK)
  }
  if (!is.null(yblock) && yblock_labels == "side") {       # block title left of the row labels
    yb <- stats::aggregate(.y ~ .yb, data = ky, FUN = mean)
    p <- p + annotate("text", x = xlim[1] - 1.4, y = yb$.y, label = as.character(yb$.yb), hjust = 1,
                      size = gs(T_S), family = FONT, colour = INK)
  }
  if (!is.null(yblock) && yblock_labels == "right") {      # block title right of the matrix, in the panel
    yb <- stats::aggregate(.y ~ .yb, data = ky, FUN = mean)
    p <- p + annotate("text", x = max(kx$.x) + 0.8, y = yb$.y, label = as.character(yb$.yb), hjust = 0,
                      size = gs(T_S), family = FONT, colour = INK)
  }
  if (!is.null(ybl)) p <- p + annotate("text", x = xlim[1], y = ybl$y, label = ybl$lab, hjust = 0,
                                       size = gs(T_S), family = FONT, fontface = "bold", colour = INK)
  if (!is.null(anchors)) {
    an <- ky[as.character(ky$.yl) %in% names(anchors), ]
    ax <- if (y_right) max(kx$.x) + 0.85 else 0.15   # square anchor tile inside the panel
    p <- p + annotate("tile", x = ax, y = an$.y, width = 0.42, height = 0.42,
                      fill = unname(anchors[as.character(an$.yl)]))
  }
  p + scale_x_continuous(breaks = kx$.x, labels = as.character(kx$.xl), expand = c(0, 0)) +
    scale_y_continuous(breaks = ky$.y, labels = as.character(ky$.yl), expand = c(0, 0),
                       position = if (y_right) "right" else "left") +
    coord_equal(xlim = xlim, ylim = ylim, expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) + theme_grid() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
          legend.position = "right", legend.box.spacing = unit(2, "mm"),
          axis.text.x = if (x_vertical) element_text(angle = 90, hjust = 1, vjust = 0.5,
                                                     face = if (italic_x) "italic" else "plain")
                        else element_text(face = if (italic_x) "italic" else "plain"),
          axis.text.y = element_text(face = if (italic_y) "italic" else "plain",
                                     margin = if (y_right) margin(l = 1.5) else margin(r = 1.5)))
}

# compact decimals for tile labels: 0.12 -> ".12", -0.12 -> "-.12"
fmt_signed <- function(v, digits = 2) sub("^(-?)0[.]", "\\1.", formatC(v, format = "f", digits = digits))
