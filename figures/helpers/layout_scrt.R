# layout_scrt.R -- shared layout rules of the short-report figures
# One tile size for every matrix, fixed panel sizes in mm, card widths/heights in mm.
# Sourced after R/setup.R.

suppressPackageStartupMessages({ library(patchwork); library(ggh4x) })

W_SCRT <- 170          # SCRT full page width (mm)
TILE   <- 4.4          # every heatmap / dot-plot cell, every figure (mm)
GUT    <- 3.5          # gutter between cards (mm)
HDR    <- 6            # section header height (mm)

# fix a tile_matrix() (or any coord_equal plot) to TILE mm per data unit
fix_tiles <- function(p, tile = TILE) {
  lim <- p$coordinates$limits
  p + ggh4x::force_panelsizes(cols = unit(diff(lim$x) * tile, "mm"), rows = unit(diff(lim$y) * tile, "mm"))
}
# fix a panel to an absolute size (mm)
fix_panel <- function(p, w, h = w) p + ggh4x::force_panelsizes(cols = unit(w, "mm"), rows = unit(h, "mm"))

# one row of cards with absolute widths (mm); gutters GUT between them; sums to W_SCRT
row_mm <- function(cards, widths) {
  stopifnot(abs(sum(widths) + GUT * (length(widths) - 1) - W_SCRT) < 0.01)
  parts <- list(); ww <- c()
  for (i in seq_along(cards)) {
    parts <- c(parts, list(cards[[i]])); ww <- c(ww, widths[i])
    if (i < length(cards)) { parts <- c(parts, list(plot_spacer())); ww <- c(ww, GUT) }
  }
  wrap_plots(parts, nrow = 1, widths = ww)
}
# remaining width for the last card of a row
rest <- function(...) W_SCRT - sum(c(...)) - GUT * length(c(...))

# stack headers and rows; heights in mm
sheet_mm <- function(blocks, heights) {
  wrap_plots(blocks, ncol = 1, heights = heights)
}

# donor names as coloured bold axis labels (rows)
donor_y <- function(levels) theme(axis.text.y = element_text(face = "bold", colour = PAL_DONOR[levels]))

# ---- SCRT text rules (2026-12-09) -----------------------------------------------------------------
# Gene symbols in italics everywhere: a token is a gene if it ends in "+" (state / cluster names such as
# "THY1+ KRT19+", "DCN+ matrix", "MMP7+") or is listed in GENE_TOKENS. Returns plotmath strings
# (use parse = TRUE) or, via lab_expr(), an expression vector for scale labels.
GENE_TOKENS <- c("COL2A1")
gene_pm <- function(x, bold = FALSE) {
  it <- if (bold) "bolditalic" else "italic"
  vapply(x, function(s) {
    tok <- strsplit(s, " ", fixed = TRUE)[[1]]
    # plotmath ignores fontface for quoted strings, so bold text is wrapped in bold() explicitly
    q <- function(t) { s <- paste0('"', gsub('"', "'", t, fixed = TRUE), '"'); if (bold) paste0("bold(", s, ")") else s }
    pm <- vapply(tok, function(t) {
      core <- sub("^([(]?)(.*?)([,;:)]*)$", "\\2", t, perl = TRUE)
      pre <- sub("^([(]?).*$", "\\1", t); post <- sub("^.*?([,;:)]*)$", "\\1", t, perl = TRUE)
      if (grepl("^[A-Z][A-Z0-9-]*[0-9A-Z][+]$", core)) g <- sprintf('%s("%s")*%s', it, sub("[+]$", "", core), q("+"))
      else if (core %in% GENE_TOKENS) g <- sprintf('%s("%s")', it, core)
      else return(q(t))
      paste0(if (nzchar(pre)) paste0(q(pre), "*") else "", g, if (nzchar(post)) paste0("*", q(post)) else "")
    }, "")
    paste(pm, collapse = "~")
  }, "", USE.NAMES = FALSE)
}
lab_expr <- function(x, bold = FALSE) parse(text = gene_pm(x, bold))

# card / header with italic genes and lowercase panel letters (SCRT: parts a, b, c ...)
card2 <- function(p, title = NULL, tag = NULL) {
  cd <- card(p, title = NULL, tag = if (is.null(tag)) NULL else tolower(tag))
  if (is.null(title)) return(cd)
  strip <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = gene_pm(title, bold = TRUE), parse = TRUE, size = gs(T_M),
             family = FONT, fontface = "bold", colour = INK) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void()
  inner <- strip / patchwork::wrap_elements(full = p) +
    patchwork::plot_layout(heights = grid::unit(c(4, 1), c("mm", "null"))) +
    patchwork::plot_annotation(theme = theme(plot.background = element_blank()))
  patchwork::wrap_elements(full = inner) + labs(tag = if (is.null(tag)) NULL else tolower(tag)) +
    theme(plot.background = element_rect(colour = FRAME, fill = "white", linewidth = LW_F),
          plot.margin = margin(5, 10, 6, 6),
          plot.tag = element_text(size = PTL, face = "bold", family = FONT, colour = INK),
          plot.tag.position = c(0.02, 0.975))
}
header2 <- function(label) {
  half <- 0.006 * nchar(label) + 0.015
  p <- ggplot() + annotate("segment", x = 0, xend = 1, y = 0, yend = 0, colour = RULE, linewidth = LW_F) +
    annotate("rect", xmin = 0.5 - half, xmax = 0.5 + half, ymin = -0.9, ymax = 0.9, fill = "white") +
    annotate("text", x = 0.5, y = 0, label = gene_pm(label, bold = TRUE), parse = TRUE, size = gs(T_M),
             family = FONT, fontface = "bold") +
    coord_cartesian(xlim = c(0, 1), ylim = c(-1, 1), expand = FALSE) + theme_void()
  patchwork::wrap_elements(full = p)
}
