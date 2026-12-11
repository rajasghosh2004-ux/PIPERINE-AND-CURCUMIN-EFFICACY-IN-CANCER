# ---- Limitations ranked by consequence for the conclusions (thesis schematic) ----
library(ggplot2)

out_dir <- Sys.getenv("LIM_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
use_ragg <- requireNamespace("ragg", quietly = TRUE)

# ---------- palette ----------
DARK <- "#1E2A38"; ORANGE <- "#F4A700"; LIGHT <- "#EDEFF2"; GREY <- "#5C6773"
GREENBOX <- "#DCF0E3"; GREENTXT <- "#1B5E3A"; GREENLAB <- "#2E7D4F"
INK <- "#1A2430"; SUB <- "#6B7280"; BODYDARK <- "#2B3642"

# ---------- geometry helpers (canvas = 950 x 670 px, y points downwards) ----------
rrect <- function(x0, y0, x1, y1, r, n = 14) {
  a <- seq(0, pi / 2, length.out = n)
  cx <- c(x1 - r, x0 + r, x0 + r, x1 - r); cy <- c(y1 - r, y1 - r, y0 + r, y0 + r)
  st <- c(0, pi / 2, pi, 3 * pi / 2)
  do.call(rbind, lapply(1:4, function(i)
    data.frame(x = cx[i] + r * cos(st[i] + a), y = cy[i] + r * sin(st[i] + a))))
}
circle <- function(cx, cy, r, n = 60) { t <- seq(0, 2 * pi, length.out = n); data.frame(x = cx + r * cos(t), y = cy + r * sin(t)) }
poly_id <- 0
polys <- list()
add_poly <- function(df, fill, col = NA, lw = 0) {
  poly_id <<- poly_id + 1
  df$id <- poly_id; df$fill <- fill; df$col <- col; df$lw <- lw
  polys[[poly_id]] <<- df
}
paths <- list()
add_path <- function(x, y, col, lw = 1) paths[[length(paths) + 1]] <<- data.frame(x = x, y = y, col = col, lw = lw, id = length(paths) + 1)
texts <- list()
px2mm <- 0.72 / 2.845                      # 1 canvas px = 0.72 pt
have_sf <- requireNamespace("systemfonts", quietly = TRUE)
text_w_px <- function(label, px, face) {           # rendered width in canvas px
  if (!have_sf) return(0)
  sh <- suppressWarnings(systemfonts::shape_string(label, family = "sans", weight = if (face == "bold") "bold" else "normal", size = px * 0.72))
  1.12 * sh$metrics$width / 0.72      # 12% safety margin: renderer widths differ slightly
}
add_text <- function(x, y, label, px = 14, col = INK, face = "plain", hjust = 0, angle = 0, maxw = NULL) {
  if (!is.null(maxw)) while (px > 8 && text_w_px(label, px, face) > maxw) px <- px - 0.25   # shrink to fit box
  texts[[length(texts) + 1]] <<- data.frame(x = x, y = y, label = label, size = px * px2mm,
                                            col = col, face = face, hjust = hjust, angle = angle)
}
spaced <- function(s) paste(strsplit(s, "")[[1]], collapse = "\u200a")   # letter-spacing

# ---------- header ----------
add_text(62, 24, "Limitations ranked by consequence for the conclusions", 27, INK, "bold")
add_text(62, 62, "What each limitation affects, and what the data still support. Darker, larger cards carry greater consequence.", 14.5, SUB, maxw = 862)
add_text(30, 160, spaced("HIGHER CONSEQUENCE"), 13, GREY, "bold", 0.5, 270)
add_text(30, 300, "\u2193", 15, GREY, "bold", 0.5, 0)
add_text(30, 440, spaced("LOWER CONSEQUENCE"), 13, GREY, "bold", 0.5, 270)

# ---------- top cards ----------
top <- list(
  list(x0 = 62, x1 = 343, n = "1", title = "Exposure", icon = "flask",
       body = c("50\u20131000 \u00b5M exceeds most published", "IC\u2085\u2080 values (25\u2013415.2 \u00b5M) and",
                "piperine\u2019s solubility (about 140 \u00b5M).", "Curcumin precipitates on dilution."),
       bpx = 14.5, bstep = 23, aff_y = 292,
       aff = c("Potency, selectivity, dose-matched", "comparison with the reference drugs"),
       sup = "Cytotoxicity"),
  list(x0 = 354, x1 = 636, n = "2", title = "Replication", icon = "layers",
       body = c("Replication unit = independent experiment,", "not well or cell. Some flow groups appear",
                "to be single replicates (piperine+curcumin", "& piperine+curcumin+doxorubicin). MTT",
                "series differed in magnitude in MDA cells", "(piperine 1000 \u00b5M, 48 h: 39.09 \u00b1 12.26%",
                "vs 9.41 \u00b1 0.95%)."),
       bpx = 13.5, bstep = 19.5, aff_y = 322,
       aff = c("Precise viability values"), sup = "Direction and order of effect"),
  list(x0 = 646, x1 = 924, n = "3", title = "Assay specificity", icon = "search",
       body = c("No cell-free MTT control (curcumin can", "reduce MTT). Curcumin fluorescence",
                "may interfere with Annexin V-FITC.", "Harvesting may inflate PI-positive",
                "counts. No caspase confirmation."),
       bpx = 14, bstep = 23, aff_y = 304,
       aff = c("The mode-of-death claim"), sup = "Annexin V-positive phenotype")
)
ytop <- 87; ybot <- 411
for (cd in top) {
  add_poly(rrect(cd$x0, ytop, cd$x1, ybot, 13), DARK)
  add_poly(circle(cd$x0 + 34, 122, 20), ORANGE)
  add_text(cd$x0 + 34, 122.5, cd$n, 21, DARK, "bold", 0.5)
  add_text(cd$x0 + 66, 122, cd$title, 21, "white", "bold", maxw = cd$x1 - 60 - (cd$x0 + 66))
  add_text(cd$x0 + 16, 163, spaced("LIMIT"), 11, ORANGE, "bold")
  for (i in seq_along(cd$body)) add_text(cd$x0 + 16, 184 + (i - 1) * cd$bstep, cd$body[i], cd$bpx, "white", maxw = cd$x1 - cd$x0 - 30)
  add_text(cd$x0 + 16, cd$aff_y, spaced("AFFECTS"), 11, ORANGE, "bold")
  for (i in seq_along(cd$aff)) add_text(cd$x0 + 16, cd$aff_y + 21 + (i - 1) * 22, cd$aff[i], cd$bpx, "white", maxw = cd$x1 - cd$x0 - 30)
  add_poly(rrect(cd$x0 + 14, 357, cd$x1 - 14, 398, 6), GREENBOX)
  add_text(cd$x0 + 28, 369, spaced("STILL SUPPORTED"), 9.5, GREENLAB, "bold")
  add_text(cd$x0 + 28, 386, cd$sup, 13.5, GREENTXT, "bold", maxw = cd$x1 - cd$x0 - 56)
  cx <- cd$x1 - 38; cy <- 122
  if (cd$icon == "flask") {
    add_poly(data.frame(x = cx + c(-5, 5, 5, 15, 15, 12, -12, -15, -15, -5), y = cy + c(-17, -17, -6, 12, 15, 18, 18, 15, 12, -6)), "white")
    add_poly(rrect(cx - 8, cy - 21, cx + 8, cy - 16, 2), "white")
    add_path(cx + c(-10, 10), cy + c(5, 5), DARK, 1.6)
  } else if (cd$icon == "layers") {
    add_poly(rrect(cx - 6, cy - 17, cx + 17, cy + 6, 4), "white")
    add_poly(rrect(cx - 17, cy - 6, cx + 6, cy + 17, 4), "white", DARK, 1.6)
  } else {
    add_poly(circle(cx - 3, cy - 3, 11), NA, "white", 3.2)
    add_path(cx + c(5, 16), cy + c(5, 16), "white", 3.6)
  }
}

# ---------- bottom cards ----------
bot <- list(
  list(x0 = 62, x1 = 265, n = "4", title = c("Model scope"), icon = "dna",
       body = c("One cell line per cancer type.", "Flow cytometry and qPCR in", "HL-60 cells only.")),
  list(x0 = 281, x1 = 484, n = "5", title = c("No normal-cell", "control"), icon = "shield",
       body = c("No non-malignant comparator,", "so selectivity cannot be", "assessed.")),
  list(x0 = 501, x1 = 704, n = "6", title = c("qPCR design"), icon = "tube",
       body = c("Unvalidated GAPDH, unverified", "amplification efficiency, n = 3,", "single time point (24 hours", "only): preliminary.")),
  list(x0 = 720, x1 = 924, n = "7", title = c("Translation"), icon = "person",
       body = c("In vitro doses cannot be", "extrapolated directly. Oral", "curcumin reaches only low", "plasma levels."))
)
yb0 <- 428; yb1 <- 578
for (cd in bot) {
  add_poly(rrect(cd$x0, yb0, cd$x1, yb1, 12), LIGHT)
  add_poly(circle(cd$x0 + 28, 459, 18), GREY)
  add_text(cd$x0 + 28, 459.5, cd$n, 18, "white", "bold", 0.5)
  for (i in seq_along(cd$title)) add_text(cd$x0 + 54, (if (length(cd$title) == 1) 459 else 450 + (i - 1) * 21), cd$title[i], 16, INK, "bold", maxw = cd$x1 - cd$x0 - 54 - 52)
  for (i in seq_along(cd$body)) add_text(cd$x0 + 16, 496 + (i - 1) * 19, cd$body[i], 12.5, BODYDARK, maxw = cd$x1 - cd$x0 - 30)
  cx <- cd$x1 - 32; cy <- 459
  if (cd$icon == "dna") {
    t <- seq(-1, 1, length.out = 40)
    add_path(cx + 7 * sin(t * pi), cy + 14 * t, GREY, 2.2); add_path(cx - 7 * sin(t * pi), cy + 14 * t, GREY, 2.2)
    for (k in c(-0.75, -0.25, 0.25, 0.75)) add_path(cx + c(-1, 1) * 7 * sin(k * pi), rep(cy + 14 * k, 2), GREY, 1.6)
  } else if (cd$icon == "shield") {
    add_poly(data.frame(x = cx + c(-11, 0, 11, 11, 0, -11), y = cy + c(-12, -16, -12, 2, 16, 2)), GREY)
    add_path(c(cx, cx), c(cy - 14, cy + 13), LIGHT, 1.6)
  } else if (cd$icon == "tube") {
    th <- -pi / 4; R <- function(px, py) data.frame(x = cx + px * cos(th) - py * sin(th), y = cy + px * sin(th) + py * cos(th))
    add_poly(R(c(-15, 11, 11, -15), c(-4.5, -4.5, 4.5, 4.5)), GREY)
    add_poly(R(c(11, 15, 15, 11), c(-6.5, -6.5, 6.5, 6.5)), GREY)
    add_path(R(c(-14, 8), c(0, 0))$x, R(c(-14, 8), c(0, 0))$y, LIGHT, 1.4)
  } else {
    add_poly(circle(cx - 3, cy - 9, 6), GREY)
    add_poly(data.frame(x = cx + c(-13, -11, -3, 7, 9, 7, -13), y = cy + c(15, 4, -1, -1, 4, 15, 15)), GREY)
    add_poly(circle(cx + 10, cy + 8, 5), GREY, LIGHT, 1.4)
  }
}

# ---------- footer ----------
add_poly(rrect(62, 596, 924, 655, 10), ORANGE)
add_text(82, 616, "None of these overturns the central finding: a reproducible cytotoxic effect of piperine and curcumin in both cell lines.", 13.8, INK, "bold", maxw = 842)
add_text(82, 639, "Each limitation maps to an experiment in Section 6.7.", 13.8, INK, "bold")

# ---------- assemble ----------
P <- do.call(rbind, polys); Pa <- do.call(rbind, paths); Tx <- do.call(rbind, texts)
p <- ggplot() + coord_fixed(xlim = c(0, 950), ylim = c(670, 0), expand = FALSE) +
  scale_y_reverse() + theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(0, 0, 0, 0))
for (i in unique(P$id)) {
  d <- P[P$id == i, ]
  p <- p + geom_polygon(data = d, aes(x, y), fill = d$fill[1], colour = d$col[1],
                        linewidth = if (is.na(d$col[1])) 0 else d$lw[1] * 0.26)
}
for (i in unique(Pa$id)) {
  d <- Pa[Pa$id == i, ]
  p <- p + geom_path(data = d, aes(x, y), colour = d$col[1], linewidth = d$lw[1] * 0.26, lineend = "round")
}
p <- p + geom_text(data = Tx, aes(x, y, label = label), size = Tx$size, colour = Tx$col,
                   fontface = Tx$face, hjust = Tx$hjust, angle = Tx$angle, family = "sans", vjust = 0.5)

png_dev <- if (use_ragg) ragg::agg_png else "png"
ggsave(file.path(out_dir, "Limitations_schematic.png"), p, device = png_dev, width = 9.5, height = 6.7, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Limitations_schematic.pdf"), p, device = if (use_ragg) cairo_pdf else "pdf", width = 9.5, height = 6.7, bg = "white")