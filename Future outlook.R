# ---- Four experiments that address the main limitations (thesis future-outlook schematic) ----
library(ggplot2)

out_dir <- Sys.getenv("FUT_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
use_ragg <- requireNamespace("ragg", quietly = TRUE)

# ---------- palette ----------
DARK <- "#1E2A38"; ORANGE <- "#F4A700"; LIGHT <- "#EDEFF2"; GREY <- "#9AA3AE"
GREENBOX <- "#DCF0E3"; GREENTXT <- "#1B5E3A"; GREENLAB <- "#2E7D4F"
INK <- "#1A2430"; SUB <- "#6B7280"; BODYDARK <- "#2B3642"

W <- 945; H <- 695                      # canvas in px (1 px = 0.01 in), y points downwards

# ---------- helpers ----------
rrect <- function(x0, y0, x1, y1, r, n = 14) {
  a <- seq(0, pi / 2, length.out = n)
  cx <- c(x1 - r, x0 + r, x0 + r, x1 - r); cy <- c(y1 - r, y1 - r, y0 + r, y0 + r)
  st <- c(0, pi / 2, pi, 3 * pi / 2)
  do.call(rbind, lapply(1:4, function(i)
    data.frame(x = cx[i] + r * cos(st[i] + a), y = cy[i] + r * sin(st[i] + a))))
}
circle <- function(cx, cy, r, n = 60) { t <- seq(0, 2 * pi, length.out = n); data.frame(x = cx + r * cos(t), y = cy + r * sin(t)) }
polys <- list(); paths <- list(); texts <- list()
add_poly <- function(df, fill, col = NA, lw = 0) {
  df$id <- length(polys) + 1; df$fill <- fill; df$col <- col; df$lw <- lw
  polys[[length(polys) + 1]] <<- df
}
add_path <- function(x, y, col, lw = 1) paths[[length(paths) + 1]] <<- data.frame(x = x, y = y, col = col, lw = lw, id = length(paths) + 1)
px2mm <- 0.72 / 2.845
have_sf <- requireNamespace("systemfonts", quietly = TRUE)
text_w_px <- function(label, px, face, margin = 1.12) {
  if (!have_sf) return(0)
  sh <- suppressWarnings(systemfonts::shape_string(label, family = "sans",
                                                   weight = if (face == "bold") "bold" else "normal", size = px * 0.72))
  margin * sh$metrics$width / 0.72
}
add_text <- function(x, y, label, px = 14, col = INK, face = "plain", hjust = 0, maxw = NULL) {
  if (!is.null(maxw)) while (px > 8 && text_w_px(label, px, face) > maxw) px <- px - 0.25   # shrink to fit
  texts[[length(texts) + 1]] <<- data.frame(x = x, y = y, label = label, size = px * px2mm,
                                            col = col, face = face, hjust = hjust)
}
spaced <- function(s) paste(strsplit(s, "")[[1]], collapse = "\u200a")

# ---------- header ----------
add_text(15, 24, "Four experiments that address the main limitations", 26, INK, "bold", maxw = 900)
add_text(15, 63, "Numbered tags show which limitation each experiment addresses (numbering as in the Section 6.6 infographic).", 14.5, SUB, maxw = 915)

# ---------- cards ----------
cards <- list(
  list(x0 = 15,  y0 = 95,  x1 = 464, y1 = 313, L = "A", title = "Quantify the effect",
       tags = list(c(1, 1), c(4, 0), c(5, 0)), res = "Potency, synergy, selectivity",
       b = list(c("Lower, finer concentration range (confirmed solubility): IC\u2085\u2080", "at each time point"),
                c("Chou\u2013Talalay combination index with doxorubicin"),
                c("MCF-10A or PBMCs for selectivity; MCF-7 for tamoxifen"))),
  list(x0 = 481, y0 = 95,  x1 = 930, y1 = 313, L = "B", title = "Strengthen cell-fate evidence",
       tags = list(c(3, 1)), res = "Mode of death: MTT\u2013flow gap",
       b = list(c("Cell-free MTT controls; ATP or trypan blue counts"),
                c("Annexin V-APC to avoid curcumin fluorescence"),
                c("Caspase-3/PARP readout across a time course"))),
  list(x0 = 15,  y0 = 328, x1 = 464, y1 = 543, L = "C", title = "Repeat gene expression",
       tags = list(c(6, 0)), res = "Whether TNF-\u03b1 and p21 respond",
       b = list(c("Validated reference genes; efficiency curves"),
                c("3\u201324 h time course"),
                c("Protein-level readouts alongside mRNA, e.g. p21"))),
  list(x0 = 481, y0 = 328, x1 = 930, y1 = 543, L = "D", title = "Improve delivery",
       tags = list(c(1, 1), c(7, 0)), res = "Delivered dose, translation",
       b = list(c("Nanoformulation to overcome solubility limits"),
                c("Repeated dosing for unstable curcumin"),
                c("Doxorubicin-resistant sublines (chemosensitisation); 3D and", "in vivo models only afterwards")))
)
for (cd in cards) {
  add_poly(rrect(cd$x0, cd$y0, cd$x1, cd$y1, 13), DARK)
  add_poly(circle(cd$x0 + 34, cd$y0 + 36, 20), ORANGE)
  add_text(cd$x0 + 34, cd$y0 + 36.5, cd$L, 21, DARK, "bold", 0.5)
  add_text(cd$x0 + 70, cd$y0 + 36, cd$title, 21, "white", "bold", maxw = cd$x1 - cd$x0 - 85)
  add_text(cd$x0 + 17, cd$y0 + 89, spaced("ADDRESSES"), 9.5, ORANGE, "bold")
  for (k in seq_along(cd$tags)) {
    cx <- cd$x0 + 118 + (k - 1) * 31; cy <- cd$y0 + 89
    add_poly(circle(cx, cy, 13), if (cd$tags[[k]][2] == 1) ORANGE else GREY)
    add_text(cx, cy + 0.5, as.character(cd$tags[[k]][1]), 14, if (cd$tags[[k]][2] == 1) DARK else "white", "bold", 0.5)
  }
  # green "would resolve" box
  bx0 <- cd$x0 + 226; bx1 <- cd$x1 - 17; by0 <- cd$y0 + 66; by1 <- cd$y0 + 112
  add_poly(rrect(bx0, by0, bx1, by1, 7), GREENBOX)
  add_text((bx0 + bx1) / 2, by0 + 14, spaced("WOULD RESOLVE"), 8.5, GREENLAB, "bold", 0.5)
  add_text((bx0 + bx1) / 2, by0 + 32, cd$res, 13, GREENTXT, "bold", 0.5, maxw = bx1 - bx0 - 12)
  # bullets
  y <- cd$y0 + 134
  for (item in cd$b) {
    add_text(cd$x0 + 32, y, "\u2022", 15, "white")
    for (ln in seq_along(item)) {
      add_text(cd$x0 + 50, y, item[ln], 14, "white", maxw = cd$x1 - cd$x0 - 62)
      y <- y + 21
    }
    y <- y + 5
  }
}

# ---------- mechanistic test strip ----------
add_poly(rrect(15, 560, 930, 612, 10), LIGHT)
add_poly(circle(47, 586, 17), ORANGE)                       # network icon
nx <- c(47, 39, 55); ny <- c(579, 592, 592)
add_path(c(nx[1], nx[2]), c(ny[1], ny[2]), DARK, 1.2); add_path(c(nx[1], nx[3]), c(ny[1], ny[3]), DARK, 1.2)
add_path(c(nx[2], nx[3]), c(ny[2], ny[3]), DARK, 1.2)
for (i in 1:3) add_poly(circle(nx[i], ny[i], 3.2), DARK)
lab <- "Mechanistic test:"
add_text(80, 576, lab, 13.5, INK, "bold")
wl <- text_w_px(lab, 13.5, "bold", 1.04)
add_text(80 + wl + 5, 576, "immunoblots for phospho-AKT, phospho-mTOR and nuclear versus cytoplasmic p21 would test the PI3K/AKT/mTOR",
         13.5, BODYDARK, maxw = 930 - 12 - (80 + wl + 5))
add_text(80, 598, "hypothesis directly.", 13.5, BODYDARK)

# ---------- footer ----------
add_poly(rrect(15, 628, 930, 685, 10), ORANGE)
add_text(33, 646, "Independent biological replicates should be the unit of analysis throughout (limitation 2). Together, these experiments move",
         13.8, INK, "bold", maxw = 880)
add_text(33, 668, "the work from a cytotoxic phenotype to a mechanism.", 13.8, INK, "bold")

# ---------- assemble ----------
P <- do.call(rbind, polys); Pa <- do.call(rbind, paths); Tx <- do.call(rbind, texts)
p <- ggplot() + coord_fixed(xlim = c(0, W), ylim = c(H, 0), expand = FALSE) +
  scale_y_reverse() + theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(0, 0, 0, 0))
for (i in unique(P$id)) { d <- P[P$id == i, ]
p <- p + geom_polygon(data = d, aes(x, y), fill = d$fill[1], colour = d$col[1], linewidth = if (is.na(d$col[1])) 0 else d$lw[1] * 0.26) }
for (i in unique(Pa$id)) { d <- Pa[Pa$id == i, ]
p <- p + geom_path(data = d, aes(x, y), colour = d$col[1], linewidth = d$lw[1] * 0.26, lineend = "round") }
p <- p + geom_text(data = Tx, aes(x, y, label = label), size = Tx$size, colour = Tx$col,
                   fontface = Tx$face, hjust = Tx$hjust, family = "sans", vjust = 0.5)

png_dev <- if (use_ragg) ragg::agg_png else "png"
ggsave(file.path(out_dir, "Future_outlook_schematic.png"), p, device = png_dev, width = W / 100, height = H / 100, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Future_outlook_schematic.pdf"), p, device = if (use_ragg) cairo_pdf else "pdf", width = W / 100, height = H / 100, bg = "white")