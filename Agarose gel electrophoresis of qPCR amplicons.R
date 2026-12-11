# ---- Agarose gel electrophoresis of qPCR amplicons: thesis-style workflow figure ----
# Output: Gel_electrophoresis_schematic_v2.png (300 dpi) and .pdf
library(ggplot2)

out_dir <- Sys.getenv("GEL_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
use_ragg <- requireNamespace("ragg", quietly = TRUE)
have_sf  <- requireNamespace("systemfonts", quietly = TRUE)

W <- 1500; H <- 1150                    # canvas px (1 px = 0.01 in); y points downwards

# ---------- restrained palette ----------
NAVY <- "#1F3A5F"; INK <- "#1B1F27"; GREY <- "#5B6472"; LGREY <- "#9AA3AF"; RULE <- "#C9CED6"
GEL <- "#F3E8B8"; GELE <- "#B8A25A"; TAE <- "#D3E6F4"; TAEE <- "#6FA3C7"
TRAY <- "#E4E8EE"; TRAYE <- "#8A94A6"; WELL <- "#3F4756"; BAND <- "#E8833A"; PANEL <- "#FFFFFF"

# ---------- helpers ----------
polys <- list(); segs <- list(); texts <- list()
add_poly <- function(m, fill, col = "#00000000", lw = 0)
  polys[[length(polys) + 1]] <<- data.frame(x = m[, 1], y = m[, 2], id = length(polys) + 1, fill = fill, col = col, lw = lw)
add_seg <- function(x, y, xe, ye, col, lw = 1.2) segs[[length(segs) + 1]] <<- data.frame(x = x, y = y, xe = xe, ye = ye, col = col, lw = lw)
add_path <- function(x, y, col, lw = 1.2) add_seg(head(x, -1), head(y, -1), tail(x, -1), tail(y, -1), col, lw)
rrect <- function(x0, y0, x1, y1, r, n = 10) {
  r <- min(r, (x1 - x0) / 2, (y1 - y0) / 2); a <- seq(0, pi / 2, length.out = n)
  cx <- c(x1 - r, x0 + r, x0 + r, x1 - r); cy <- c(y1 - r, y1 - r, y0 + r, y0 + r); st <- c(0, pi / 2, pi, 3 * pi / 2)
  do.call(rbind, lapply(1:4, function(i) cbind(cx[i] + r * cos(st[i] + a), cy[i] + r * sin(st[i] + a))))
}
circ <- function(cx, cy, r, n = 48) { t <- seq(0, 2 * pi, length.out = n + 1)[-1]; cbind(cx + r * cos(t), cy + r * sin(t)) }
px2mm <- 0.72 / 2.845
text_w <- function(label, px, face) {
  if (!have_sf) return(0)
  sh <- suppressWarnings(systemfonts::shape_string(label, family = "sans", weight = if (face == "bold") "bold" else "normal",
                                                   italic = (face == "italic"), size = px * 0.72))
  1.08 * sh$metrics$width / 0.72 }
T <- function(x, y, label, px = 15, col = INK, face = "plain", hjust = 0, angle = 0, maxw = NULL) {
  if (!is.null(maxw)) while (px > 8 && text_w(label, px, face) > maxw) px <- px - 0.25
  texts[[length(texts) + 1]] <<- data.frame(x = x, y = y, label = label, size = px * px2mm, col = col, face = face, hjust = hjust, angle = angle) }
arrow_r <- function(x0, x1, y, col = NAVY, lw = 2.2) {
  add_seg(x0, y, x1 - 9, y, col, lw); add_poly(cbind(c(x1, x1 - 13, x1 - 13), c(y, y - 7, y + 7)), col) }
# annotation: dot on the object, leader line to the label
lab <- function(px, py, tx, ty, txt, hj = 0, px_size = 13.5, col = GREY) {
  add_poly(circ(px, py, 2.6), col); add_seg(px, py, tx, ty, col, 1)
  T(tx + if (hj == 0) 5 else -5, ty, txt, px_size, col, "plain", hj) }

# ---------- title ----------
T(40, 40, "Agarose gel electrophoresis of qPCR amplicons", 30, INK, "bold")
T(40, 78, "Workflow used to assess the size and number of products formed after RT-qPCR", 16, GREY)
add_seg(40, 100, 1460, 100, RULE, 1.5)

# ---------- panels ----------
pw <- 440; ph <- 385
px0 <- c(40, 520, 1000, 40, 520, 1000); py0 <- c(120, 120, 120, 545, 545, 545)
ptitle <- c("Agarose preparation", "Gel casting", "Buffer addition", "Sample loading", "Electrophoresis", "Visualisation")
pdesc <- list(c("1% agarose prepared; GelRed", "(2 \u00b5L) added to the molten gel"),
              c("Gel poured into the casting apparatus", "with end bars and comb in place"),
              c("1X TAE buffer (35 mL) added;", "comb removed to expose the wells"),
              c("qPCR products mixed with loading dye", "and loaded into the wells"),
              c("1 h at 70 V and 60 mA"),
              c("Gel examined on a UV transilluminator", "for bands of the expected size"))
for (i in 1:6) {
  add_poly(rrect(px0[i], py0[i], px0[i] + pw, py0[i] + ph, 6), PANEL, LGREY, 1.2)
  T(px0[i] + 16, py0[i] + 28, LETTERS[i], 24, NAVY, "bold")
  T(px0[i] + 52, py0[i] + 28, ptitle[i], 20, INK, "bold", maxw = pw - 70)
  add_seg(px0[i] + 16, py0[i] + 50, px0[i] + pw - 16, py0[i] + 50, RULE, 1)
  for (k in seq_along(pdesc[[i]])) T(px0[i] + 18, py0[i] + 74 + 21 * (k - 1), pdesc[[i]][k], 15.5, "#374151", maxw = pw - 36)
}
for (i in c(1, 2, 4, 5)) arrow_r(px0[i] + pw + 6, px0[i] + pw + 34, py0[i] + 195)
add_path(c(1220, 1220, 260, 260), c(py0[3] + ph + 3, 532, 532, 540), NAVY, 2.2)
add_poly(cbind(c(260, 253, 267), c(545, 533, 533)), NAVY)

# ---------- shared drawing pieces ----------
comb <- function(cx, y, n = 7, w = 140, col = "#6B7280", teeth = 34) {
  add_poly(rrect(cx - w / 2, y, cx + w / 2, y + 12, 2), col)
  for (k in 0:(n - 1)) { x <- cx - w / 2 + 8 + k * (w - 24) / (n - 1); add_poly(rrect(x, y + 12, x + 7, y + 12 + teeth, 1.5), col) } }
wells <- function(cx, y, n = 7, w = 200, fills = NULL) for (k in 0:(n - 1)) {
  fx <- cx - w / 2 + 16 + k * (w - 40) / (n - 1)
  add_poly(rrect(fx, y, fx + 13, y + 22, 2), if (is.null(fills)) WELL else fills[k + 1]) }

# A: flask with molten agarose and GelRed
{ cx <- px0[1] + 200; cy <- py0[1] + 275; hw <- function(y) 14 + (y - (cy - 30)) / 80 * 48
  add_poly(cbind(c(cx - 14, cx + 14, cx + 14, cx - 14), c(cy - 72, cy - 72, cy - 30, cy - 30)), "#F7F8FA", TRAYE, 1.5)
  add_poly(rrect(cx - 19, cy - 80, cx + 19, cy - 71, 3), "#F7F8FA", TRAYE, 1.5)
  add_poly(cbind(c(cx - 14, cx + 14, cx + 62, cx - 62), c(cy - 30, cy - 30, cy + 50, cy + 50)), "#F7F8FA", TRAYE, 1.5)
  add_poly(cbind(c(cx - hw(cy + 2), cx + hw(cy + 2), cx + 62, cx - 62), c(cy + 2, cy + 2, cy + 50, cy + 50)), GEL, TRAYE, 1.5)
  tx <- cx - 92; ty <- cy - 70
  add_poly(cbind(c(tx, tx - 7, tx + 7), c(ty - 15, ty, ty)), "#D9534F"); add_poly(circ(tx, ty + 3, 8), "#D9534F")
  add_seg(tx + 10, ty + 8, cx - 22, cy - 38, LGREY, 1.2); add_poly(cbind(c(cx - 22, cx - 33, cx - 27), c(cy - 38, cy - 40, cy - 30)), LGREY)
  lab(tx - 3, ty - 5, tx - 28, ty - 38, "GelRed (2 \u00b5L)", 0)
  lab(cx + 30, cy + 28, cx + 92, cy + 28, "Molten 1% agarose", 0)
  lab(cx + 8, cy - 54, cx + 78, cy - 62, "Conical flask", 0) }

# B: casting tray
{ cx <- px0[2] + 220; cy <- py0[2] + 290
  add_poly(rrect(cx - 118, cy - 8, cx + 118, cy + 62, 4), TRAY, TRAYE, 1.5)
  add_poly(rrect(cx - 104, cy, cx + 104, cy + 54, 3), GEL, GELE, 1.5)
  add_poly(rrect(cx - 118, cy - 14, cx - 104, cy + 68, 2), "#8FA2C4", TRAYE, 1.2)
  add_poly(rrect(cx + 104, cy - 14, cx + 118, cy + 68, 2), "#8FA2C4", TRAYE, 1.2)
  comb(cx, cy - 52, 7, 150, "#6B7280", 52)
  lab(cx + 60, cy - 46, cx + 105, cy - 78, "Comb", 0)
  lab(cx - 111, cy + 62, cx - 150, cy + 100, "End bar", 1)
  lab(cx + 111, cy + 62, cx + 150, cy + 100, "End bar", 0)
  lab(cx, cy + 42, cx, cy + 108, "Agarose gel", 0.5) }

# C: buffer added, comb removed
{ cx <- px0[3] + 220; cy <- py0[3] + 295
  add_poly(rrect(cx - 118, cy - 14, cx + 118, cy + 66, 4), TRAY, TRAYE, 1.5)
  add_poly(rrect(cx - 104, cy - 6, cx + 104, cy + 58, 3), GEL, GELE, 1.5)
  wells(cx, cy + 4, 7, 208)
  add_poly(rrect(cx - 118, cy - 14, cx + 118, cy + 66, 4), "#9FCBEA55", TAEE, 1.5)
  comb(cx, cy - 98, 7, 150, "#BFC5CF", 28)
  add_seg(cx + 100, cy - 62, cx + 100, cy - 90, NAVY, 2); add_poly(cbind(c(cx + 100, cx + 94, cx + 106), c(cy - 96, cy - 86, cy - 86)), NAVY)
  T(cx + 122, cy - 84, "Comb", 14, GREY, hjust = 0); T(cx + 122, cy - 67, "removed", 14, GREY, hjust = 0)
  lab(cx - 70, cy + 14, cx - 112, cy - 36, "Wells", 1)
  lab(cx + 60, cy + 50, cx + 70, cy + 98, "1X TAE (35 mL)", 0) }

# D: sample loading
{ cx <- px0[4] + 255; cy <- py0[4] + 285
  add_poly(rrect(cx - 105, cy - 2, cx + 105, cy + 60, 4), TRAY, TRAYE, 1.5)
  add_poly(rrect(cx - 95, cy + 4, cx + 95, cy + 54, 3), GEL, GELE, 1.5)
  wells(cx, cy + 9, 7, 190, c("#3B6EA8", "#3B6EA8", WELL, WELL, WELL, WELL, WELL))
  wx <- cx - 95 + 16 + 2 * (190 - 40) / 6 + 6.5
  add_poly(cbind(c(wx - 5, wx + 5, wx + 1.2, wx - 1.2), c(cy - 22, cy - 22, cy + 12, cy + 12)), "#F7F8FA", TRAYE, 1.2)
  add_poly(rrect(wx - 10, cy - 68, wx + 10, cy - 22, 4), "#F7F8FA", TRAYE, 1.2)
  add_poly(rrect(wx - 5, cy - 84, wx + 5, cy - 68, 2), "#6B7280")
  add_poly(rrect(cx - 190, cy - 28, cx - 152, cy + 46, 6), "#F7F8FA", TRAYE, 1.5)
  add_poly(rrect(cx - 188, cy + 8, cx - 154, cy + 44, 5), "#9AB6D8")
  add_poly(rrect(cx - 195, cy - 34, cx - 147, cy - 26, 2), "#D4D9E1", TRAYE, 1.2)
  add_seg(cx - 148, cy - 4, wx - 16, cy - 36, LGREY, 1.3)
  lab(wx + 8, cy - 60, wx + 38, cy - 92, "Micropipette", 0)
  lab(cx - 82, cy + 20, cx - 60, cy + 78, "Loaded wells", 0.5)
  T(cx - 170, cy + 66, "qPCR product", 14, GREY, hjust = 0.5); T(cx - 170, cy + 83, "+ loading dye", 14, GREY, hjust = 0.5) }

# E: electrophoresis
{ cx <- px0[5] + 220; cy <- py0[5] + 262
  add_poly(rrect(cx - 85, cy - 118, cx + 85, cy - 72, 5), "#EEF1F5", TRAYE, 1.5)
  add_poly(rrect(cx - 58, cy - 110, cx + 58, cy - 80, 3), "#26303F")
  T(cx, cy - 95, "70 V \u00b7 60 mA", 15, "#9AE6C0", "bold", 0.5)
  add_poly(circ(cx - 70, cy - 72, 4), INK); add_poly(circ(cx + 70, cy - 72, 4), "#C0392B")
  add_poly(rrect(cx - 160, cy - 48, cx + 160, cy + 64, 8), "#EEF1F5", TRAYE, 1.5)
  add_poly(rrect(cx - 154, cy - 30, cx + 154, cy + 58, 6), TAE)
  add_poly(rrect(cx - 100, cy - 20, cx + 100, cy + 48, 3), GEL, GELE, 1.5)
  for (k in 0:5) { yy <- cy - 14 + k * 11
  add_poly(rrect(cx - 94, yy, cx - 80, yy + 7, 1.5), WELL)
  add_poly(rrect(cx + 34, yy, cx + 58, yy + 7, 1.5), BAND) }
  add_path(c(cx - 134, cx - 134, cx - 70), c(cy - 12, cy - 72, cy - 72), INK, 2)
  add_path(c(cx + 134, cx + 134, cx + 70), c(cy - 12, cy - 72, cy - 72), "#C0392B", 2)
  add_poly(circ(cx - 134, cy + 8, 11), INK); T(cx - 134, cy + 8, "\u2212", 16, "white", "bold", 0.5)
  add_poly(circ(cx + 134, cy + 8, 11), "#C0392B"); T(cx + 134, cy + 8, "+", 16, "white", "bold", 0.5)
  arrow_r(cx - 70, cx + 24, cy + 72, NAVY, 2)
  T(cx - 150, cy + 92, "Direction of DNA migration", 14, NAVY, "plain", 0)
  lab(cx - 87, cy + 12, cx - 130, cy + 56, "Wells", 1)
  lab(cx - 134, cy - 3, cx - 190, cy - 22, "Cathode", 0.5, 13.5)
  lab(cx + 134, cy - 3, cx + 190, cy - 22, "Anode", 0.5, 13.5)
  lab(cx + 46, cy + 40, cx + 120, cy + 100, "Amplicon bands", 0.5) }

# F: UV transilluminator
{ cx <- px0[6] + 220; cy <- py0[6] + 262
  add_poly(rrect(cx - 135, cy + 36, cx + 135, cy + 78, 5), "#4A4E5C")
  add_poly(rrect(cx - 125, cy - 52, cx + 125, cy + 40, 5), "#2F3342")
  add_poly(rrect(cx - 98, cy - 40, cx + 98, cy + 30, 3), "#4E5575", "#8E96B8", 1.2)
  for (k in 0:5) { yy <- cy - 33 + k * 10.5
  add_poly(rrect(cx - 92, yy, cx - 80, yy + 6, 1.5), "#2A2E3F")
  add_poly(rrect(cx + 18, yy - 2, cx + 48, yy + 8, 3), "#F5A86D55")
  add_poly(rrect(cx + 24, yy, cx + 44, yy + 6, 1.5), "#FFC48A") }
  T(cx, cy + 58, "UV", 15, "#D7DBF0", "bold", 0.5)
  for (dx in c(-70, 0, 70)) { add_seg(cx + dx, cy - 58, cx + dx, cy - 88, "#7C86C7", 2)
    add_poly(cbind(c(cx + dx, cx + dx - 6, cx + dx + 6), c(cy - 60, cy - 49, cy - 49)), "#7C86C7") }
  lab(cx - 120, cy + 58, cx - 100, cy + 100, "UV transilluminator", 0.5)
  lab(cx + 34, cy + 2, cx + 120, cy + 100, "Amplicon bands", 0.5)
  lab(cx - 86, cy - 14, cx - 150, cy - 74, "Gel", 1) }

# ---------- key parameters table ----------
ty0 <- 960
add_seg(40, ty0, 1460, ty0, NAVY, 1.8); add_seg(40, ty0 + 58, 1460, ty0 + 58, NAVY, 1.8)
hd <- c("GEL", "STAIN", "BUFFER", "SAMPLES", "ELECTROPHORESIS", "DETECTION")
vl <- c("1% agarose", "GelRed, 2 \u00b5L", "1X TAE, 35 mL", "qPCR product + loading dye", "70 V, 60 mA, 1 h", "UV transilluminator")
cxs <- c(40, 240, 440, 640, 940, 1190)
for (i in 1:6) { T(cxs[i] + 8, ty0 + 17, hd[i], 11.5, GREY, "bold"); T(cxs[i] + 8, ty0 + 41, vl[i], 15, INK, "plain", maxw = (c(cxs[-1], 1460)[i] - cxs[i]) - 14)
  if (i > 1) add_seg(cxs[i], ty0 + 8, cxs[i], ty0 + 50, RULE, 1) }

# ---------- caption ----------
T(40, 1052, "Figure X.", 14.5, INK, "bold")
T(112, 1052, "Workflow for agarose gel electrophoresis of qPCR products. (A) Preparation of 1% agarose and addition of GelRed. (B) Casting with end bars and comb.", 14.5, "#374151", maxw = 1348)
T(40, 1074, "(C) Addition of 1X TAE buffer and removal of the comb. (D) Loading of qPCR products mixed with loading dye. (E) Electrophoresis at 70 V and 60 mA for 1 h.", 14.5, "#374151", maxw = 1420)
T(40, 1096, "(F) Visualisation of amplicon bands on a UV transilluminator to assess product size. A single band at the expected size supports formation of the expected product.", 14.5, "#374151", maxw = 1420)

# ---------- assemble ----------
P <- do.call(rbind, polys); S <- do.call(rbind, segs); Tx <- do.call(rbind, texts)
P$lw <- P$lw * 0.337; S$lw <- S$lw * 0.337
p <- ggplot() + coord_fixed(xlim = c(0, W), ylim = c(H, 0), expand = FALSE) + scale_y_reverse() +
  geom_polygon(data = P, aes(x, y, group = id, fill = fill, colour = col, linewidth = lw)) +
  geom_segment(data = S, aes(x, y, xend = xe, yend = ye, colour = col, linewidth = lw), lineend = "round") +
  geom_text(data = Tx, aes(x, y, label = label, size = size, colour = col, fontface = face, hjust = hjust, angle = angle),
            family = "sans", vjust = 0.5) +
  scale_fill_identity() + scale_colour_identity() + scale_size_identity() + scale_linewidth_identity() +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(0, 0, 0, 0))
png_dev <- if (use_ragg) ragg::agg_png else "png"
ggsave(file.path(out_dir, "Gel_electrophoresis_schematic_v2.png"), p, device = png_dev, width = W / 100, height = H / 100, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Gel_electrophoresis_schematic_v2.pdf"), p, device = if (use_ragg) cairo_pdf else "pdf", width = W / 100, height = H / 100, bg = "white")

