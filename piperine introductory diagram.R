# =====================================================================
#  Piperine and PI3K/Akt signalling in breast cancer and leukaemia
#  Pastel schematic on a white background (ggplot2 + ragg)
#  Output: C:/Users/PARTHIB/Downloads/piperine_PI3K_Akt_schematic.png (+ .pdf)
#  Box sizes are measured from the text, so every box fits its label.
# =====================================================================

for (p in c("ggplot2", "ragg", "systemfonts"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2)

out_dir <- Sys.getenv("PIPERINE_OUT", "C:/Users/PARTHIB/Downloads")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

FAM <- "sans"
INK <- "#2F3A4A"; LINE <- "#5C7BA6"; RED <- "#D9778F"
pal <- list(                       # c(fill, border): bright pastels
  mint  = c("#BFF0DE", "#2FBF93"), lav   = c("#D9CCFF", "#7C5CE6"),
  yel   = c("#FFEE9E", "#F2B705"), pink  = c("#FFC4DC", "#F0518F"),
  blue  = c("#BFE3FF", "#2E9BEF"), peach = c("#FFD3A8", "#F58A2B"),
  green = c("#C7F2BE", "#46C03B"), coral = c("#FFBDB8", "#F2554C"),
  grey  = c("#F1F3F8", "#B5BED0"))

# ---- canvas: 140 x 101 units = 14 x 10.1 in, so 1 unit = 7.2 pt ------
W_IN <- 14; H_IN <- 10.2; XL <- c(0, 140); YL <- c(-5, 97)

# ---- accumulators ----------------------------------------------------
P <- list(); TX <- list(); AR <- list(); SG <- list(); PT <- list(); pid <- 0
add_poly <- function(x, y, fill, col, lw = 0.35) {
  pid <<- pid + 1
  P[[length(P) + 1]] <<- data.frame(x = x, y = y, id = pid, fill = fill, col = col, lw = lw)
}
add_text <- function(x, y, label, pt = 9, face = "plain", col = INK, hjust = 0.5)
  TX[[length(TX) + 1]] <<- data.frame(x = x, y = y, label = label, size = pt / .pt,
                                      face = face, col = col, hjust = hjust)
seg <- function(x, y, xe, ye, col = LINE, lw = 0.5)
  SG[[length(SG) + 1]] <<- data.frame(x = x, y = y, xe = xe, ye = ye, col = col, lw = lw)
arr <- function(x, y, xe, ye, col = LINE, lw = 0.5)
  AR[[length(AR) + 1]] <<- data.frame(x = x, y = y, xe = xe, ye = ye, col = col, lw = lw)
inh <- function(x, y, xe, ye, col = RED) {          # inhibition: line + T-bar
  seg(x, y, xe, ye, col, 0.6)
  d <- c(xe - x, ye - y); d <- d / sqrt(sum(d^2)); n <- c(-d[2], d[1])
  seg(xe + n[1] * 1.2, ye + n[2] * 1.2, xe - n[1] * 1.2, ye - n[2] * 1.2, col, 0.9)
}
dot <- function(x, y, fill, col = NA, size = 2.2)
  PT[[length(PT) + 1]] <<- data.frame(x = x, y = y, fill = fill, col = col, size = size)

rr_pts <- function(x0, y0, x1, y1, r = 1, n = 8) {
  r <- min(r, (x1 - x0) / 2, (y1 - y0) / 2); a <- seq(0, pi / 2, length.out = n)
  cx <- c(x1 - r, x0 + r, x0 + r, x1 - r); cy <- c(y1 - r, y1 - r, y0 + r, y0 + r)
  st <- c(0, pi / 2, pi, 3 * pi / 2); xs <- ys <- numeric(0)
  for (k in 1:4) { th <- st[k] + a; xs <- c(xs, cx[k] + r * cos(th)); ys <- c(ys, cy[k] + r * sin(th)) }
  list(x = xs, y = ys)
}
rrect <- function(x0, y0, x1, y1, pc, r = 1, lw = 0.35, shadow = TRUE) {
  if (shadow) { q <- rr_pts(x0 + 0.3, y0 - 0.3, x1 + 0.3, y1 - 0.3, r); add_poly(q$x, q$y, "#00000022", NA, 0) }
  p <- rr_pts(x0, y0, x1, y1, r); add_poly(p$x, p$y, pc[1], pc[2], max(lw, 0.6))
}
circle <- function(cx, cy, r, pc, lw = 0.6) {
  t <- seq(0, 2 * pi, length.out = 60); add_poly(cx + r * cos(t), cy + r * sin(t), pc[1], pc[2], lw)
}

# text width in plot units (1 unit = 7.2 pt)
tw <- function(s, pt, face = "plain") {
  r <- systemfonts::shape_string(s, family = FAM, italic = face == "italic",
                                 weight = if (face == "bold") "bold" else "normal", size = pt, res = 72)
  as.numeric(r$metrics$width) / 7.2 * 1.03
}

# box sized to its text; returns edges for connectors
box <- function(label, cx, cy, pc, pt = 9, face = "plain", w = NULL, padx = 1.3,
                pady = 0.8, align = "center", lh = 1.2, r = 0.9, lw = 0.35, col = INK) {
  L <- strsplit(label, "\n", fixed = TRUE)[[1]]; n <- length(L)
  face <- rep(face, length.out = n)
  wid <- max(unlist(Map(tw, L, pt, face)))
  W <- if (is.null(w)) wid + 2 * padx else w
  pitch <- pt * lh / 7.2; H <- n * pitch + 2 * pady - 0.3
  rrect(cx - W / 2, cy - H / 2, cx + W / 2, cy + H / 2, pc, r, lw)
  ys <- cy + ((n - 1) / 2 - (0:(n - 1))) * pitch
  for (i in 1:n)
    add_text(if (align == "center") cx else cx - W / 2 + padx, ys[i], L[i], pt, face[i], col,
             if (align == "center") 0.5 else 0)
  invisible(list(cx = cx, cy = cy, W = W, H = H, x0 = cx - W / 2, x1 = cx + W / 2,
                 y0 = cy - H / 2, y1 = cy + H / 2))
}
boxw <- function(label, pt = 9, face = "plain", padx = 1.3) {   # width a box would need
  L <- strsplit(label, "\n", fixed = TRUE)[[1]]; face <- rep(face, length.out = length(L))
  max(unlist(Map(tw, L, pt, face))) + 2 * padx
}
panel <- function(x0, y0, x1, y1, pc, title) {
  rrect(x0, y0, x1, y1, c(paste0(pc[1], "55"), pc[2]), 1.6, 1.2, shadow = FALSE)
  w <- tw(title, 10.5, "bold") + 2.6
  rrect(x0 + 0.8, y1 - 3.7, x0 + 0.8 + w, y1 - 0.5, c(pc[2], pc[2]), 1.2, 0.3, shadow = FALSE)
  add_text(x0 + 2.1, y1 - 2.1, title, 10.5, "bold", "#FFFFFF", 0)
}

# =====================================================================
#  TITLE BAR
# =====================================================================
rrect(1, 89.8, 139, 96, c("#DCE3FF", "#5B6EE6"), 1.5, 1.2)
add_text(70, 93.7, "Piperine suppresses PI3K/Akt survival signalling in breast cancer and leukaemia",
         15, "bold")
add_text(70, 91.2, "Triple-negative breast cancer   |   acute leukaemia   |   reversal of P-gp-mediated drug resistance",
         9.5, "italic", col = "#55627A")

# =====================================================================
#  PANEL A : source and structure
# =====================================================================
panel(1, 47, 34, 87.5, pal$mint, "A | Source and structure")
s1 <- box("Piper nigrum L.\n(black pepper)", 9.5, 81, pal$mint, face = c("italic", "plain"))
s2 <- box("Piper longum L.\n(long pepper)", 25.5, 81, pal$green, face = c("italic", "plain"))

s <- 2.7; x0 <- 17.2 - 2.7 * s; y0 <- 67.2          # structure scale and origin
TR <- function(x, y) c(x0 + s * x, y0 + s * y)
reg <- function(a, b, pc, lab) {                    # shaded sub-structure region
  rrect(x0 + a * s, y0 - 1.55 * s, x0 + b * s, y0 + 2.55 * s, pc, 0.6, 0.3)
  add_text(x0 + (a + b) / 2 * s, y0 - 1.17 * s, lab, 8, "bold", col = "#44506A")
}
reg(-2.75, 1.45, pal$lav,  "Benzodioxole")
reg(1.5,   5.6,  pal$yel,  "Dienone linker")
reg(5.65,  8.0,  pal$pink, "Piperidine")
arr(s1$cx, s1$y0, s1$cx, y0 + 2.55 * s + 0.2); arr(s2$cx, s2$y0, s2$cx, y0 + 2.55 * s + 0.2)

hexV <- function(cx, cy) {                          # pointy-top hexagon vertices
  ang <- c(30, 90, 150, 210, 270, 330) * pi / 180
  cbind(cx + cos(ang), cy + sin(ang))
}
bond <- function(p, q, col = "#33405A", lw = 0.55) {
  a <- TR(p[1], p[2]); b <- TR(q[1], q[2]); seg(a[1], a[2], b[1], b[2], col, lw)
}
dbl_in <- function(p, q, cx, cy) {                  # inner double-bond line toward ring centre
  m <- c((p[1] + q[1]) / 2, (p[2] + q[2]) / 2); v <- c(cx - m[1], cy - m[2]); v <- v / sqrt(sum(v^2)) * 0.17
  pp <- p + (q - p) * 0.13 + v; qq <- q - (q - p) * 0.13 + v; bond(pp, qq)
}
dbl_side <- function(p, q, sgn = 1) {               # parallel line on one side
  d <- q - p; n <- c(-d[2], d[1]) / sqrt(sum(d^2)) * 0.17 * sgn
  pp <- p + d * 0.1 + n; qq <- q - d * 0.1 + n; bond(pp, qq)
}
BZ <- hexV(0, 0)
for (i in 1:6) bond(BZ[i, ], BZ[i %% 6 + 1, ])
for (e in list(c(1, 2), c(3, 4), c(5, 6))) dbl_in(BZ[e[1], ], BZ[e[2], ], 0, 0)
O1 <- c(-1.675, 0.809); O2 <- c(-1.675, -0.809); CH2 <- c(-2.405, 0)
bond(BZ[3, ], O1); bond(O1, CH2); bond(CH2, O2); bond(O2, BZ[4, ])
V <- BZ[1, ]; a <- c(1.732, 1.0); b <- c(2.598, 0.5); cc <- c(3.464, 1.0); d <- c(4.33, 0.5)
Cc <- c(5.196, 1.0); Oc <- c(5.196, 2.0); N <- c(6.062, 0.5)
bond(V, a); bond(a, b); bond(b, cc); bond(cc, d); bond(d, Cc); bond(Cc, N)
dbl_side(a, b, -1); dbl_side(cc, d, -1)
bond(Cc, Oc); dbl_side(Cc, Oc, 1)
PIP <- hexV(6.928, 0)
bond(N, PIP[2, ]); bond(PIP[2, ], PIP[1, ]); bond(PIP[1, ], PIP[6, ]); bond(PIP[6, ], PIP[5, ]); bond(PIP[5, ], N)
for (lab in list(list(O1, "O"), list(O2, "O"), list(Oc, "O"), list(N, "N"))) {
  q <- TR(lab[[1]][1], lab[[1]][2]); dot(q[1], q[2], "#FFFFFF", "#FFFFFF", 4.6)
  add_text(q[1], q[2], lab[[2]], 10, "bold", col = "#C0576F")
}
fa <- box("C17H19NO3  |  MW 285.34 g/mol", 17.5, 58.8, pal$lav, face = "bold")
fb <- box("Pungent vanilloid alkaloid\n2\u201310 % of black pepper\nLipophilic, poor aqueous solubility",
          17.5, 52.2, pal$blue)

# =====================================================================
#  PANEL B : mechanism
# =====================================================================
panel(35.5, 47, 103, 87.5, pal$lav, "B | Mechanism: piperine blocks PI3K/Akt/mTOR survival signalling")
bx0 <- 36.8; bx1 <- 101.7
# downstream columns (top box + bottom box share a width)
cols <- list(
  list("Cyclin D1 \u2193\np21 / p27 \u2191",               "Cell-cycle arrest\n(G0/G1, S or G2/M)", pal$blue),
  list("Bcl-2 \u2193,  Bax \u2191\nROS \u2191, \u0394\u03C8m loss", "Caspase-9 \u2192 caspase-3\nPARP cleavage", pal$coral),
  list("NF-\u03BAB, STAT3 \u2193\nMMP-2/-9 \u2193",          "Invasion, migration \u2193\nstemness (ALDH-1) \u2193", pal$yel),
  list("mTORC1 activity \u2193\n(autophagy induced)",       "Protein synthesis\nand growth \u2193", pal$peach))
cols[[3]][[1]] <- sub("NF-\u03BAB", "NF-\u03BAB", cols[[3]][[1]])
cw <- sapply(cols, function(k) max(boxw(k[[1]]), boxw(k[[2]])))
gap <- (bx1 - bx0 - sum(cw)) / 3
cx_c <- numeric(4); xx <- bx0
for (k in 1:4) { cx_c[k] <- xx + cw[k] / 2; xx <- xx + cw[k] + gap }
y_top <- 65.8; y_bot <- 58.3
ct <- cb <- vector("list", 4)
for (k in 1:4) {
  ct[[k]] <- box(cols[[k]][[1]], cx_c[k], y_top, cols[[k]][[3]], w = cw[k])
  cb[[k]] <- box(cols[[k]][[2]], cx_c[k], y_bot, cols[[k]][[3]], w = cw[k])
  arr(cx_c[k], ct[[k]]$y0, cx_c[k], cb[[k]]$y1)
}
# pathway row (mTORC1 sits above column 4)
plab <- c("Growth-factor\nreceptor (RTK)", "PI3K", "PIP2 \u2192 PIP3\n(PTEN reverses)",
          "Akt\np-Ser473 / Thr308", "mTORC1")
pfill <- list(pal$lav, pal$mint, pal$yel, pal$pink, pal$peach)
pw <- sapply(plab, boxw, face = "bold"); pw <- pw
pw[1] <- boxw(plab[1]); pw[3] <- boxw(plab[3])
g <- 2.6; y_path <- 74.6; px <- numeric(5); px[5] <- cx_c[4]
edge <- px[5] - pw[5] / 2
for (i in 4:1) { px[i] <- edge - g - pw[i] / 2; edge <- px[i] - pw[i] / 2 }
pb <- vector("list", 5)
for (i in 1:5) pb[[i]] <- box(plab[i], px[i], y_path, pfill[[i]], w = pw[i],
                              face = if (i %in% c(2, 5)) "bold" else if (i == 4) c("bold", "plain") else "plain")
for (i in 1:4) arr(pb[[i]]$x1, y_path, pb[[i + 1]]$x0, y_path)
pip <- box("PIPERINE", (px[2] + px[4]) / 2, 81.4, pal$pink, pt = 10.5, face = "bold", padx = 2.2, lw = 0.9)
inh(pip$cx - 3, pip$y0, px[2], pb[[2]]$y1 + 0.1)
inh(pip$cx + 3, pip$y0, px[4], pb[[4]]$y1 + 0.1)
bus <- 69.9
seg(px[4], pb[[4]]$y0, px[4], bus)
seg(min(cx_c[1:3]), bus, px[4], bus)
for (k in 1:3) arr(cx_c[k], bus, cx_c[k], ct[[k]]$y1)
arr(px[5], pb[[5]]$y0, px[5], ct[[4]]$y1)
out <- box("OUTCOME:  apoptosis \u2191   |   cell-cycle arrest   |   proliferation, invasion and stemness \u2193",
           (bx0 + bx1) / 2, 50.6, pal$green, pt = 9.5, face = "bold", w = bx1 - bx0)
for (k in 1:4) arr(cx_c[k], cb[[k]]$y0, cx_c[k], out$y1)

# =====================================================================
#  PANEL C : disease relevance
# =====================================================================
panel(104.5, 47, 139, 87.5, pal$yel, "C | Disease relevance")
sv <- box("Shared vulnerability:\nhyperactive PI3K/Akt", 121.75, 80.6, pal$yel, face = "bold")
bc <- box(paste("Breast cancer (MDA-MB-231, TNBC)",
                "\u2022 p53-independent growth inhibition",
                "\u2022 p-Akt \u2193, PTEN \u2191, ALDH-1 \u2193",
                "\u2022 Sensitises cells to doxorubicin",
                "\u2022 MMP-2/-9 \u2193 (Akt-linked invasion)", sep = "\n"),
          121.75, 69.2, pal$pink, pt = 8.8, face = c("bold", rep("plain", 4)), align = "left", w = 32)
lk <- box(paste("Acute leukaemia (NB4, MOLT-4)",
                "\u2022 IC50 145\u2013156 \u00B5M at 48 h",
                "\u2022 Minimal effect on normal PBMCs",
                "\u2022 Bax, caspase-3, cathepsin D \u2191 (via EVs)",
                "\u2022 Synergy with daunorubicin (CI 0.59\u20130.81)", sep = "\n"),
          121.75, 56.2, pal$green, pt = 8.8, face = c("bold", rep("plain", 4)), align = "left", w = 32)
arr(121.75, sv$y0, 121.75, bc$y1); arr(121.75, bc$y0, 121.75, lk$y1)

# =====================================================================
#  PANEL D : P-gp inhibition
# =====================================================================
panel(1, 1, 56, 45, pal$coral, "D | Overcoming multidrug resistance (P-gp, CYP3A4)")
mem <- function(x0, x1, with_pip) {
  cx <- (x0 + x1) / 2
  box(if (with_pip) "With piperine" else "Without piperine", cx, 40.2,
      if (with_pip) pal$green else pal$coral, pt = 9, face = "bold", w = x1 - x0)
  rrect(x0, 30, x1, 37.6, c("#E4F1FC", "#BBD7EE"), 0.5, 0.3)      # extracellular
  rrect(x0, 15.5, x1, 22.4, c("#EFE8FA", "#CBBDEB"), 0.5, 0.3)    # intracellular
  add_text(x0 + 0.7, 36.5, "Extracellular", 7.5, "italic", "#6B7A94", 0)
  add_text(x0 + 0.7, 16.6, "Intracellular", 7.5, "italic", "#6B7A94", 0)
  xs <- seq(x0 + 0.9, x1 - 0.9, length.out = 11)
  for (xp in xs) { dot(xp, 27.6, "#F6C4D8", "#E48FB4", 1.5); dot(xp, 24.9, "#F6C4D8", "#E48FB4", 1.5)
    seg(xp, 27.2, xp, 25.3, "#E8A9C3", 0.3) }
  rrect(cx - 4.4, 22.6, cx - 0.5, 29.8, c("#CDBDF5", "#9D8CD6"), 0.8, 0.5)   # P-gp halves
  rrect(cx + 0.5, 22.6, cx + 4.4, 29.8, c("#CDBDF5", "#9D8CD6"), 0.8, 0.5)
  add_text(x1 - 0.7, 33.2, "P-gp\n(ABCB1)", 7.5, "plain", INK, 1)
  cx
}
cxL <- mem(2.4, 27.4, FALSE); cxR <- mem(29.6, 54.6, TRUE)
for (p in list(c(5, 19), c(9.5, 20.5), c(21, 18.8), c(24.3, 20.6)))   dot(p[1], p[2], "#FFC9A0", "#EBA66C", 2)
for (p in list(c(6, 34), c(22, 33.5)))                                 dot(p[1], p[2], "#FFC9A0", "#EBA66C", 2)
arr(cxL, 17.2, cxL, 35.2, LINE, 0.7)                                   # efflux
for (p in list(c(33, 19), c(38, 20.5), c(48.5, 18.8), c(52, 20.5), c(43, 18.2)))
  dot(p[1], p[2], "#FFC9A0", "#EBA66C", 2)                             # drug retained
pp <- box("PIPERINE", cxR, 34.2, pal$mint, pt = 8.5, face = "bold", pady = 0.5)
inh(cxR, pp$y0, cxR, 29.9)
box("Efflux \u2191  \u2192  drug resistance", cxL, 11.2, pal$coral, pt = 8.8, face = "bold")
box("Drug retained \u2191  \u2192  chemosensitisation", cxR, 11.2, pal$green, pt = 8.8, face = "bold")
box("Also inhibits CYP3A4 and UDP-glucuronyltransferase \u2192 higher\nbioavailability of co-administered drugs (and higher toxicity risk)",
    28.5, 5, pal$yel, pt = 8, w = 52.6)

# =====================================================================
#  PANEL E : integration and limits
# =====================================================================
panel(57.5, 1, 139, 45, pal$blue, "E | Integrated anticancer effects and translational limits")
cr <- circle(67, 28.5, 6.4, pal$pink, 1)
add_text(67, 28.5, "Piperine", 10, "bold")
eff <- list(list("PI3K/Akt/mTOR inhibition\n(p-Akt \u2193, PTEN \u2191)", pal$lav),
            list("Intrinsic apoptosis\n(Bax/Bcl-2 \u2191, caspase-3/9 \u2191)", pal$coral),
            list("Cell-cycle arrest\n(cyclin D1 \u2193, p21 \u2191)", pal$blue),
            list("P-gp / CYP3A4 inhibition\n(chemosensitisation)", pal$peach))
ew <- max(sapply(eff, function(e) boxw(e[[1]]))); ey <- c(38.3, 31.7, 25.1, 18.5); ex <- 94.5
for (i in 1:4) {
  b <- box(eff[[i]][[1]], ex, ey[i], eff[[i]][[2]], w = ew)
  ang <- atan2(ey[i] - 28.5, b$x0 - 67)
  arr(67 + 6.6 * cos(ang), 28.5 + 6.6 * sin(ang), b$x0 - 0.3, ey[i])
  arr(b$x1, ey[i], 114.3, ey[i], col = "#8FA6C6")
}
tg <- box("Tumour survival\nand growth \u2193\n\nChemosensitivity \u2191\n\nBreast cancer\nand leukaemia",
          126.5, 28.4, pal$green, pt = 9.2, face = c("bold", "bold", "plain", "bold", "plain", "plain", "plain"),
          w = 21.5, lh = 1.15)
box(paste("Translational limits: poor aqueous solubility, low oral bioavailability, evidence mostly preclinical.",
          "Nanoformulations (PLGA, liposomes, micelles) and well-designed clinical trials are needed.", sep = "\n"),
    98.25, 7, pal$yel, pt = 8.4, w = 79.5)

# =====================================================================
#  FOOTER: legend and sources
# =====================================================================
arr(2, -0.6, 7, -0.6); add_text(8, -0.6, "activation / flux", 8, hjust = 0)
inh(26, -0.6, 31, -0.6); add_text(32.5, -0.6, "inhibition by piperine", 8, hjust = 0)
add_text(1.5, -2.6,
         paste0("Sources: Talib et al. 2026, Front Oncol 16:1810344; Hakeem et al. 2024, Sci Rep 14:18181; ",
                "Charoensedtasin et al. 2025, Sci Rep 15:45058; Charoensedtasin et al. 2024, BMC Complement Med Ther 24:343; ",
                "Chen et al. 2020, Med Sci Monit 26:e928403."), 7.6, "plain", "#55627A", 0)
add_text(1.5, -3.7,
         "PI3K/Akt inhibition by piperine is best documented in triple-negative breast and gastric cancer cells; in leukaemia models the reported effects are mainly apoptotic and EV-mediated.",
         7.6, "italic", "#55627A", 0)

# =====================================================================
#  ASSEMBLE AND SAVE
# =====================================================================
bind <- function(l) do.call(rbind, l)
Pd <- bind(P); Td <- bind(TX); Ad <- bind(AR); Sd <- bind(SG); Pt <- bind(PT)

p <- ggplot() +
  geom_polygon(data = Pd, aes(x, y, group = id, fill = fill, colour = col, linewidth = lw), na.value = NA) +
  geom_segment(data = Sd, aes(x = x, y = y, xend = xe, yend = ye, colour = col, linewidth = lw),
               lineend = "round") +
  geom_segment(data = Ad, aes(x = x, y = y, xend = xe, yend = ye, colour = col, linewidth = lw),
               arrow = arrow(length = unit(2.2, "mm"), type = "closed"), lineend = "round",
               linejoin = "mitre") +
  geom_point(data = Pt, aes(x, y, fill = fill, colour = col, size = size), shape = 21, stroke = 0.3) +
  geom_text(data = Td, aes(x, y, label = label, size = size, fontface = face, colour = col, hjust = hjust),
            family = FAM, vjust = 0.5) +
  scale_fill_identity() + scale_colour_identity() + scale_size_identity() + scale_linewidth_identity() +
  coord_fixed(xlim = XL, ylim = YL, expand = FALSE) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(0, 0, 0, 0))

png_file <- file.path(out_dir, "piperine_PI3K_Akt_schematic.png")
ragg::agg_png(png_file, width = W_IN, height = H_IN, units = "in", res = 300, background = "white")
print(p); invisible(dev.off())
pdf_file <- file.path(out_dir, "piperine_PI3K_Akt_schematic.pdf")
ggsave(pdf_file, p, width = W_IN, height = H_IN, device = cairo_pdf)
cat("Saved:\n ", png_file, "\n ", pdf_file, "\n")