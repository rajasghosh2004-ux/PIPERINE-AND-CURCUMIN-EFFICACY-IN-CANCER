# =====================================================================================
# Graphical abstract: Piperine and curcumin against leukaemia and triple-negative breast cancer
# Version with "MDA" (instead of MDA-MB-231) and clearly distinct negative / positive control colours
#   negative control = light sky blue, positive control = dark charcoal
# Output: Graphical_abstract_MDA.png (300 dpi-class, 4788 x 3412 px) and .pdf
# Requires: ggplot2 (ragg and systemfonts optional; Inter font is used if installed, otherwise Arial/sans)
# =====================================================================================
library(ggplot2)

out_dir <- Sys.getenv("GA_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

W <- 2280; H <- 1625                       # canvas in px; 1 px = 0.01 in; y points downwards
have_sf <- requireNamespace("systemfonts", quietly = TRUE)
fam <- "sans"
if (have_sf) { ff <- unique(systemfonts::system_fonts()$family)
if ("Inter" %in% ff) fam <- "Inter" else if ("Arial" %in% ff) fam <- "Arial" }
use_ragg <- requireNamespace("ragg", quietly = TRUE)

# ---------------------------------- colours -----------------------------------------
INK <- "#16181f"; MUTED <- "#4b5060"; BORDER <- "#d6cdf0"; SHADOW <- "#e4dcf6"
COL <- c(neg = "#7DB9EA",   # negative control: light sky blue   (was light grey-blue)
         pos = "#3F4659",   # positive control: dark charcoal    (was slate grey)
         dox = "#E5254F", tam = "#8B5CF6", pip = "#12A58F", cur = "#F5A623", combo = "#A91DA8")
LIVE <- "#5CCF94"; APOP <- "#9B72DC"; NECR <- "#F58BB3"

ramp <- function(cols, t) { m <- grDevices::colorRamp(cols, space = "Lab")(pmin(pmax(t, 0), 1))
grDevices::rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255) }
lighten <- function(c, f) ramp(c(c, "#ffffff"), f)

# ---------------------------------- primitives --------------------------------------
polys <- list(); segs <- list(); texts <- list(); pts <- list()
add_poly <- function(m, fill, col = "#00000000", lw = 0) {
  polys[[length(polys) + 1]] <<- data.frame(x = m[, 1], y = m[, 2], id = length(polys) + 1,
                                            fill = fill, col = col, lw = lw)
}
add_seg <- function(x, y, xe, ye, col, lw = 1.5, cap = "round") {
  segs[[length(segs) + 1]] <<- data.frame(x = x, y = y, xe = xe, ye = ye, col = col, lw = lw, cap = cap)
}
add_path <- function(x, y, col, lw = 1.5)
  add_seg(head(x, -1), head(y, -1), tail(x, -1), tail(y, -1), col, lw)
add_dashed <- function(x0, y0, x1, y1, col, lw = 1, dash = 6, gap = 5) {
  len <- sqrt((x1 - x0)^2 + (y1 - y0)^2); n <- ceiling(len / (dash + gap))
  s <- (0:(n - 1)) * (dash + gap); e <- pmin(s + dash, len); u <- c(x1 - x0, y1 - y0) / len
  add_seg(x0 + u[1] * s, y0 + u[2] * s, x0 + u[1] * e, y0 + u[2] * e, col, lw, "butt")
}
rrect <- function(x0, y0, x1, y1, r, n = 12) {
  r <- min(r, (x1 - x0) / 2, (y1 - y0) / 2); a <- seq(0, pi / 2, length.out = n)
  cx <- c(x1 - r, x0 + r, x0 + r, x1 - r); cy <- c(y1 - r, y1 - r, y0 + r, y0 + r); st <- c(0, pi / 2, pi, 3 * pi / 2)
  do.call(rbind, lapply(1:4, function(i) cbind(cx[i] + r * cos(st[i] + a), cy[i] + r * sin(st[i] + a))))
}
rrect_top <- function(x0, y0, x1, y1, r, n = 8) {          # rounded top corners only (bars)
  r <- max(min(r, (x1 - x0) / 2, y1 - y0), 0.01); a <- seq(0, pi / 2, length.out = n)
  rbind(cbind(x0 + r + r * cos(pi + a), y0 + r + r * sin(pi + a)),
        cbind(x1 - r + r * cos(3 * pi / 2 + a), y0 + r + r * sin(3 * pi / 2 + a)),
        c(x1, y1), c(x0, y1))
}
circ <- function(cx, cy, r, n = 48) { t <- seq(0, 2 * pi, length.out = n + 1)[-1]; cbind(cx + r * cos(t), cy + r * sin(t)) }
ell  <- function(cx, cy, a, b, deg = 0, n = 48) { t <- seq(0, 2 * pi, length.out = n + 1)[-1]; r <- deg * pi / 180
x <- a * cos(t); y <- b * sin(t); cbind(cx + x * cos(r) - y * sin(r), cy + x * sin(r) + y * cos(r)) }

clip_poly <- function(p, axis, val, keep_ge) {                # Sutherland-Hodgman, convex shapes
  n <- nrow(p); out <- NULL
  ins <- function(q) if (keep_ge) q[axis] >= val else q[axis] <= val
  for (i in seq_len(n)) { a <- p[i, ]; b <- p[if (i == n) 1 else i + 1, ]; ia <- ins(a); ib <- ins(b)
  if (ia) out <- rbind(out, a)
  if (ia != ib) { t <- (val - a[axis]) / (b[axis] - a[axis]); out <- rbind(out, a + t * (b - a)) } }
  out
}
grad_poly <- function(p, cols, dir = "h", n = 30, border = "#00000000", lw = 0) {
  lo <- min(p[, if (dir == "h") 1 else 2]); hi <- max(p[, if (dir == "h") 1 else 2]); d <- (hi - lo) / n
  ax <- if (dir == "h") 1 else 2
  for (i in 0:(n - 1)) {
    q <- clip_poly(p, ax, lo + i * d - 0.4, TRUE); if (is.null(q) || nrow(q) < 3) next
    q <- clip_poly(q, ax, lo + (i + 1) * d + 0.4, FALSE); if (is.null(q) || nrow(q) < 3) next
    add_poly(q, ramp(cols, (i + 0.5) / n))
  }
  if (lw > 0) add_poly(p, "#00000000", border, lw)
}
card <- function(x0, y0, x1, y1, r = 22, fill = "#ffffff", border = BORDER, lw = 1.8, shadow = TRUE, cols = NULL, dir = "v") {
  if (shadow) { add_poly(rrect(x0 + 6, y0 + 6, x1 + 6, y1 + 6, r), "#ddd3f4AA")
    add_poly(rrect(x0 + 3, y0 + 3, x1 + 3, y1 + 3, r), "#e6defa") }
  if (is.null(cols)) add_poly(rrect(x0, y0, x1, y1, r), fill, border, lw)
  else grad_poly(rrect(x0, y0, x1, y1, r), cols, dir, 24, border, lw)
}
chev_r <- function(x, y, s = 1, col1 = "#c3b2ee", col2 = "#f6b2d7") {
  sh <- cbind(c(0, 15, 33, 15, 0, 18), c(-36, -36, 0, 36, 36, 0))
  add_poly(cbind(x + s * sh[, 1], y + s * sh[, 2]), col1)
  add_poly(cbind(x + 19 * s + s * sh[, 1], y + s * sh[, 2]), col2)
}
chev_d <- function(x, y, col = "#cdbcf2") {
  add_poly(cbind(x + c(-26, -13, 0, 13, 26, 0), y + c(-13, -13, 2, -13, -13, 15)), col)
}

px2mm <- 0.72 / 2.845
fit_px <- function(label, w, face = "plain") {
  if (!have_sf) return(NA_real_)
  sh <- suppressWarnings(systemfonts::shape_string(label, family = fam, size = 72,
                                                   weight = if (face == "bold") "bold" else "normal", italic = (face == "italic")))
  100 * w / (sh$metrics$width / 0.72)
}
# text: y is the vertical centre; px = font size in canvas px, or w = width the string `fit` should have
T <- function(x, y, label, px = 18, w = NULL, fit = label, col = INK, face = "plain", hjust = 0, angle = 0) {
  if (!is.null(w)) { p <- fit_px(fit, w, face); if (is.finite(p)) px <- p }
  texts[[length(texts) + 1]] <<- data.frame(x = x, y = y, label = label, size = px * px2mm, col = col,
                                            face = face, hjust = hjust, angle = angle)
  invisible(px)
}

sz_cap <- local({ p <- fit_px("new cases per year by", 161); if (is.finite(p)) p else 15.2 })
sz_sm  <- local({ p <- fit_px("Leukaemia (APL), suspension,", 217); if (is.finite(p)) p else 14.6 })
px_mtt <- local({ p <- fit_px("96-well, 24 / 48 / 72 h, 570 nm", 264); if (is.finite(p)) p else 18 })
# ====================================== HEADER ========================================
band <- cbind(c(0, W, W, 0), c(0, 0, 181, 181))
grad_poly(band, c("#dbe3ff", "#e7dcfa", "#f9dcea", "#fde5d9"), "h", 160)
grad_poly(cbind(c(0, W, W, 0), c(171, 171, 181, 181)), c("#c0cbf6", "#d8bdf0", "#f4c0dd", "#fae9b8"), "h", 120)
for (b in list(c(85, 57, 46), c(313, 141, 29), c(584, 22, 30), c(897, 128, 25), c(1228, 24, 27),
               c(1762, 133, 30), c(2108, 128, 28), c(2232, 32, 48))) add_poly(circ(b[1], b[2], b[3]), "#ffffff55")
T(1139, 62, "Piperine and Curcumin Against Leukaemia and Triple-Negative Breast Cancer", w = 1972, face = "bold", hjust = 0.5)
T(1139, 123, "In vitro cytotoxicity, apoptosis and gene expression in HL-60 and MDA cells",
  w = 1082, fit = "In vitro cytotoxicity, apoptosis and gene expression in HL-60 and MDA-MB-231 cells", hjust = 0.5)

section_head <- function(x0, y0, x1, y1, num, title, cols, tx, tw) {
  grad_poly(rrect(x0, y0, x1, y1, 8), cols, "h", 40)
  add_poly(circ(x0 + 30, (y0 + y1) / 2, 23), "#ffffff", BORDER, 1.5)
  T(x0 + 30, (y0 + y1) / 2 + 1, num, 24, face = "bold", hjust = 0.5)
  T(tx, (y0 + y1) / 2 + 1, title, w = tw, face = "bold")
}

# ====================================== PANEL 1 =======================================
card(43, 207, 736, 628)
section_head(62, 218, 724, 277, "1", "THE CLINICAL CHALLENGE", c("#e3dcfa", "#eee6fb"), 126, 314)
stat <- list(list(66, 269, c("#c8d7fb", "#e3eafd"), "34.4 M", c("new cases per year by", "2050")),
             list(287, 491, c("#f2c8df", "#fae3ef"), "> 3 M", c("breast cancer cases per", "year by 2040")),
             list(509, 713, c("#fdd3b5", "#fee8d6"), "58,785", c("paediatric leukaemia", "cases (2021)")))
for (s in stat) {
  grad_poly(rrect(s[[1]], 295, s[[2]], 417, 16), s[[3]], "v", 24)
  T((s[[1]] + s[[2]]) / 2, 329, s[[4]], w = c("34.4 M" = 116, "> 3 M" = 90, "58,785" = 117)[[s[[4]]]], face = "bold", hjust = 0.5)
  T((s[[1]] + s[[2]]) / 2, 372, s[[5]][1], sz_cap, hjust = 0.5); T((s[[1]] + s[[2]]) / 2, 394, s[[5]][2], sz_cap, hjust = 0.5)
}
bl <- c("Toxicity and resistance limit chemotherapy", "Shared PI3K/AKT/mTOR survival signalling", "Need: safer plant-derived agents")
for (i in 1:3) { add_poly(circ(75, 457 + 35 * (i - 1), 7), c("#8fa8ef", "#b99be8", "#f1a0d1")[i])
  T(96, 457 + 35 * (i - 1), bl[i], w = c(440, 436, 340)[i]) }
chev_r(741, 416)

# ====================================== PANEL 2 =======================================
card(793, 207, 1486, 628)
section_head(806, 218, 1474, 277, "2", "NATURAL PHYTOCHEMICALS", c("#ecdcf6", "#f7d9ea"), 876, 345)
card(815, 294, 1463, 432, 16, "#eaf6f2", "#7ecdbd", 1.8, FALSE)
card(815, 445, 1463, 583, 16, "#fdf5e6", "#f2d08a", 1.8, FALSE)
T(833, 324, "Piperine", w = 96, face = "bold"); T(833, 355, "Piper nigrum (black", w = 136, face = "italic")
T(833, 372, "pepper)", px = sz_sm, face = "italic"); T(833, 394, "Pro-apoptotic, P-gp", w = 132); T(833, 411, "inhibitor", px = sz_sm)
T(833, 475, "Curcumin", w = 110, face = "bold", fit = "Curcumin"); T(833, 506, "Curcuma longa", px = sz_sm, face = "italic")
T(833, 523, "(turmeric)", px = sz_sm, face = "italic"); T(833, 546, "Anti-proliferative", px = sz_sm); T(833, 563, "polyphenol", px = sz_sm)
T(1139, 601, "Natural agents vs standard drugs: doxorubicin, tamoxifen", w = 466, face = "italic", hjust = 0.5)

# ---- 2D structures (built from bond geometry; y flipped for the canvas) ----
CBOND <- "#1f2430"; OCOL <- "#e63946"; NCOL <- "#2f5ed8"
draw_mol <- function(A, B, L, lw = 2.3) {                     # A: id,x,y(math),lab ; B: a,b,ord,toward
  get <- function(id) as.numeric(A[A$id == id, c("x", "y")])
  lab <- setNames(A$lab, A$id)
  for (i in seq_len(nrow(B))) {
    p <- get(B$a[i]); q <- get(B$b[i]); v <- q - p; len <- sqrt(sum(v^2)); u <- v / len; nrm <- c(-u[2], u[1])
    sa <- if (nzchar(lab[B$a[i]])) 0.36 * L else 0; sb <- if (nzchar(lab[B$b[i]])) 0.36 * L else 0
    seg <- function(off, ta, tb) { p1 <- p + u * (sa + ta * len) + nrm * off; p2 <- q - u * (sb + tb * len) + nrm * off
    add_seg(p1[1], -p1[2], p2[1], -p2[2], CBOND, lw) }
    if (B$ord[i] == 1) seg(0, 0, 0)
    else if (B$ord[i] == 3) { seg(0, 0, 0); seg(0.13 * L, 0, 0); seg(-0.13 * L, 0, 0) }
    else if (B$toward[i] == "") { seg(0.075 * L, 0, 0); seg(-0.075 * L, 0, 0) }
    else { tw <- get(B$toward[i]); s <- sign(sum((tw - (p + q) / 2) * nrm)); seg(0, 0, 0); seg(s * 0.17 * L, 0.14, 0.14) }
  }
  for (i in seq_len(nrow(A))) if (nzchar(A$lab[i])) {
    col <- if (grepl("^N", A$lab[i])) NCOL else OCOL
    T(A$x[i], -A$y[i] + 1, A$lab[i], 0.56 * L, col = col, face = "bold", hjust = 0.5)
  }
}
dirv <- function(deg, L) L * c(cos(deg * pi / 180), sin(deg * pi / 180))
ringA <- function(prefix, cen, L, degs) {                      # ring atoms at given vertex angles
  data.frame(id = paste0(prefix, seq_along(degs)), x = cen[1] + L * cos(degs * pi / 180),
             y = cen[2] + L * sin(degs * pi / 180), lab = "", stringsAsFactors = FALSE) }
ringB <- function(prefix, n, dbl, cen_id) {
  data.frame(a = paste0(prefix, 1:n), b = paste0(prefix, c(2:n, 1)), ord = ifelse(1:n %in% dbl, 2, 1),
             toward = ifelse(1:n %in% dbl, cen_id, ""), stringsAsFactors = FALSE) }

# piperine  (benzodioxole - CH=CH-CH=CH - C(=O) - piperidine)
{ L <- 31; c0 <- c(1150, -370)
  Ar <- ringA("r", c0, L, c(30, 90, 150, 210, 270, 330))                 # r1 (chain) ... r3,r4 (O)
  Ar <- rbind(Ar, data.frame(id = "ctr", x = c0[1], y = c0[2], lab = "", stringsAsFactors = FALSE))
  pt <- function(prev, deg) prev + dirv(deg, L)
  r1 <- as.numeric(Ar[1, 2:3]); r3 <- as.numeric(Ar[3, 2:3]); r4 <- as.numeric(Ar[4, 2:3])
  Ca <- pt(r1, 30); Cb <- pt(Ca, -30); Cc <- pt(Cb, 30); Cd <- pt(Cc, -30); Cco <- pt(Cd, 30)
  Oc <- Cco + c(0, L); Nn <- pt(Cco, -30); pc <- Nn + c(0.866 * L, -0.5 * L)
  cen5 <- (r3 + r4) / 2 + c(-0.688 * L, 0); R5 <- 0.8507 * L
  O3 <- cen5 + R5 * c(cos(108 * pi / 180), sin(108 * pi / 180)); Cm <- cen5 + R5 * c(-1, 0)
  O4 <- cen5 + R5 * c(cos(252 * pi / 180), sin(252 * pi / 180))
  pip <- ringA("p", pc, L, c(150, 90, 30, -30, -90, -150)); pip$lab[1] <- "N"; pip$x[1] <- Nn[1]; pip$y[1] <- Nn[2]
  A <- rbind(Ar, pip,
             data.frame(id = c("Ca", "Cb", "Cc", "Cd", "Cco", "Oc", "O3", "O4", "Cm"),
                        x = c(Ca[1], Cb[1], Cc[1], Cd[1], Cco[1], Oc[1], O3[1], O4[1], Cm[1]),
                        y = c(Ca[2], Cb[2], Cc[2], Cd[2], Cco[2], Oc[2], O3[2], O4[2], Cm[2]),
                        lab = c("", "", "", "", "", "O", "O", "O", ""), stringsAsFactors = FALSE))
  B <- rbind(ringB("r", 6, c(1, 3, 5), "ctr"), ringB("p", 6, integer(0), ""),
             data.frame(a = c("r1", "Ca", "Cb", "Cc", "Cd", "Cco", "Cco", "r3", "r4", "O3", "O4"),
                        b = c("Ca", "Cb", "Cc", "Cd", "Cco", "Oc", "p1", "O3", "O4", "Cm", "Cm"),
                        ord = c(1, 2, 1, 2, 1, 2, 1, 1, 1, 1, 1),
                        toward = c("", "Cc", "", "Cb", "", "", "", "", "", "", ""), stringsAsFactors = FALSE))
  draw_mol(A, B, L)
}
# curcumin (diketo form, as drawn in the original)
{ L <- 32; c0 <- c(1103, -535)
  Ar <- ringA("a", c0, L, c(30, 90, 150, 210, 270, 330)); ctrL <- data.frame(id = "cl", x = c0[1], y = c0[2], lab = "")
  pt <- function(prev, deg) prev + dirv(deg, L)
  a1 <- as.numeric(Ar[1, 2:3]); a3 <- as.numeric(Ar[3, 2:3]); a4 <- as.numeric(Ar[4, 2:3])
  Ca <- pt(a1, 30); Cb <- pt(Ca, -30); Cc <- pt(Cb, 30); Cm <- pt(Cc, -30); Cc2 <- pt(Cm, 30); Cb2 <- pt(Cc2, -30)
  Ca2 <- pt(Cb2, 30); b1 <- pt(Ca2, -30); cR <- b1 - dirv(150, L)
  Br <- ringA("b", cR, L, c(150, 90, 30, -30, -90, -150)); ctrR <- data.frame(id = "cr", x = cR[1], y = cR[2], lab = "")
  b3 <- as.numeric(Br[3, 2:3]); b4 <- as.numeric(Br[4, 2:3])
  Om1 <- a3 + dirv(150, L); Me1 <- Om1 + c(0, L); Oh1 <- a4 + dirv(210, L)
  Om2 <- b3 + dirv(30, L); Me2 <- Om2 + c(0, L); Oh2 <- b4 + dirv(-30, L)
  Oc1 <- Cc + c(0, L); Oc2 <- Cc2 + c(0, L)
  X <- data.frame(id = c("Ca", "Cb", "Cc", "Cm", "Cc2", "Cb2", "Ca2", "Om1", "Me1", "Oh1", "Om2", "Me2", "Oh2", "Oc1", "Oc2"),
                  x = c(Ca[1], Cb[1], Cc[1], Cm[1], Cc2[1], Cb2[1], Ca2[1], Om1[1], Me1[1], Oh1[1], Om2[1], Me2[1], Oh2[1], Oc1[1], Oc2[1]),
                  y = c(Ca[2], Cb[2], Cc[2], Cm[2], Cc2[2], Cb2[2], Ca2[2], Om1[2], Me1[2], Oh1[2], Om2[2], Me2[2], Oh2[2], Oc1[2], Oc2[2]),
                  lab = c("", "", "", "", "", "", "", "O", "", "OH", "O", "", "OH", "O", "O"), stringsAsFactors = FALSE)
  A <- rbind(Ar, ctrL, Br, ctrR, X)
  B <- rbind(ringB("a", 6, c(1, 3, 5), "cl"), ringB("b", 6, c(1, 3, 5), "cr"),
             data.frame(a = c("a1", "Ca", "Cb", "Cc", "Cm", "Cc2", "Cb2", "Ca2", "a3", "Om1", "a4", "b3", "Om2", "b4", "Cc", "Cc2"),
                        b = c("Ca", "Cb", "Cc", "Cm", "Cc2", "Cb2", "Ca2", "b1", "Om1", "Me1", "Oh1", "Om2", "Me2", "Oh2", "Oc1", "Oc2"),
                        ord = c(1, 2, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 2, 2),
                        toward = c("", "Cc", "", "", "", "", "Cc2", "", "", "", "", "", "", "", "", ""), stringsAsFactors = FALSE))
  draw_mol(A, B, L)
}
chev_r(1492, 416)

# ====================================== PANEL 3 =======================================
card(1543, 207, 2237, 628)
section_head(1556, 218, 2224, 277, "3", "CELL MODELS AND TREATMENTS", c("#f8d5e6", "#fde4d6"), 1627, 391)
card(1566, 294, 1880, 466, 18, "#f6f3fe", "#cfc6f2", 1.8, FALSE)
card(1899, 294, 2214, 466, 18, "#fdf3f8", "#f6c5d8", 1.8, FALSE)
for (c in list(c(1643, 341, 23), c(1724, 324, 28), c(1696, 357, 17), c(1772, 317, 17), c(1807, 345, 22))) {
  add_poly(circ(c[1], c[2], c[3]), "#e4dcfa", "#c9bdf3", 1.8); add_poly(circ(c[1], c[2], c[3] * 0.62), "#b9a8ee", "#a692e6", 1) }
add_seg(1912, 374, 2203, 374, "#f3a0c8", 2.5)
for (e in list(c(1976, 333, 40, 17, 12), c(2043, 318, 36, 17, 14), c(2000, 352, 38, 17, -8),
               c(2096, 353, 40, 17, -22), c(2138, 328, 34, 16, -35), c(2171, 353, 34, 17, 40))) {
  add_poly(ell(e[1], e[2], e[3], e[4], e[5]), "#f9d0e1", "#f1a0c0", 1.6)
  add_poly(ell(e[1] + 2, e[2], 12, 8, e[5]), "#f3a2c4", "#ee8db6", 1) }
T(1580, 394, "HL-60", w = 67, face = "bold"); T(1580, 421, "Leukaemia (APL), suspension,", w = 217); T(1580, 439, "RPMI-1640", px = sz_sm)
T(1913, 394, "MDA", px = 24, face = "bold", fit = "MDA-MB-231"); T(1913, 421, "TNBC, adherent, DMEM", px = sz_sm)
T(1566, 489, "Treatments", w = 112, face = "bold")
pill <- function(x0, y0, x1, y1, cols, border, label, tcol = INK, w = NULL) {
  grad_poly(rrect(x0, y0, x1, y1, (y1 - y0) / 2), cols, "h", 24, border, 1.8)
  T((x0 + x1) / 2, (y0 + y1) / 2 + 1, label, w = w, px = 17.5, face = "bold", col = tcol, hjust = 0.5) }
pill(1566, 517, 1768, 557, c("#a9ddd0", "#d6efe8"), "#6fc3b0", "Piperine 50\u20131000 \u00b5M", w = 172)
pill(1782, 517, 1965, 557, c("#f9dc9f", "#fdeccb"), "#f1c25c", "Curcumin 1000 \u00b5M")
pill(1979, 517, 2150, 557, c("#f58fa8", "#f9bccb"), "#e5607f", "Doxorubicin 1 \u00b5M")
pill(1566, 567, 1734, 607, c("#c4b0f5", "#e0d4fa"), "#a68de9", "Tamoxifen 15 \u00b5M")
pill(1747, 567, 1904, 607, c("#2f3548", "#4d566d"), "#232838", "Positive control", tcol = "#ffffff")   # distinct: dark charcoal
pill(1917, 567, 2083, 607, c("#9dd0f2", "#cfe8fa"), "#6fb2e4", "Negative control")                      # distinct: sky blue
chev_d(1140, 648)

# ====================================== METHODS =======================================
card(43, 670, 2237, 862, 26)
grad_poly(rrect(55, 681, 247, 849, 18), c("#e6dcf9", "#dde6fd"), "v", 24)
add_poly(circ(151, 729, 24), "#ffffff", BORDER, 1.8); T(151, 730, "4", 26, face = "bold", hjust = 0.5)
T(151, 786, "METHODS", w = 108, face = "bold", hjust = 0.5)
card(276, 681, 729, 850, 20, cols = c("#f4f1fd", "#ffffff"), dir = "h", shadow = FALSE, border = "#cfc6f2")
add_poly(rrect(292, 719, 420, 812, 12), "#f3effc", "#b6a6ee", 1.8)
for (cx in 1:4) for (ry in 1:3) add_poly(circ(c(313, 343, 372, 398)[cx], c(739, 766, 792)[ry], 11),
                                         c("#fbe48a", "#ecc2d3", "#d8aeee", "#b99ae9")[cx], c("#f1d56a", "#dca8bf", "#c28fe6", "#a083e2")[cx], 1)
T(436, 734, "MTT assay", w = 120, face = "bold"); T(436, 770, "96-well, 24 / 48 / 72 h, 570 nm", w = 264)
chev_r(736, 766, 0.85)
card(775, 681, 1228, 850, 20, cols = c("#eef9fb", "#ffffff"), dir = "h", shadow = FALSE, border = "#a9dcec")
qc <- c("#e8eafb", "#fde4ea", "#e4f5ee", "#fdecd9")
qx <- list(c(794, 854, 698, 758), c(854, 915, 698, 758), c(794, 854, 758, 818), c(854, 915, 758, 818))
for (i in 1:4) add_poly(cbind(qx[[i]][c(1, 2, 2, 1)], qx[[i]][c(3, 3, 4, 4)]), qc[i])
add_poly(cbind(c(794, 915, 915, 794), c(698, 698, 818, 818)), "#00000000", "#9fcde8", 2)
add_dashed(854, 698, 854, 818, "#9aa9d0", 1.3, 5, 4); add_dashed(794, 758, 915, 758, "#9aa9d0", 1.3, 5, 4)
set.seed(11)
clu <- function(cx, cy, n, sx, sy, col) { add_poly_pts <- cbind(rnorm(n, cx, sx), rnorm(n, cy, sy))
for (k in seq_len(n)) add_poly(circ(add_poly_pts[k, 1], add_poly_pts[k, 2], 2.4, 10), col) }
clu(824, 733, 26, 5, 5, "#8c85e0"); clu(884, 728, 55, 8, 7, "#ef7b94"); clu(830, 785, 85, 9, 9, "#4cbf8f"); clu(884, 785, 42, 7, 7, "#f4a850")
T(798, 709, "Necr.", 12.5, face = "bold"); T(911, 709, "Late", 12.5, face = "bold", hjust = 1)
T(798, 811, "Live", 12.5, face = "bold"); T(911, 811, "Early", 12.5, face = "bold", hjust = 1)
T(780, 758, "PI", 12, angle = 270, hjust = 0.5); T(855, 831, "Annexin V-FITC", 12.5, hjust = 0.5)
T(935, 734, "Annexin V / PI flow cytometry", w = 283, face = "bold"); T(935, 770, "HL-60, 24 h, 10,000 events", w = 222)
chev_r(1232, 766, 0.85)
card(1273, 681, 1727, 850, 20, cols = c("#fdeff4", "#ffffff"), dir = "h", shadow = FALSE, border = "#f4c5d6")
add_poly(rrect(1293, 717, 1413, 814, 8), "#ffffff", "#f0a0b8", 1.8)
add_dashed(1300, 765, 1407, 765, "#b9b6d6", 1.3, 6, 4)
xs <- seq(1302, 1405, length.out = 60)
for (k in 1:3) { xm <- c(1334, 1356, 1378)[k]; add_path(xs, 806 - 76 / (1 + exp(-(xs - xm) / 9)), c("#ee7fa3", "#d58be8", "#8a9bf0")[k], 3) }
T(1433, 734, "RT-qPCR: TNF-\u03b1, p21", w = 235, face = "bold"); T(1433, 770, "GAPDH reference, 2^(\u2212\u0394\u0394Ct)", w = 248)
chev_r(1730, 766, 0.85)
card(1771, 681, 2225, 850, 20, cols = c("#f3f5fd", "#ffffff"), dir = "h", shadow = FALSE, border = "#c9cdf3")
for (b in list(c(1795, 1825, 784, "#d7dee8", 772), c(1838, 1868, 762, "#e6dcf8", 750), c(1880, 1910, 741, "#c4b0ef", 730))) {
  add_poly(rrect_top(as.numeric(b[1]), as.numeric(b[3]), as.numeric(b[2]), 811, 4), b[4])
  add_seg((as.numeric(b[1]) + as.numeric(b[2])) / 2, as.numeric(b[5]), (as.numeric(b[1]) + as.numeric(b[2])) / 2, as.numeric(b[3]), "#444a58", 1.5) }
add_seg(1786, 811.5, 1918, 811.5, "#2b2f3a", 1.8, "butt"); T(1895, 725, "***", 27, face = "bold", hjust = 0.5)
T(1932, 734, "Statistics", w = 103, face = "bold"); T(1932, 770, "Mean \u00b1 SD, ANOVA + Tukey, p <", w = 284); T(1932, 791, "0.05", px = px_mtt)
chev_d(1140, 886)

# ====================================== RESULTS =======================================
res_head <- function(x0, x1, tagx, tag, title, tx, cols, tw, fit = title) {
  grad_poly(rrect(x0, 924, x1, 982, 8), cols, "h", 40)
  add_poly(rrect(tagx - 25, 934, tagx + 26, 972, 12), "#ffffff"); T(tagx, 953, tag, 24, face = "bold", hjust = 0.5)
  T(tx, 953, title, w = tw, fit = fit, face = "bold") }
px_leg <- local({ p <- fit_px("Negative ctrl", 91); if (is.finite(p)) p else 16.5 })
legend_item <- function(x, y, col, label) { add_poly(rrect(x, y - 8, x + 16, y + 8, 4), col); T(x + 24, y, label, px = px_leg, col = "#2b2f3a") }

# ---- 5A HL-60 viability (bar heights read from the original figure) ----
card(43, 911, 570, 1411)
res_head(56, 557, 93, "5A", "HL-60: VIABILITY (MTT)", 126, c("#e6dcf9", "#ebe2fa"), 281)
lg <- list(c(63, 1000, "neg", "Negative ctrl"), c(198, 1000, "pos", "Positive ctrl"), c(327, 1000, "dox", "Doxorubicin"),
           c(63, 1026, "pip", "Piperine"), c(166, 1026, "cur", "Curcumin"), c(280, 1026, "combo", "PIP+CUR+DOX"))
for (l in lg) legend_item(as.numeric(l[1]), as.numeric(l[2]), COL[[l[3]]], l[4])
v5a <- rbind(c(100, 48.2, 50.0, 55.0, 50.2, 49.5), c(100, 32.2, 30.7, 49.9, 48.5, 47.8), c(100, 38.2, 36.4, 87.2, 72.9, 52.4))
bar_grad <- function(x0, x1, ytop, ybot, col, r = 3) {
  grad_poly(rrect_top(x0, ytop, x1, ybot, r), c(lighten(col, 0.30), col), "v", 14) }
yb <- 1345.5; ysc <- 2.885; xb <- c(140.5, 279.5, 418.5); nm <- c("neg", "pos", "dox", "pip", "cur", "combo")
add_dashed(131, 1057, 548, 1057, "#e2deef", 1.2, 4, 4); add_dashed(131, 1201.5, 548, 1201.5, "#e2deef", 1.2, 4, 4)
add_seg(131, 1057, 131, yb, "#d3d6e0", 1.5, "butt"); add_seg(131, yb, 548, yb, "#d3d6e0", 1.5, "butt")
for (g in 1:3) for (k in 1:6) bar_grad(xb[g] + 21 * (k - 1), xb[g] + 21 * (k - 1) + 17, yb - ysc * v5a[g, k], yb, COL[[nm[k]]])
for (t in list(c(100, 1057), c(50, 1201.5), c(0, yb))) T(124, as.numeric(t[2]), t[1], 15, col = "#555b69", hjust = 1)
T(66, 1202, "Viability (%)", w = 80, col = "#555b69", angle = 90, hjust = 0.5)
for (g in 1:3) T(c(200, 339, 478)[g], 1364, c("24 h", "48 h", "72 h")[g], w = 33, face = "bold", hjust = 0.5)

# ---- 5B MDA viability ----
card(605, 911, 1111, 1411)
res_head(618, 1099, 655, "5B", "MDA: VIABILITY (MTT)", 688, c("#f1d9ee", "#e8defa"), 364, fit = "MDA-MB-231: VIABILITY (MTT)")
lg <- list(c(626, 1000, "neg", "Negative ctrl"), c(761, 1000, "pos", "Positive ctrl"), c(889, 1000, "dox", "Doxorubicin"),
           c(626, 1026, "tam", "Tamoxifen"), c(744, 1026, "pip", "Piperine"), c(847, 1026, "cur", "Curcumin"))
for (l in lg) legend_item(as.numeric(l[1]), as.numeric(l[2]), COL[[l[3]]], l[4])
v5b <- list(c(100, 25.3, 32.7, 45, 20.2, 21.5), c(100, 8.2, 28.2, 42.4, 8.5, 6.7), c(100, 34.8, 11.3, 9.3, 8.2))
lab5b <- list(c("", "26", "33", "45", "20", "22"), c("", "8", "28", "42", "9", "7"), c("", "35", "12", "10", "8"))
nm5b <- c("neg", "pos", "dox", "tam", "pip", "cur"); xb5 <- c(702, 834, 966)
add_dashed(693, 1057, 1090, 1057, "#e2deef", 1.2, 4, 4); add_dashed(693, 1201.5, 1090, 1201.5, "#e2deef", 1.2, 4, 4)
add_seg(693, 1057, 693, yb, "#d3d6e0", 1.5, "butt"); add_seg(693, yb, 1090, yb, "#d3d6e0", 1.5, "butt")
for (g in 1:3) for (k in seq_along(v5b[[g]])) {
  x0 <- xb5[g] + 20 * (k - 1); ytp <- yb - ysc * v5b[[g]][k]
  bar_grad(x0, x0 + 16.5, ytp, yb, COL[[nm5b[k]]])
  if (nzchar(lab5b[[g]][k])) T(x0 + 8.5, ytp - 11, lab5b[[g]][k], 13.5, col = "#555b69", hjust = 0.5) }
for (t in list(c(100, 1057), c(50, 1201.5), c(0, yb))) T(686, as.numeric(t[2]), t[1], 15, col = "#555b69", hjust = 1)
T(628, 1202, "Viability (%)", w = 80, col = "#555b69", angle = 90, hjust = 0.5)
for (g in 1:3) T(c(759, 891, 1023)[g], 1364, c("24 h", "48 h", "72 h")[g], w = 33, face = "bold", hjust = 0.5)

# ---- 5C HL-60 apoptosis (means of the raw flow-cytometry replicates) ----
card(1146, 911, 1780, 1411)
res_head(1160, 1768, 1186, "5C", "HL-60: APOPTOSIS (24 h)", 1230, c("#f9d6e5", "#fde4d6"), 300)
for (l in list(c(1167, "Live", LIVE), c(1240, "Apoptotic", APOP), c(1353, "Necrotic", NECR))) legend_item(as.numeric(l[1]), 1000, l[3], l[2])
fl <- list("Negative ctrl" = list(c(91, 61, 70), c(6.7, 16, 10.5), c(2.3, 23, 19.5)),
           "Positive ctrl" = list(c(3.2, 3.3, 2.4), c(89.6, 81.3, 93.1), c(7.2, 15.4, 4.5)),
           "Doxorubicin"   = list(c(5.7, 27.5, 10.8), c(80, 58.9, 70.3), c(14.3, 13.6, 18.9)),
           "Piperine"      = list(c(2.8, 2.5, 3.3), c(90.4, 94.2, 91), c(6.8, 3.3, 5.7)),
           "Curcumin"      = list(c(4.2, 7, 2.8), c(89.5, 49.9, 89.9), c(6.3, 43.1, 7.3)),
           "PIP + DOX"     = list(c(3.1, 6, 3.9), c(88.9, 82.7, 82.1), c(8, 11.3, 14)),
           "CUR + DOX"     = list(c(6.2, 9.3, 13.3), c(81.8, 62.2, 72.8), c(12, 28.5, 13.9)),
           "PIP + CUR"     = list(8.8, 44.3, 46.9),            # single run (n = 1)
           "PIP+CUR+DOX"   = list(9.1, 54.8, 36.1))            # single run (n = 1)
x0 <- 1332; wbar <- 405
for (i in seq_along(fl)) {
  m <- sapply(fl[[i]], mean); m <- 100 * m / sum(m); yc <- 1070 + 32.5 * (i - 1)
  edges <- x0 + wbar * c(0, cumsum(m)) / 100
  for (k in 1:3) add_poly(cbind(edges[c(k, k + 1, k + 1, k)], yc + c(-12, -12, 12, 12)), c(LIVE, APOP, NECR)[k])
  T(1323, yc, names(fl)[i], px = px_leg, col = "#2b2f3a", hjust = 1) }
for (t in list(c(1331, "0 %"), c(1533, "50 %"), c(1736, "100 %"))) T(as.numeric(t[1]), 1360, t[2], 14, col = "#555b69", hjust = 0.5)

# ---- 5D qPCR ----
card(1816, 911, 2237, 1411)
res_head(1830, 2223, 1858, "5D", "TNF-\u03b1 AND p21 (RT-qPCR)", 1900, c("#fde3d3", "#fdf0c8"), 306)
legend_item(1837, 1000, "#7c3aed", "TNF-\u03b1"); legend_item(1928, 1000, "#ec4899", "p21")
T(1839, 1026, "log2 fold change vs negative ctrl", 14.5, col = "#555b69")
y0q <- 1077; qs <- 33.5
for (v in c(-2, -4, -6)) add_dashed(1905, y0q - qs * v, 2220, y0q - qs * v, "#e2deef", 1.2, 4, 4)
add_seg(1905, y0q, 1905, 1345, "#cfd0ea", 1.5, "butt"); add_seg(1905, y0q, 2220, y0q, "#2b2f3a", 1.8, "butt")
for (v in c(0, -2, -4, -6)) T(1893, y0q - qs * v, ifelse(v == 0, "0", paste0("-", abs(v))), 14, col = "#555b69", hjust = 1)
qd <- list(list(1944, "POS", c(-5.4, -5.8)), list(2022, "DOX", c(-1.2, -2.1)), list(2101, "PIP", c(-3.6, -1.8)), list(2179, "PIP+DOX", c(-1.2, -3.1)))
for (g in qd) for (k in 1:2) {
  xl <- g[[1]] + c(-30, 2)[k]; ybt <- y0q - qs * g[[3]][k]
  grad_poly(rrect(xl, y0q, xl + 27, ybt, 3),
            if (k == 1) c("#b38af5", "#7c3aed") else c("#f59ac1", "#ec4899"), "v", 14)
  T(xl + 13.5, ybt + 12, as.character(g[[3]][k]), 13.5, col = "#555b69", hjust = 0.5) }
for (g in qd) T(g[[1]], 1362, g[[2]], 15, face = "bold", hjust = 0.5)
chev_d(1140, 1435)

# ====================================== OUTCOMES ======================================
card(43, 1453, 2237, 1585, 26)
grad_poly(rrect(55, 1465, 247, 1572, 18), c("#e6dcf9", "#dde6fd"), "v", 24)
add_poly(circ(151, 1489, 24), "#ffffff", BORDER, 1.8); T(151, 1490, "6", 26, face = "bold", hjust = 0.5)
T(151, 1539, "OUTCOMES", w = 124, face = "bold", hjust = 0.5)
oc <- list(list(276, 729, c("#f6f2fd", "#ffffff"), "#cfc6f2", "#b7a3ee", c("Piperine and curcumin reduced viability in", "both HL-60 and MDA cells.")),
           list(775, 1228, c("#fdeef3", "#ffffff"), "#f4c5d6", "#f4a0c8", c("MDA: 7\u20139 % viability at 48 h,", "below doxorubicin and tamoxifen.")),
           list(1273, 1727, c("#ecf8fb", "#ffffff"), "#aadbea", "#8ad4e6", c("HL-60: piperine gave ~92 % apoptosis;", "piperine + curcumin shifted cells towards", "necrosis.")),
           list(1771, 2225, c("#f2f4fd", "#ffffff"), "#c9cdf3", "#a8b0f3", c("The fold change observed in TNF-\u03b1 or p21", "was not statistically significant, so the", "mechanism remains open.")))
px_out <- local({ p <- fit_px("Piperine and curcumin reduced viability in", 376); if (is.finite(p)) p else 21 })
for (o in oc) {
  card(o[[1]], 1465, o[[2]], 1573, 20, cols = o[[3]], dir = "h", shadow = FALSE, border = o[[4]])
  add_poly(circ(o[[1]] + 29, 1519, 12), o[[5]])
  ys <- if (length(o[[6]]) == 3) c(1492, 1515, 1538) else c(1492, 1515)
  for (i in seq_along(o[[6]])) T(o[[1]] + 52, ys[i], o[[6]][i], px = px_out) }
T(1139, 1603, "PIP, piperine; CUR, curcumin; DOX, doxorubicin; POS, positive control; TNBC, triple-negative breast cancer; APL, acute promyelocytic leukaemia. Mean of triplicates; n = 1 for PIP+CUR flow data.",
  w = 1346, hjust = 0.5, col = "#2b2f3a")

# ====================================== ASSEMBLE ======================================
P <- do.call(rbind, polys); S <- do.call(rbind, segs); Tx <- do.call(rbind, texts)
P$lw <- P$lw * 0.337; S$lw <- S$lw * 0.337          # canvas px -> ggplot linewidth (mm)
p <- ggplot() + coord_fixed(xlim = c(0, W), ylim = c(H, 0), expand = FALSE) + scale_y_reverse() +
  geom_polygon(data = P, aes(x, y, group = id, fill = fill, colour = col, linewidth = lw)) +
  geom_segment(data = S[S$cap == "round", ], aes(x, y, xend = xe, yend = ye, colour = col, linewidth = lw), lineend = "round") +
  geom_segment(data = S[S$cap == "butt", ], aes(x, y, xend = xe, yend = ye, colour = col, linewidth = lw), lineend = "butt") +
  geom_text(data = Tx, aes(x, y, label = label, size = size, colour = col, fontface = face, hjust = hjust, angle = angle),
            family = fam, vjust = 0.5) +
  scale_fill_identity() + scale_colour_identity() + scale_size_identity() + scale_linewidth_identity() +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(0, 0, 0, 0))

png_dev <- if (use_ragg) ragg::agg_png else "png"
ggsave(file.path(out_dir, "Graphical_abstract_MDA.png"), p, device = png_dev, width = W / 100, height = H / 100, dpi = 210, bg = "white")
ggsave(file.path(out_dir, "Graphical_abstract_MDA.pdf"), p, device = if (use_ragg) cairo_pdf else "pdf", width = W / 100, height = H / 100, bg = "white")