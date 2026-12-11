# =====================================================================
#  Curcumin and PI3K/Akt signalling in breast cancer and leukaemia
#  Pastel schematic on a white background (ggplot2 + ragg)
#  Output: C:/Users/PARTHIB/Downloads/curcumin_PI3K_Akt_schematic.png (+ .pdf)
#  Box sizes are measured from the text, so every box fits its label.
# =====================================================================

for (p in c("ggplot2", "ragg", "systemfonts"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2)

out_dir <- Sys.getenv("CURCUMIN_OUT", "C:/Users/PARTHIB/Downloads")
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
W_IN <- 14; H_IN <- 10.33; XL <- c(0, 140); YL <- c(-6.3, 97)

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
rrect(1, 89.8, 139, 96, c("#FFF1B8", "#F2B705"), 1.5, 1.2)
add_text(70, 93.7, "Curcumin targets PI3K/Akt survival signalling in breast cancer and leukaemia",
         15, "bold")
add_text(70, 91.2, "Breast cancer   |   leukaemia   |   reversal of drug resistance",
         9.5, "italic", col = "#55627A")

# =====================================================================
#  PANEL A : source and structure
# =====================================================================
panel(1, 47, 34, 87.5, pal$yel, "A | Source and structure")
s1 <- box("Curcuma longa L.\n(turmeric)", 9.5, 81, pal$yel, face = c("italic", "plain"))
s2 <- box("Zingiberaceae\n(ginger family)", 25.5, 81, pal$peach, face = c("bold", "plain"))
tg1 <- box("\u03B2-diketone linker\n(Michael acceptor)", 17.5, 74.2, pal$pink, pt = 8, face = c("bold", "plain"))

s <- 2.35; x0 <- 17.5 - 4.33 * s; y0 <- 64.5
TR <- function(x, y) c(x0 + s * x, y0 + s * y)
arr(s1$cx, s1$y0, s1$cx, y0 + 2.0 * s + 2.2); arr(s2$cx, s2$y0, s2$cx, y0 + 2.0 * s + 2.2)

hexV <- function(cx, cy) { ang <- c(30, 90, 150, 210, 270, 330) * pi / 180; cbind(cx + cos(ang), cy + sin(ang)) }
bond <- function(p, q, col = "#33405A", lw = 0.55) {
  a <- TR(p[1], p[2]); b <- TR(q[1], q[2]); seg(a[1], a[2], b[1], b[2], col, lw) }
dbl_in <- function(p, q, cx, cy) {
  m <- c((p[1] + q[1]) / 2, (p[2] + q[2]) / 2); v <- c(cx - m[1], cy - m[2]); v <- v / sqrt(sum(v^2)) * 0.17
  bond(p + (q - p) * 0.13 + v, q - (q - p) * 0.13 + v) }
dbl_side <- function(p, q, sgn = 1) {
  d <- q - p; n <- c(-d[2], d[1]) / sqrt(sum(d^2)) * 0.17 * sgn
  bond(p + d * 0.1 + n, q - d * 0.1 + n) }
ring <- function(cx, cy) { R <- hexV(cx, cy)
for (i in 1:6) bond(R[i, ], R[i %% 6 + 1, ])
for (e in list(c(1, 2), c(3, 4), c(5, 6))) dbl_in(R[e[1], ], R[e[2], ], cx, cy); R }
R1 <- ring(0, 0); R2 <- ring(8.66, 0)
A_ <- c(1.732, 1.0); B_ <- c(2.598, 0.5); C_ <- c(3.464, 1.0); D_ <- c(4.33, 0.5)
E_ <- c(5.196, 1.0); F_ <- c(6.062, 0.5); G_ <- c(6.928, 1.0)
bond(R1[1, ], A_); bond(A_, B_); bond(B_, C_); bond(C_, D_); bond(D_, E_); bond(E_, F_); bond(F_, G_); bond(G_, R2[3, ])
dbl_side(A_, B_, -1); dbl_side(F_, G_, -1)
OC <- c(3.464, 2.0); OE <- c(5.196, 2.0)
bond(C_, OC); dbl_side(C_, OC, 1); bond(E_, OE); dbl_side(E_, OE, 1)
# phenol OH (para) and methoxy (meta) on each ring
OH1 <- c(-1.732, -1.0); OH2 <- c(10.392, -1.0)
bond(R1[4, ], OH1); bond(R2[6, ], OH2)
OM1 <- c(0, -2.0); CM1 <- c(0.866, -2.5); OM2 <- c(8.66, -2.0); CM2 <- c(7.794, -2.5)
bond(R1[5, ], OM1); bond(OM1, CM1); bond(R2[5, ], OM2); bond(OM2, CM2)
lab <- function(p, t, col = "#C0576F") { q <- TR(p[1], p[2]); dot(q[1], q[2], "#FFFFFF", "#FFFFFF", 4.6)
add_text(q[1], q[2], t, 10, "bold", col = col) }
lab(OC, "O"); lab(OE, "O"); lab(OH1, "HO"); lab(OH2, "OH"); lab(OM1, "O"); lab(OM2, "O")
q <- TR(CM1[1] + 0.35, CM1[2]); add_text(q[1], q[2], "CH3", 8, "plain", "#44506A")
q <- TR(CM2[1] - 0.35, CM2[2]); add_text(q[1], q[2], "CH3", 8, "plain", "#44506A")
add_text(17.5, y0 - 3.2 * s - 0.3, "keto form shown (enol tautomer also present)", 7.2, "italic", "#6B7A94")
fa <- box("C21H20O6  |  MW \u2248 368 g/mol", 17.5, 55.2, pal$yel, face = "bold")
fb <- box("Principal curcuminoid (3\u20138 % of turmeric)\nLipophilic; unstable at alkaline pH, light",
          17.5, 50.2, pal$blue, pt = 8.2)

# =====================================================================
#  PANEL B : mechanism
# =====================================================================
panel(35.5, 47, 103, 87.5, pal$lav, "B | Mechanism: curcumin blocks PI3K/Akt/mTOR survival signalling")
bx0 <- 36.8; bx1 <- 101.7
cols <- list(
  list("Bax \u2191, Bcl-2 \u2193\nXIAP \u2193",                 "Cytochrome c, caspase-9/3\nPARP cleavage", pal$coral),
  list("Cell-cycle\nregulators",                                  "G2/M arrest\np53-dep. apoptosis",          pal$blue),
  list("NF-\u03BAB, STAT3 \u2193",                                "Invasion and\nangiogenesis \u2193",       pal$yel),
  list("mTORC1 \u2193\n(autophagy)",                              "Protein synthesis\nand growth \u2193",    pal$peach))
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
plab <- c("Growth-factor\nreceptor (EGFR)", "PI3K", "PIP2 \u2192 PIP3\n(PTEN reverses)",
          "Akt\np-Ser473", "mTORC1")
pfill <- list(pal$lav, pal$mint, pal$yel, pal$pink, pal$peach)
pw <- sapply(plab, boxw, face = "bold")
pw[1] <- boxw(plab[1]); pw[3] <- boxw(plab[3])
g <- 2.6; y_path <- 74.6; px <- numeric(5); px[5] <- cx_c[4]
edge <- px[5] - pw[5] / 2
for (i in 4:1) { px[i] <- edge - g - pw[i] / 2; edge <- px[i] - pw[i] / 2 }
pb <- vector("list", 5)
for (i in 1:5) pb[[i]] <- box(plab[i], px[i], y_path, pfill[[i]], w = pw[i],
                              face = if (i %in% c(2, 5)) "bold" else if (i == 4) c("bold", "plain") else "plain")
for (i in 1:4) arr(pb[[i]]$x1, y_path, pb[[i + 1]]$x0, y_path)
pip <- box("CURCUMIN", (px[2] + px[4]) / 2, 81.4, pal$yel, pt = 10.5, face = "bold", padx = 2.2, lw = 0.9)
inh(pip$cx - 3, pip$y0, px[2], pb[[2]]$y1 + 0.1)
inh(pip$cx + 3, pip$y0, px[4], pb[[4]]$y1 + 0.1)
inh(pip$x1, 81.4, px[5] + 1, pb[[5]]$y1 + 0.1)
bus <- 69.9
seg(px[4], pb[[4]]$y0, px[4], bus)
seg(min(cx_c[1:3]), bus, px[4], bus)
for (k in 1:3) arr(cx_c[k], bus, cx_c[k], ct[[k]]$y1)
arr(px[5], pb[[5]]$y0, px[5], ct[[4]]$y1)
out <- box("OUTCOME:  apoptosis \u2191   |   cell-cycle arrest   |   proliferation and invasion \u2193",
           (bx0 + bx1) / 2, 50.6, pal$green, pt = 9.5, face = "bold", w = bx1 - bx0)
for (k in 1:4) arr(cx_c[k], cb[[k]]$y0, cx_c[k], out$y1)

# =====================================================================
#  PANEL C : disease relevance
# =====================================================================
panel(104.5, 47, 139, 87.5, pal$peach, "C | Disease relevance")
sv <- box("Shared vulnerability:\nhyperactive PI3K/Akt", 121.75, 80.6, pal$yel, face = "bold")
bc <- box(paste("Breast cancer (MCF-7, MDA-MB-231)",
                "\u2022 p-Akt \u2193 in MDA-MB-231",
                "\u2022 MCF-7: biphasic (Akt \u2191 low, \u2193 high dose)",
                "\u2022 Akt/mTOR \u2193, PTEN \u2191 (miR-21 \u2193)",
                "\u2022 G2/M arrest; p53-dependent apoptosis",
                "\u2022 ER+ lines more sensitive than TNBC", sep = "\n"),
          121.75, 68.3, pal$pink, pt = 8.2, face = c("bold", rep("plain", 5)), align = "left", w = 32)
lk <- box(paste("B-ALL (697, REH, SupB15, RS4;11)",
                "\u2022 p-Akt (Ser473), p-FOXO1 \u2193",
                "\u2022 Viability \u2193 from 20 \u00B5M (24 h)",
                "\u2022 ROS \u2191, \u03B3H2AX \u2191 (DNA damage)",
                "\u2022 + cisplatin: apoptosis \u2191 (SupB15)", sep = "\n"),
          121.75, 54.9, pal$green, pt = 8.2, face = c("bold", rep("plain", 4)), align = "left", w = 32)
arr(121.75, sv$y0, 121.75, bc$y1); arr(121.75, bc$y0, 121.75, lk$y1)

# =====================================================================
#  PANEL D : chemoresistance
# =====================================================================
panel(1, 1, 56, 45, pal$coral, "D | Overcoming chemoresistance (P-gp, NF-κB, EMT)")
lb <- box(paste("Resistant cell",
                "• Efflux pumps ↑ (P-gp, ABCG2)",
                "• Akt/NF-κB survival axis ↑",
                "• Drug-induced EMT ↑", sep = "\n"),
          14.6, 31.2, pal$coral, pt = 8.2, face = c("bold", rep("plain", 3)), align = "left")
rb <- box(paste("With curcumin",
                "• P-gp, ABCB4 activity ↓",
                "• p65 nuclear entry, p-Akt ↓",
                "• Vimentin, Snail, Twist ↓", sep = "\n"),
          41.4, 31.2, pal$green, pt = 8.2, face = c("bold", rep("plain", 3)), align = "left")
arr(lb$x1, 31.2, rb$x0, 31.2, col = LINE, lw = 0.8)
add_text((lb$x1 + rb$x0) / 2, 33.2, "curcumin", 7.4, "bold", "#55627A")
oc <- box(paste("Drug retained ↑  →  apoptosis ↑  →  chemosensitisation",
                "Doxorubicin reversal index 17 (MCF-7), 7.25 (MCF-7Dox/R)",
                "K562/DOX: 0.5–2 µM curcumin lowered doxorubicin resistance", sep = "\n"),
          28.5, 19.2, pal$green, pt = 8.2, face = c("bold", "plain", "plain"))
arr(rb$cx, rb$y0, rb$cx, oc$y1); arr(lb$cx, lb$y0, lb$cx, oc$y1)
box(paste("Caveats",
          "HL-60 xenografts: curcumin + cytarabine synergised in vivo",
          "(gut microbiota/SQLE) but not in vitro; data are mostly preclinical", sep = "\n"),
    28.5, 7.0, pal$yel, pt = 8.2, face = c("bold", "plain", "plain"))

# =====================================================================
#  PANEL E : integration and limits
# =====================================================================
panel(57.5, 1, 139, 45, pal$blue, "E | Integrated anticancer effects and translational limits")
cr <- circle(67, 28.5, 6.4, pal$yel, 1)
add_text(67, 28.5, "Curcumin", 10, "bold")
eff <- list(list("PI3K/Akt/mTOR inhibition\n(p-Akt \u2193, PTEN \u2191)", pal$lav),
            list("Mitochondrial apoptosis\n(Bax/Bcl-2 \u2191, caspase-9/3 \u2191)", pal$coral),
            list("Cell-cycle arrest\n(G2/M)", pal$blue),
            list("Chemosensitisation\n(efflux \u2193, NF-\u03BAB \u2193)", pal$peach))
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
box(paste("Translational limits: poor solubility, rapid metabolism, low bioavailability; evidence mostly preclinical.",
          "Nanoformulations, structural analogues and piperine co-delivery are being explored.", sep = "\n"),
    98.25, 7, pal$yel, pt = 8.4, w = 79.5)

# =====================================================================
#  FOOTER
# =====================================================================
arr(2, -0.6, 7, -0.6); add_text(8, -0.6, "activation / flux", 8, hjust = 0)
inh(26, -0.6, 31, -0.6); add_text(32.5, -0.6, "inhibition by curcumin", 8, hjust = 0)
add_text(1.5, -2.6,
         "Sources: Zoi et al. 2024, Cancers 16:1554; Kuttikrishnan et al. 2019, Front Oncol 9:484 (B-ALL); Farghadani & Naidu 2022, Int J Mol Sci 23:2144; Biswas et al. 2021, APJCP 22:957;",
         7.6, "plain", "#55627A", 0)
add_text(1.5, -3.8,
         "Liu et al. 2019, Oncol Lett 19:83 (K562/DOX); Liu et al. 2022, doi:10.1007/s00280-021-04385-0 (HL-60). NF-\u03BAB/STAT3, p53 and G2/M items in panels B\u2013C follow the introduction text.",
         7.6, "plain", "#55627A", 0)
add_text(1.5, -5.0,
         "Leukaemia data are from B-ALL, CML (K562/DOX) and HL-60 models; breast PI3K/Akt effects are subtype-dependent (biphasic in MCF-7; ER+ lines more sensitive than MDA-MB-231).",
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

png_file <- file.path(out_dir, "curcumin_PI3K_Akt_schematic.png")
ragg::agg_png(png_file, width = W_IN, height = H_IN, units = "in", res = 300, background = "white")
print(p); invisible(dev.off())
pdf_file <- file.path(out_dir, "curcumin_PI3K_Akt_schematic.pdf")
ggsave(pdf_file, p, width = W_IN, height = H_IN, device = cairo_pdf)
cat("Saved:\n ", png_file, "\n ", pdf_file, "\n")