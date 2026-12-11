## =====================================================================
##  Breast cancer: current therapies, their limitations and tamoxifen
##  (layout follows the leukaemia / doxorubicin framework figure)
##  Base R only - no extra packages needed
## =====================================================================

out_dir <- "C:/Users/PARTHIB/Downloads"
if (!dir.exists(out_dir)) out_dir <- getwd()
fig_w <- 16; fig_h <- 14          # inches

## ---- colours ----------------------------------------------------------
col_green_fill <- "#E2F0D9"; col_green_bd <- "#548235"
col_peach_fill <- "#FBE5D6"; col_peach_bd <- "#C55A11"
col_blue_fill  <- "#DEEBF7"; col_blue_bd  <- "#2E75B6"
col_dash       <- "#1F3864"
col_cloud_fill <- "#F3F8FD"; col_cloud_bd <- "#1F4E79"
col_text       <- "#1A1A1A"
col_O <- "#C00000"; col_N <- "#0070C0"; col_call <- "#7030A0"

## ---- text content -----------------------------------------------------
top_titles <- c("HORMONE (ENDOCRINE) THERAPY", "CHEMOTHERAPY",
                "TARGETED THERAPY", "SURGERY + RADIOTHERAPY")

top_items <- list(
  c("For ER+/PR+ tumours, ~70% of all breast cancers",
    "SERMs (tamoxifen), SERDs (fulvestrant) and aromatase inhibitors (letrozole, anastrozole, exemestane)"),
  c("Backbone for triple-negative (TNBC); also HER2+ and high-risk HR+ disease",
    "Anthracyclines (doxorubicin, epirubicin), cyclophosphamide and taxanes (paclitaxel, docetaxel)"),
  c("HER2+ (15\u201320%): trastuzumab, pertuzumab, T-DM1, trastuzumab deruxtecan",
    "HR+: CDK4/6 inhibitors (palbociclib, ribociclib, abemaciclib); BRCA1/2: PARP inhibitors (olaparib)"),
  c("Breast-conserving surgery or mastectomy with sentinel node biopsy / axillary dissection",
    "Whole-breast RT after breast-conserving surgery roughly halves 10-year recurrence")
)

lim_items <- list(
  c("De novo or acquired endocrine resistance (ESR1 mutations, PI3K/AKT/mTOR activation)",
    "AIs: arthralgia, bone loss; SERMs: endometrial cancer, thromboembolism"),
  c("Myelosuppression and dose-dependent anthracycline cardiotoxicity",
    "Chemoresistance via ABC efflux pumps (P-gp, BCRP) and cancer stem cells"),
  c("Anti-HER2 resistance (p95HER2, PIK3CA mutation/PTEN loss); cardiac dysfunction",
    "No ER/PR/HER2 target in TNBC \u2192 limited targeted options"),
  c("Cannot treat micrometastases \u2192 recurrence and distant metastasis",
    "Arm lymphoedema in ~1 in 5 survivors; RT-related cardiac and lung toxicity")
)

mech_steps <- c(
  "Tamoxifen (oral prodrug)",
  "Active metabolites: 4-hydroxytamoxifen and endoxifen (~30\u2013100\u00d7 more potent)",
  "Competitive binding to the ER\u03b1 ligand-binding domain, displacing 17\u03b2-oestradiol",
  "Basic side chain repositions helix 12 \u2192 co-repressors (NCoR/SMRT) recruited instead of co-activators (SRC-1/AIB1)",
  "ER\u2013ERE gene transcription blocked: \u2193 cyclin D1, c-Myc, PR",
  "G0/G1 cell-cycle arrest \u2192 cytostatic inhibition of tumour proliferation")
mech_fill <- c("#FFFFFF", "#FFF2CC", "#FFFFFF", "#FFFFFF", "#FFFFFF", "#E2F0D9")
mech_note <- "Tissue-selective (SERM): antagonist in breast; partial agonist in endometrium, bone and liver"

tam_dr <- list(
  list(h = "Endometrial cancer",
       b = "Partial ER agonism in the uterus: ~2.5-fold higher risk in NSABP P-1 (~4-fold in women \u226550 y)"),
  list(h = "Thromboembolism",
       b = "Pulmonary embolism ~3-fold higher; deep-vein thrombosis and stroke also increased"),
  list(h = "Variable response",
       b = "CYP2D6 poor metabolisers and CYP2D6-inhibiting SSRIs (paroxetine, fluoxetine) lower endoxifen levels"),
  list(h = "Resistance",
       b = "De novo or acquired: ER loss, HER2/EGFR\u2013MAPK and PI3K/AKT crosstalk phosphorylating ER, AIB1 over-expression \u2192 tamoxifen may act as an agonist"),
  list(h = "Incomplete protection",
       b = "5 years of adjuvant therapy lowers ER+ recurrence by ~39% and breast cancer mortality by ~one-third; many still relapse"),
  list(h = "Other adverse effects",
       b = "Hot flushes, vaginal discharge, cataracts"))

cloud_items <- c(
  "Low toxicity to normal breast cells",
  "Multi-target: block Wnt/\u03b2-catenin and cancer stem-cell self-renewal",
  "Piperine boosts curcumin bioavailability (P-gp/CYP3A4 inhibition)")
cloud_names <- "Piperine \u2022 Curcumin"

## =====================================================================
draw_figure <- function(ymax = 100, hg = 22.8, hp = 17.3, measure = FALSE) {
  op <- par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", family = "sans")
  on.exit(par(op))
  plot.new()
  plot.window(xlim = c(0, 100), ylim = c(0, ymax))
  pin <- par("pin")
  ASP <- (pin[1] / 100) / (pin[2] / ymax)   # y-units equal to one x-unit physically
  
  ## ---------- helpers ----------
  rrect <- function(x0, y0, x1, y1, r = 1.2, col = NA, border = "black",
                    lwd = 1.5, lty = 1) {
    rx <- min(r, (x1 - x0) / 2); ry <- min(r * ASP, (y1 - y0) / 2)
    t <- seq(0, pi / 2, length.out = 15)
    xs <- c(x1 - rx + rx * cos(t), x0 + rx + rx * cos(t + pi / 2),
            x0 + rx + rx * cos(t + pi), x1 - rx + rx * cos(t + 3 * pi / 2))
    ys <- c(y1 - ry + ry * sin(t), y1 - ry + ry * sin(t + pi / 2),
            y0 + ry + ry * sin(t + pi), y0 + ry + ry * sin(t + 3 * pi / 2))
    polygon(xs, ys, col = col, border = border, lwd = lwd, lty = lty)
  }
  oval <- function(xc, yc, rx, ry = rx * ASP, ...) {
    t <- seq(0, 2 * pi, length.out = 120)
    polygon(xc + rx * cos(t), yc + ry * sin(t), ...)
  }
  arrow_fill <- function(x0, y0, x1, y1, col = "black", lwd = 3,
                         hl = 1.3, hw = 0.75) {
    dx <- x1 - x0; dy <- (y1 - y0) / ASP
    L <- sqrt(dx^2 + dy^2); ux <- dx / L; uy <- dy / L
    bx <- x1 - hl * ux; by <- y1 - hl * uy * ASP
    segments(x0, y0, bx, by, col = col, lwd = lwd, lend = 1)
    px <- -uy; py <- ux
    polygon(c(x1, bx + hw * px, bx - hw * px),
            c(y1, by + hw * py * ASP, by - hw * py * ASP),
            col = col, border = col)
  }
  wrap <- function(txt, width, cex, font = 1) {
    words <- strsplit(txt, " ", fixed = TRUE)[[1]]
    lines <- character(0); cur <- ""
    for (w in words) {
      test <- if (nchar(cur) == 0) w else paste(cur, w)
      if (nchar(cur) > 0 && strwidth(test, cex = cex, font = font) > width) {
        lines <- c(lines, cur); cur <- w
      } else cur <- test
    }
    c(lines, cur)
  }
  lh <- function(cex) strheight("Ag", cex = cex) * 1.55
  
  draw_title <- function(title, xc, width, ytop, cex, draw = TRUE,
                         col = col_text) {
    if (is.null(title) || !nzchar(title)) return(ytop + 0.35 * lh(cex))
    tl <- wrap(title, width, cex, font = 2); y <- ytop; h <- lh(cex)
    for (l in tl) {
      if (draw) text(xc, y, l, adj = c(0.5, 1), cex = cex, font = 2, col = col)
      y <- y - h
    }
    y
  }
  
  draw_items <- function(items, x0, x1, ytop, cex, draw = TRUE,
                         col = col_text, gap = 0.45, bullet = "\u2022") {
    chk <- identical(bullet, "check")
    ind <- if (chk) strwidth("MM", cex = cex) else strwidth("\u2022 ", cex = cex)
    y <- ytop; h <- lh(cex)
    put_bullet <- function(yy, cx = cex, fnt = 1) {
      if (!draw) return(invisible())
      if (chk) {
        w <- ind * 0.75
        lines(c(x0, x0 + 0.35 * w, x0 + w),
              c(yy - 0.50 * h, yy - 0.80 * h, yy - 0.05 * h),
              lwd = 2.4, col = "#2E7D32")
      } else text(x0, yy, "\u2022", adj = c(0, 1), cex = cx, col = col, font = fnt)
    }
    for (it in items) {
      if (is.list(it)) {
        hd <- wrap(it$h, x1 - x0 - ind, cex * 1.05, font = 2)
        for (i in seq_along(hd)) {
          if (i == 1) put_bullet(y, cex * 1.05, 2)
          if (draw) text(x0 + ind, y, hd[i], adj = c(0, 1), cex = cex * 1.05,
                         font = 2, col = col)
          y <- y - h * 1.05
        }
        bl <- wrap(it$b, x1 - x0 - ind, cex)
        for (i in seq_along(bl)) {
          if (draw) text(x0 + ind, y, bl[i], adj = c(0, 1), cex = cex, col = col)
          y <- y - h
        }
      } else {
        bl <- wrap(it, x1 - x0 - ind, cex)
        for (i in seq_along(bl)) {
          if (i == 1) put_bullet(y)
          if (draw) text(x0 + ind, y, bl[i], adj = c(0, 1), cex = cex, col = col)
          y <- y - h
        }
      }
      y <- y - gap * h
    }
    y
  }
  
  ## box + title + bullets, shrinking text until it fits
  panel <- function(x0, y0, x1, y1, title, items, fill, border,
                    title_cex = 1.05, cex = 0.82, pad = 0.9, valign = "top",
                    lwd = 1.8, r = 1.2, min_cex = 0.45) {
    rrect(x0, y0, x1, y1, r = r, col = fill, border = border, lwd = lwd)
    padx <- pad; pady <- pad * ASP
    repeat {
      yt <- draw_title(title, (x0 + x1) / 2, x1 - x0 - 2 * padx, y1 - pady,
                       title_cex, draw = FALSE)
      yb <- draw_items(items, x0 + padx, x1 - padx, yt - 0.35 * lh(cex),
                       cex, draw = FALSE)
      if (yb >= y0 + pady * 0.4 || cex <= min_cex) break
      cex <- cex * 0.96; title_cex <- title_cex * 0.98
    }
    slack <- (yb + 0.45 * lh(cex)) - (y0 + pady)
    shift <- if (valign == "center" && slack > 0) slack / 2 else 0
    yt <- draw_title(title, (x0 + x1) / 2, x1 - x0 - 2 * padx,
                     y1 - pady - shift, title_cex)
    draw_items(items, x0 + padx, x1 - padx, yt - 0.35 * lh(cex), cex)
    invisible(cex)
  }
  
  ## ================= 1. treatment boxes =================
  bx0 <- 1 + (0:3) * 24.83; bx1 <- bx0 + 23.5; bxc <- (bx0 + bx1) / 2
  pad <- 0.9; pady <- pad * ASP
  need <- function(title, items, tcex, cex) {
    yt <- draw_title(title, 50, 23.5 - 2 * pad, -pady, tcex, draw = FALSE)
    yb <- draw_items(items, 0, 23.5 - 2 * pad, yt - 0.35 * lh(cex), cex, draw = FALSE)
    -(yb + 0.45 * lh(cex)) + pady + 0.4
  }
  if (measure) {
    return(list(hg = max(sapply(1:4, function(i) need(top_titles[i], top_items[[i]], 1.08, 0.86))),
                hp = max(sapply(1:4, function(i) need("", lim_items[[i]], 1, 0.84)))))
  }
  lim_y0 <- 55.0; lim_y1 <- lim_y0 + hp
  top_y0 <- lim_y1 + 4.2; top_y1 <- top_y0 + hg
  
  for (i in 1:4) {
    panel(bx0[i], top_y0, bx1[i], top_y1, top_titles[i], top_items[[i]],
          col_green_fill, col_green_bd, title_cex = 1.08, cex = 0.86)
    arrow_fill(bxc[i], top_y0 - 0.1, bxc[i], lim_y1 + 0.15, lwd = 3.5,
               hl = 1.2, hw = 0.7)
    panel(bx0[i], lim_y0, bx1[i], lim_y1, "", lim_items[[i]],
          col_peach_fill, col_peach_bd, cex = 0.84, valign = "center")
  }
  
  ## ================= 2. dashed tamoxifen frame =================
  dx0 <- 1; dx1 <- bx1[3]; dy0 <- 1.2; dy1 <- 49.5
  arrow_fill(bxc[1], lim_y0 - 0.1, bxc[1], dy1 + 0.1, lwd = 3.5,
             hl = 1.2, hw = 0.7)
  rrect(dx0, dy0, dx1, dy1, r = 0.5, col = NA, border = col_dash,
        lwd = 2.2, lty = 2)
  
  t1 <- "Endocrine Drug: Tamoxifen "
  t2 <- "(non-steroidal triphenylethylene SERM; oral prodrug)"
  w1 <- strwidth(t1, cex = 1.12, font = 2); w2 <- strwidth(t2, cex = 1.0)
  xs <- (dx0 + dx1) / 2 - (w1 + w2) / 2
  text(xs, 48.4, t1, adj = c(0, 1), cex = 1.12, font = 2)
  text(xs + w1, 48.3, t2, adj = c(0, 1), cex = 1.0, font = 3)
  
  py0 <- 2.2; py1 <- 45.3
  
  ## ---------- 2a. structure panel ----------
  sx0 <- 2; sx1 <- 25.5; sxc <- (sx0 + sx1) / 2
  rrect(sx0, py0, sx1, py1, col = col_blue_fill, border = col_blue_bd, lwd = 1.8)
  text(sxc, 44.4, "Structure", font = 2, cex = 1.05, adj = c(0.5, 1))
  text(sxc, 41.4, expression(bold("Chemical formula:") ~ bold(C[26] * H[29] * NO)),
       cex = 0.88)
  text(sxc, 39.4, "(Z)-isomer  |  MW 371.5 g/mol", cex = 0.76)
  
  s  <- 2.1; ox <- 15.85; oy <- 22.7
  MX <- function(x) ox + s * x
  MY <- function(y) oy + s * ASP * y
  bond <- function(a, b, lwd = 2.3, col = "black")
    segments(MX(a[1]), MY(a[2]), MX(b[1]), MY(b[2]), lwd = lwd, col = col, lend = 1)
  inner <- function(a, b, ctr, f = 0.72, trim = 0.16) {
    a2 <- ctr + f * (a - ctr); b2 <- ctr + f * (b - ctr); d <- b2 - a2
    bond(a2 + trim * d, b2 - trim * d, lwd = 1.9)
  }
  ring_draw <- function(ctr, start) {
    th <- (start + 60 * (0:5)) * pi / 180
    P <- cbind(ctr[1] + cos(th), ctr[2] + sin(th))
    for (k in 1:6) bond(P[k, ], P[if (k == 6) 1 else k + 1, ])
    for (k in c(2, 4, 6)) inner(P[k, ], P[if (k == 6) 1 else k + 1, ], ctr)
    P
  }
  r3 <- sqrt(3)
  C1 <- c(0, 0); C2 <- c(1, 0)
  cA <- c(-1,  r3); cB <- c(-1, -r3); cC <- c(2, r3)
  
  ## side-chain highlight (drawn first, under the bonds)
  oval(MX(-3.5), MY(2.6), rx = 2.19 * s, ry = 1.25 * s * ASP,
       col = "#EFE3F7", border = col_call, lwd = 1.6, lty = 2)
  ## C=C highlight
  oval(MX(0.5), MY(0), rx = 1.6, ry = 1.15 * ASP, col = "#FFF2CC",
       border = "#BF9000", lwd = 1.4, lty = 2)
  
  PA <- ring_draw(cA, -60)   # ring A: carries the side chain (para)
  PB <- ring_draw(cB,  60)   # ring B: C-4 hydroxylation site
  PC <- ring_draw(cC, 240)   # ring C
  bond(C1, PA[1, ]); bond(C1, PB[1, ]); bond(C2, PC[1, ])
  bond(C1, C2); bond(C1 + c(0.15, -0.17), C2 + c(-0.15, -0.17))   # C=C
  E1 <- c(1.5, -r3 / 2); E2 <- c(2.5, -r3 / 2)
  bond(C2, E1); bond(E1, E2)                                      # ethyl
  O  <- PA[4, ] + c(-0.5, r3 / 2)
  Ca <- O + c(-1, 0); Cb <- Ca + c(-0.5, -r3 / 2); N <- Cb + c(-1, 0)
  M1 <- N + c(-0.5, r3 / 2); M2 <- N + c(-0.5, -r3 / 2)
  bond(PA[4, ], O); bond(O, Ca); bond(Ca, Cb); bond(Cb, N)
  bond(N, M1); bond(N, M2)
  for (at in list(list(O, "O", col_O), list(N, "N", col_N))) {
    oval(MX(at[[1]][1]), MY(at[[1]][2]), rx = 0.55, col = "#EFE3F7", border = NA)
    text(MX(at[[1]][1]), MY(at[[1]][2]), at[[2]], col = at[[3]], font = 2, cex = 1.0)
  }
  for (rg in list(list(cA, "A"), list(cB, "B"), list(cC, "C")))
    text(MX(rg[[1]][1]), MY(rg[[1]][2]), rg[[2]], font = 3, col = "grey45", cex = 0.7)
  points(MX(PB[4, 1]), MY(PB[4, 2]), pch = 21, bg = "#FFC000", col = "#7F6000", cex = 1.3)
  
  ## labels of the main chemical components
  text(sxc, 37.6, "Basic side chain (dimethylaminoethoxy)",
       font = 2, col = col_call, cex = 0.72, adj = c(0.5, 1))
  text(sxc, 35.6, expression(-O * CH[2] * CH[2] * N(CH[3])[2] ~ "\u2192 ER antagonism"),
       col = col_call, cex = 0.7)
  segments(sxc - 3, 34.6, MX(-3.2), MY(2.6) + 1.25 * s * ASP, col = col_call, lwd = 1.3)
  
  text(2.7, MY(M2[2]) - 1.45, "N-demethylation", adj = c(0, 1), cex = 0.6, col = col_N)
  text(2.7, MY(M2[2]) - 2.35, "(CYP3A4/5)", adj = c(0, 1), cex = 0.6, col = col_N)
  
  c4 <- wrap("C-4: CYP2D6 4-hydroxylation \u2192 4-OH-tamoxifen / endoxifen", 8.2, 0.6)
  for (i in seq_along(c4))
    text(2.7, MY(PB[4, 2]) + 1.2 - (i - 1) * lh(0.6), c4[i], adj = c(0, 1),
         cex = 0.6, col = "#7F6000")
  segments(10.9, MY(PB[4, 2]) + 0.4, MX(PB[4, 1]) - 0.35, MY(PB[4, 2]),
           col = "#7F6000", lwd = 1.2)
  
  text(MX(E2[1]) - 0.3, MY(E2[2]) - 1.0, "Ethyl group", cex = 0.62, adj = c(0.5, 1))
  
  segments(MX(0.5), MY(0) - 1.15 * ASP, MX(0.5), 12.4, col = "#BF9000", lwd = 1.3)
  yy <- draw_items(list(list(h = "Triphenylethylene core",
                             b = "Z-configured C=C carrying three phenyl rings (A, B, C): hydrophobic anchoring in the ER ligand-binding pocket")),
                   3.0, sx1 - 1.0, 12.2, 0.66, bullet = "\u2022")
  iup <- wrap("IUPAC: (Z)-2-[4-(1,2-diphenylbut-1-en-1-yl)phenoxy]-N,N-dimethylethanamine",
              sx1 - sx0 - 2, 0.58)
  for (i in seq_along(iup))
    text(sxc, yy - 0.2 - (i - 1) * lh(0.58), iup[i], adj = c(0.5, 1),
         cex = 0.58, font = 3, col = "grey30")
  
  ## ---------- 2b. mechanism panel ----------
  mx0 <- 26.5; mx1 <- 49.8; mxc <- (mx0 + mx1) / 2
  rrect(mx0, py0, mx1, py1, col = col_blue_fill, border = col_blue_bd, lwd = 1.8)
  text(mxc, 44.4, "Mechanism of Action", font = 2, cex = 1.05, adj = c(0.5, 1))
  kx0 <- mx0 + 1.1; kx1 <- mx1 - 1.1; tw <- kx1 - kx0 - 1.2
  gaps <- c(3.6, 2.2, 2.2, 2.2, 2.2)
  ytop0 <- 41.8; ybot <- 3.0; cexm <- 0.76
  repeat {
    h  <- lh(cexm)
    hs <- sapply(mech_steps, function(z) length(wrap(z, tw, cexm)) * h + 1.0)
    hn <- length(wrap(mech_note, tw, cexm * 0.92)) * lh(cexm * 0.92) + 1.0
    tot <- sum(hs) + sum(gaps) + 1.0 + hn
    if (tot <= ytop0 - ybot || cexm < 0.5) break
    cexm <- cexm * 0.96
  }
  extra <- max(0, (ytop0 - ybot) - tot) / (length(gaps) + 1)
  y <- ytop0
  for (i in seq_along(mech_steps)) {
    rrect(kx0, y - hs[i], kx1, y, r = 0.6, col = mech_fill[i],
          border = col_blue_bd, lwd = 1.3)
    ln <- wrap(mech_steps[i], tw, cexm)
    for (j in seq_along(ln))
      text(mxc, y - 0.5 - (j - 1) * h, ln[j], adj = c(0.5, 1), cex = cexm,
           font = if (i %in% c(1, 6)) 2 else 1)
    y <- y - hs[i]
    if (i < length(mech_steps)) {
      g <- gaps[i] + extra
      arrow_fill(mxc, y - 0.15, mxc, y - g + 0.15, lwd = 2.2, hl = 0.8, hw = 0.5)
      if (i == 1) {
        text(mxc + 0.9, y - g / 2 + 0.55, "CYP2D6 (major)", adj = c(0, 0.5),
             cex = cexm * 0.85, font = 3, col = "#7F6000")
        text(mxc + 0.9, y - g / 2 - 0.55, "CYP3A4/5, liver", adj = c(0, 0.5),
             cex = cexm * 0.85, font = 3, col = "#7F6000")
      }
      y <- y - g
    }
  }
  y <- y - 1.0 - extra
  rrect(kx0, y - hn, kx1, y, r = 0.6, col = "#FFFFFF", border = "grey40",
        lwd = 1.1, lty = 2)
  nl <- wrap(mech_note, tw, cexm * 0.92)
  for (j in seq_along(nl))
    text(mxc, y - 0.5 - (j - 1) * lh(cexm * 0.92), nl[j], adj = c(0.5, 1),
         cex = cexm * 0.92, font = 3)
  
  ## ---------- 2c. tamoxifen drawbacks ----------
  panel(50.8, py0, dx1 - 1, py1, "Drawbacks", tam_dr, col_blue_fill,
        col_blue_bd, title_cex = 1.05, cex = 0.8)
  
  ## ================= 3. cloud: need for safer alternatives =================
  ccx <- 87.3; ccy <- 24; crx <- 9.0; cry <- 13; br <- 3.2
  shapes <- list(c(ccx, ccy, crx, cry))
  for (a in seq(0, 330, 30) * pi / 180)
    shapes[[length(shapes) + 1]] <- c(ccx + crx * cos(a), ccy + cry * sin(a),
                                      br, br * ASP)
  bub <- list(c(78.2, 6.4, 1.3), c(76.7, 4.1, 0.85), c(75.8, 2.5, 0.5))
  for (b in bub) oval(b[1], b[2], b[3], col = col_cloud_fill,
                      border = col_cloud_bd, lwd = 2.5)
  for (sh in shapes) oval(sh[1], sh[2], sh[3], sh[4], col = NA,
                          border = col_cloud_bd, lwd = 5)
  for (sh in shapes) oval(sh[1], sh[2], sh[3], sh[4], col = col_cloud_fill,
                          border = NA)
  
  ## curved arrow from tamoxifen frame to the cloud
  tt <- seq(0, 1, length.out = 80)
  P0 <- c(66, dy1); P1 <- c(84, 56); P2 <- c(ccx, ccy + cry + br * ASP + 0.7)
  bxq <- (1 - tt)^2 * P0[1] + 2 * tt * (1 - tt) * P1[1] + tt^2 * P2[1]
  byq <- (1 - tt)^2 * P0[2] + 2 * tt * (1 - tt) * P1[2] + tt^2 * P2[2]
  lines(bxq[1:74], byq[1:74], lwd = 7, col = col_cloud_bd)
  arrow_fill(bxq[72], byq[72], bxq[80], byq[80], col = col_cloud_bd, lwd = 7,
             hl = 2.0, hw = 1.4)
  
  cx0 <- ccx - 7.0; cx1 <- ccx + 7.0; cyt <- 33.6; cyb <- 14.3
  ccex <- 0.9; tcex <- 1.15
  repeat {
    yt <- draw_title("Need for safer alternatives", ccx, cx1 - cx0, cyt, tcex, draw = FALSE)
    yb <- draw_items(as.list(cloud_items), cx0, cx1, yt - 0.4 * lh(ccex), ccex,
                     draw = FALSE, bullet = "check")
    yb <- draw_title(cloud_names,
                     ccx, cx1 - cx0, yb - 0.2, ccex * 1.02, draw = FALSE)
    if (yb >= cyb || ccex < 0.5) break
    ccex <- ccex * 0.96; tcex <- tcex * 0.98
  }
  yt <- draw_title("Need for safer alternatives", ccx, cx1 - cx0, cyt, tcex)
  yb <- draw_items(as.list(cloud_items), cx0, cx1, yt - 0.4 * lh(ccex), ccex,
                   bullet = "check")
  draw_title(cloud_names,
             ccx, cx1 - cx0, yb - 0.2, ccex * 1.02, col = "#385723")
}

## ---- save ---------------------------------------------------------------
png_type <- if (capabilities("cairo")) "cairo" else
  if (.Platform$OS.type == "windows") "windows" else "Xlib"
## measure the text so the boxes fit it, then size the canvas
tmp <- tempfile(fileext = ".png")
png(tmp, width = fig_w, height = fig_h, units = "in", res = 100, type = png_type)
m <- draw_figure(measure = TRUE)
dev.off(); unlink(tmp)
ymax  <- 55 + m$hp + 4.2 + m$hg + 0.8
fig_h <- fig_h * ymax / 100          # keeps the same scale per unit

png_file <- file.path(out_dir, "Breast_cancer_tamoxifen_figure.png")
png(png_file, width = fig_w, height = fig_h, units = "in", res = 400,
    bg = "white", type = png_type)
draw_figure(ymax, m$hg, m$hp)
dev.off()

pdf_file <- file.path(out_dir, "Breast_cancer_tamoxifen_figure.pdf")
ok <- tryCatch({
  cairo_pdf(pdf_file, width = fig_w, height = fig_h)
  draw_figure(ymax, m$hg, m$hp); dev.off(); TRUE
}, error = function(e) { try(dev.off(), silent = TRUE); FALSE })

message("Saved: ", png_file, if (ok) paste0("\nSaved: ", pdf_file) else "")