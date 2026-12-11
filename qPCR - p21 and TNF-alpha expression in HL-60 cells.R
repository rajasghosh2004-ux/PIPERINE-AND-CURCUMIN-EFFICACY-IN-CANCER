# ---- qPCR: p21 and TNF-alpha expression in HL-60 cells (reference gene: GAPDH) ----
# Source: qPCR_data_analysis.xlsx (raw Ct values below)
# For each experiment k (replicate 1-3):  dCt_k = Ct(target)_k - Ct(GAPDH)_k
# ddCt_k = dCt_k - mean dCt of the negative control;  log2 fold change_k = -ddCt_k
# Bars = mean of the three experiments, error bars = sample SD, symbols = individual experiments.
library(ggplot2)

out_dir <- Sys.getenv("QPCR_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

samples <- c("NC", "PC", "DOX", "PIP", "PIP+DOX")
xlab    <- c("Negative\ncontrol", "Positive\ncontrol", "Doxorubicin\n(1 \u00b5M)",
             "Piperine\n(1000 \u00b5M)", "Pip + Dox")

# Ct values, rows = samples, columns = experiments 1-3
gapdh <- rbind(NC = c(34.08, 31.16, 33.54), PC = c(23.15, 27.51, 30.33),
               DOX = c(29.07, 30.27, 33.50), PIP = c(24.42, 29.61, 31.65),
               `PIP+DOX` = c(25.68, 29.09, 35.93))
ct <- list(
  p21  = rbind(NC = c(29.81, 33.29, 26.96), PC = c(29.44, 31.61, 28.57),
               DOX = c(29.77, 31.21, 29.46), PIP = c(28.37, 25.76, 28.26),
               `PIP+DOX` = c(29.82, 32.88, 28.57)),
  TNF  = rbind(NC = c(28.57, 25.67, 29.62), PC = c(28.66, 24.19, 29.54),
               DOX = c(28.24, 24.71, 28.67), PIP = c(28.39, 23.86, 29.26),
               `PIP+DOX` = c(28.00, 22.92, 28.39))
)

make_data <- function(target) {
  dct   <- ct[[target]] - gapdh
  ddct  <- dct - mean(dct["NC", ])
  lfc   <- -ddct
  pts <- data.frame(
    group = factor(rep(samples, times = 3), levels = samples),
    exp   = factor(rep(paste("Experiment", 1:3), each = length(samples))),
    lfc   = as.vector(lfc))
  bars <- data.frame(
    group = factor(samples, levels = samples),
    mean  = rowMeans(lfc), sd = apply(lfc, 1, sd))
  list(pts = pts, bars = bars)
}

use_ragg <- requireNamespace("ragg", quietly = TRUE)   # ragg draws the unicode minus / subscript 2 correctly
minus <- function(x) if (use_ragg) sub("-", "\u2212", x, fixed = TRUE) else x
ylab_txt <- if (use_ragg) "log\u2082 fold change (vs negative control)" else "log2 fold change (vs negative control)"
png_dev  <- if (use_ragg) ragg::agg_png else "png"

plot_gene <- function(target, title, ylim, breaks, fmt, file_stub) {
  d <- make_data(target)
  pts <- d$pts; bars <- d$bars
  pts$xpos  <- as.numeric(pts$group) + c(Experiment1 = -0.2, Experiment2 = 0, Experiment3 = 0.2)[gsub(" ", "", pts$exp)]
  bars$xpos <- as.numeric(bars$group)
  
  p <- ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.5) +
    geom_col(data = bars, aes(xpos, mean), fill = "#3A7791", width = 0.7) +
    geom_errorbar(data = bars, aes(xpos, ymin = mean - sd, ymax = mean + sd),
                  width = 0.12, linewidth = 0.7) +
    geom_point(data = pts, aes(xpos, lfc, shape = exp), fill = "white", colour = "black",
               size = 3, stroke = 0.8) +
    scale_shape_manual(values = c("Experiment 1" = 21, "Experiment 2" = 22, "Experiment 3" = 24),
                       name = NULL) +
    scale_x_continuous(breaks = 1:5, labels = xlab, limits = c(0.5, 5.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = breaks, labels = function(x) minus(sprintf(fmt, x)),
                       limits = ylim, expand = c(0, 0)) +
    labs(title = title, x = NULL, y = ylab_txt) +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5, size = 11.5),
          axis.text  = element_text(colour = "black"),
          axis.text.x = element_text(lineheight = 0.95),
          legend.position = "bottom", legend.text = element_text(size = 12),
          legend.key.spacing.x = grid::unit(14, "pt"))
  
  ggsave(file.path(out_dir, paste0(file_stub, ".png")), p, device = png_dev, width = 7, height = 6.2, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0(file_stub, ".pdf")), p, device = cairo_pdf, width = 7, height = 6.2, bg = "white")
  print(round(cbind(bars[, c("mean", "sd")], matrix(pts$lfc, nrow = 5, dimnames = list(NULL, paste("exp", 1:3)))), 2))
  invisible(p)
}

plot_gene("p21", "CHANGE IN p21 GENE EXPRESSION VS PIPERINE TREATMENT",
          ylim = c(-11, 11), breaks = seq(-10, 10, 2.5), fmt = "%.1f", "HL60_qPCR_p21_log2FC")
plot_gene("TNF", "CHANGE IN TNF-\u03b1 GENE EXPRESSION VS PIPERINE TREATMENT",
          ylim = c(-11.5, 11.5), breaks = seq(-10, 10, 5), fmt = "%.0f", "HL60_qPCR_TNFa_log2FC")