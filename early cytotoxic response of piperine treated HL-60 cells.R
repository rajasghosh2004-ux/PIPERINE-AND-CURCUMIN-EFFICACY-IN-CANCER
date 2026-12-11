## =====================================================================
##  Early cytotoxic response of piperine-treated HL-60 cells (24 h)
##  Bar chart (mean +/- error) with significance brackets vs negative control
##  Values were read off the reference image - replace `mean` and `err`
##  with your own data (err = SD or SEM, as you report it).
## =====================================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(ggplot2)

out_dir <- "C:/Users/PARTHIB/Downloads"
if (!dir.exists(out_dir)) out_dir <- getwd()

## ---- data -------------------------------------------------------------
dat <- data.frame(
  group = c("Negative control", "Positive control", "Doxorubicin (1)",
            "Piperine (1000)", "PIP + DOX (1000 + 1)",
            "PIP1 (500)",  "PIP1 + DOX (500 + 1)",
            "PIP2 (250)",  "PIP2 + DOX (250 + 1)",
            "PIP3 (125)",  "PIP3 + DOX (125 + 1)",
            "PIP4 (100)",  "PIP4 + DOX (100 + 1)",
            "PIP5 (50)",   "PIP5 + DOX (50 + 1)"),
  mean  = c(100, 48.5, 50, 44, 47.5, 45, 47.5, 41.5, 43, 48.5, 50, 48, 47.5, 46, 40.5),
  err   = c(0, 12.5, 14, 11.5, 18.5, 2.5, 5.2, 16, 16, 2.7, 3.5, 22, 17, 1.2, 15.5),
  sig   = c(NA, rep("***", 14)),            # significance vs negative control
  stringsAsFactors = FALSE
)
dat$group <- factor(dat$group, levels = dat$group)
dat$x     <- seq_len(nrow(dat))
dat$type  <- ifelse(dat$x == 1, "Negative control", "Treated groups")

## ---- significance brackets (all drawn from the negative control) ---------
br <- subset(dat, !is.na(sig))
br$y0   <- 105 + (seq_len(nrow(br)) - 1) * 5.5      # bracket height
br$tick <- 2.2                                       # length of the end ticks

## ---- colours -------------------------------------------------------------
col_ctrl <- "#C6CAD6"     # negative control (grey-lilac)
col_trt  <- "#2E7EBF"     # treated groups (blue)
edge     <- "#3A3A3A"

## ---- plot ----------------------------------------------------------------
p <- ggplot(dat, aes(x = x, y = mean)) +
  geom_hline(yintercept = 100, colour = "grey60", linetype = "dashed",
             linewidth = 0.5) +
  geom_col(aes(fill = type), width = 0.78, colour = edge, linewidth = 0.5) +
  geom_errorbar(aes(ymin = mean - err, ymax = mean + err),
                width = 0.28, linewidth = 0.55, colour = "black",
                data = subset(dat, err > 0)) +
  
  ## brackets: horizontal line + two short end ticks + stars
  geom_segment(data = br, aes(x = 1, xend = x, y = y0, yend = y0),
               linewidth = 0.5, colour = "black", inherit.aes = FALSE) +
  geom_segment(data = br, aes(x = 1, xend = 1, y = y0, yend = y0 - tick),
               linewidth = 0.5, colour = "black", inherit.aes = FALSE) +
  geom_segment(data = br, aes(x = x, xend = x, y = y0, yend = y0 - tick),
               linewidth = 0.5, colour = "black", inherit.aes = FALSE) +
  geom_text(data = br, aes(x = (1 + x) / 2, y = y0 + 0.4, label = sig),
            size = 4.2, vjust = 0, inherit.aes = FALSE) +
  
  scale_fill_manual(values = c("Negative control" = col_ctrl,
                               "Treated groups"   = col_trt),
                    breaks = c("Negative control", "Treated groups")) +
  scale_x_continuous(breaks = dat$x, labels = as.character(dat$group),
                     expand = expansion(add = 0.6)) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 185),
                     expand = c(0, 0)) +
  labs(title = "EARLY CYTOTOXIC RESPONSE OF PIPERINE-TREATED HL-60 CELLS (24 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  guides(fill = guide_legend(
    override.aes = list(colour = edge, linewidth = 0.5))) +
  
  theme_classic(base_size = 13) +
  theme(
    plot.title      = element_text(size = 16, hjust = 0.5, colour = "black",
                                   margin = margin(b = 10)),
    axis.title.x    = element_text(face = "bold", size = 13, margin = margin(t = 8)),
    axis.title.y    = element_text(face = "bold", size = 13, margin = margin(r = 8)),
    axis.text.x     = element_text(angle = 45, hjust = 1, vjust = 1, size = 10,
                                   colour = "black"),
    axis.text.y     = element_text(size = 11, colour = "black"),
    axis.line       = element_line(colour = "black", linewidth = 0.6),
    legend.position = "bottom",
    legend.title    = element_blank(),
    legend.text     = element_text(size = 12),
    legend.key.size = unit(0.55, "cm"),
    plot.margin     = margin(10, 14, 8, 10))

print(p)

ggsave(file.path(out_dir, "HL60_Piperine_24h_viability.png"), p,
       width = 12, height = 8.2, dpi = 600, bg = "white")
try(ggsave(file.path(out_dir, "HL60_Piperine_24h_viability.pdf"), p,
           width = 12, height = 8.2, device = cairo_pdf), silent = TRUE)
message("Saved to ", out_dir)