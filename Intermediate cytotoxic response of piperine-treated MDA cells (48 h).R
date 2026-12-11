# ---- Intermediate cytotoxic response of piperine-treated MDA-MB-231 cells (48 h, MTT) ----
# Source: MDA_cells_48_hrs_obs_02102026.xlsx
# Raw viability (% of negative control) per replicate well; bars = mean, error bars = sample SD.
library(ggplot2)

out_dir <- Sys.getenv("MDA_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- list(
  "Negative control"      = c(100, 100, 100, 100, 100, 100),
  "Positive control"      = c(34.0802, 37.6565, 40.841, 34.5649, 35.6262, 35.6025),
  "Tamoxifen (15)"        = c(37.3444, 40.4293, 42.4976),
  "Doxorubicin (1)"       = c(46.2849, 45.8144, 44.9471),
  "Piperine (1000)"       = c(60.3873, 42.2481, 42.625, 27.5657, 31.2135, 30.0423),
  "PIP + TAM (1000 + 15)" = c(38.2296, 43.4109, 44.2816),
  "PIP + DOX (1000 + 1)"  = c(28.4483, 32.4248, 30.7188),
  "PIP1 (500)"            = c(37.7593, 40.5188, 42.7525, 28.1199, 30.7376, 30.3171),
  "PIP1 + TAM (500 + 15)" = c(39.3361, 43.0829, 46.5435),
  "PIP1 + DOX (500 + 1)"  = c(31.1782, 31.8192, 55.1797),
  "PIP2 (250)"            = c(37.787, 41.4729, 45.0781, 27.1757, 31.9273, 30.1057),
  "PIP2 + TAM (250 + 15)" = c(37.0124, 42.0692, 48.9965),
  "PIP2 + DOX (250 + 1)"  = c(39.1701, 61.449, 53.2335),
  "PIP3 (125)"            = c(53.9696, 44.9016),
  "PIP3 + TAM (125 + 15)" = c(48.9009, 34.6264),
  "PIP3 + DOX (125 + 1)"  = c(37.2485, 35.2854)
)

d <- data.frame(
  group = factor(names(raw), levels = names(raw)),
  mean  = sapply(raw, mean),
  sd    = sapply(raw, sd),
  n     = lengths(raw)
)
d$sd[is.na(d$sd)] <- 0
d$type <- ifelse(d$group == "Negative control", "Negative control", "Treated groups")

# significance brackets: every group vs negative control.
# Labels are as in the original figure (one per treated group, in plot order; the p-values in the Excel sheet were NOT used);
# edit them here if you change the statistics.
sig <- rep("***", 15)
nb <- nrow(d) - 1
br <- data.frame(xend = 2:nrow(d), y = 104 + (seq_len(nb) - 1) * 5.2, lab = sig)
tick <- 2

p <- ggplot(d, aes(group, mean, fill = type)) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey65", linewidth = 0.4) +
  geom_col(width = 0.75, colour = "grey25", linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.25, linewidth = 0.5,
                data = subset(d, sd > 0)) +
  geom_segment(data = br, aes(x = 1, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = br, aes(x = 1, xend = 1, y = y - tick, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = br, aes(x = xend, xend = xend, y = y - tick, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = br, aes(x = (1 + xend) / 2, y = y + ifelse(lab == "ns", 2.4, 1.6), label = lab),
            inherit.aes = FALSE, size = 3.8, fontface = "bold") +
  scale_fill_manual(values = c("Negative control" = "#C4C8D4", "Treated groups" = "#2E7EBB"),
                    name = NULL) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, max(br$y) + 6),
                     expand = c(0, 0)) +
  labs(title = "INTERMEDIATE CYTOTOXIC RESPONSE OF PIPERINE-TREATED MDA CELLS (48 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, size = 14),
        axis.title   = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 8.5, colour = "black"),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 11))

ggsave(file.path(out_dir, "MDA_48h_piperine_viability.png"), p,
       width = 11, height = 7.6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "MDA_48h_piperine_viability.pdf"), p,
       width = 11, height = 7.6, bg = "white")
print(round(d[, c("mean", "sd", "n")], 2))