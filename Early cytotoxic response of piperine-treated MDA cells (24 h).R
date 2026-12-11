# ---- Early cytotoxic response of piperine-treated MDA-MB-231 cells (24 h, MTT) ----
# Source: MDA_cells_piperine_treated_24_hrs_obs.xlsx
# Raw viability (% of negative control) per replicate well; bars = mean, error bars = sample SD.
library(ggplot2)

out_dir <- Sys.getenv("MDA_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- list(
  "Negative control"     = c(100, 100, 100, 100, 100, 100),
  "Positive control"     = c(74.103, 81.8241, 88.6084, 93.6776, 93.019, 94.9452),
  "Tamoxifen"            = c(60.555, 72.0029, 83.245),
  "Doxorubicin (1)"      = c(82.3713, 79.1339, 80.1395),
  "Piperine (1000)"      = c(59.5008, 62.2703, 59.8804, 62.8381, 69.5906, 81.7957),
  "PIP + TAM"            = c(72.5676, 77.8874, 78.6497),
  "PIP + DOX (1000 + 1)" = c(72.8861, 77.1982, 77.6818),
  "PIP1 (500)"           = c(60.5928, 83.6942, 72.999, 74.0429, 75.6944, 76.246),
  "PIP1 + TAM"           = c(75.6937, 84.1374, 96.0057),
  "PIP1 + DOX (500 + 1)" = c(75.9438, 80.2493, 81.8997),
  "PIP2 (250)"           = c(64.7114, 69.2782, 67.7848, 77.7661, 80.117, 78.7911),
  "PIP2 + TAM"           = c(75.2371, 81.4327, 82.0078),
  "PIP2 + DOX (250 + 1)" = c(77.7847, 72.8018, 79.7077),
  "PIP3 (125)"           = c(98.0655, 67.9134),
  "PIP3 + TAM"           = c(67.6901, 96.5712),
  "PIP3 + DOX (125 + 1)" = c(94.4537, 96.8739)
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
sig <- c("ns", "***", "ns", "***", "**", "**", "***", "ns", "*", "***", "*", "*", "ns", "ns", "ns")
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
  labs(title = "EARLY CYTOTOXIC RESPONSE OF PIPERINE-TREATED MDA CELLS (24 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, size = 14),
        axis.title   = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 8.5, colour = "black"),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 11))

ggsave(file.path(out_dir, "MDA_24h_piperine_viability.png"), p,
       width = 11, height = 7.6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "MDA_24h_piperine_viability.pdf"), p,
       width = 11, height = 7.6, bg = "white")
print(round(d[, c("mean", "sd", "n")], 2))