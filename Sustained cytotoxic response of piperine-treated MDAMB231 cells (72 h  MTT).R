# ---- Sustained cytotoxic response of piperine-treated MDA-MB-231 cells (72 h, MTT) ----
# (PIP4 groups present in the sheet are not in the figure and are left out)
# Source: MDA_CELLS_PIPERINE_TREATED_72_HRS_05102026.xlsx
# Raw viability (% of negative control) per replicate well; bars = mean, error bars = sample SD.
library(ggplot2)

out_dir <- Sys.getenv("MDA_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- list(
  "Negative control"      = c(100, 100, 100, 100, 100, 100),
  "Positive control (15)" = c(30.4569, 44.1809, 36.5932, 23.7082, 22.6663, 53.3676),
  "Tamoxifen (15)"        = c(7.8476, 11.0555, 9.59317),
  "Doxorubicin (1)"       = c(13.2631, 8.19556, 11.2776),
  "Piperine (1000)"       = c(7.28747, 10.3578, 9.62904, 8.10125, 7.14718, 8.58955),
  "PIP + TAM (1000 + 15)" = c(7.49169, 13.6162, 9.95193),
  "PIP + DOX (1000 + 1)"  = c(6.86594, 25.7712, 8.20296),
  "PIP1 (500)"            = c(7.12994, 10.563, 11.3367, 6.92108, 6.42641, 8.39021),
  "PIP1 + TAM (500 + 15)" = c(7.90595, 10.8093, 10.117),
  "PIP1 + DOX (500 + 1)"  = c(13.958, 8.40726, 8.60163),
  "PIP2 (250)"            = c(8.72863, 11.0965, 10.2389),
  "PIP2 + TAM (250 + 15)" = c(7.97596, 11.6136),
  "PIP2 + DOX (250 + 1)"  = c(7.73185, 8.61975),
  "PIP3 (125)"            = c(7.30498, 10.8339),
  "PIP3 + TAM (125 + 15)" = c(11.2219, 7.36778),
  "PIP3 + DOX (125 + 1)"  = c(7.72177, 8.84325)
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
  labs(title = "SUSTAINED CYTOTOXIC RESPONSE OF PIPERINE-TREATED MDA CELLS (72 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, size = 14),
        axis.title   = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 8.5, colour = "black"),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 11))

ggsave(file.path(out_dir, "MDA_72h_piperine_viability.png"), p,
       width = 11, height = 7.6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "MDA_72h_piperine_viability.pdf"), p,
       width = 11, height = 7.6, bg = "white")
print(round(d[, c("mean", "sd", "n")], 2))