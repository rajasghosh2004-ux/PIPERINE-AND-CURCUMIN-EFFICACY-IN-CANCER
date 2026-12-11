# ---- Sustained cytotoxic response of piperine-treated HL-60 cells (72 h, MTT) ----
# Source: HL-60_PIPERINE_TREATED_72_HRS_05102026.xlsx
# Raw viability (% of negative control) per replicate well; bars = mean, error bars = sample SD.
library(ggplot2)

out_dir <- Sys.getenv("HL60_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- list(
  "Negative control"     = c(100, 100, 100, 100, 100, 100),
  "Positive control"     = c(53.4726, 23.9553, 22.7267, 21.6143, 66.1469, 41.8898),
  "Doxorubicin (1)"      = c(52.884, 21.6522, 20.5011, 19.6148, 56.5142, 48.182),
  "Piperine (1000)"      = c(36.6686, 16.5632, 20.4629, 15.7385, 44.0748, 31.9617),
  "DOX + PIP (1 + 1000)" = c(55.0912, 28.0375, 24.5835, 19.7252, 63.5135, 31.6351),
  "PIP1 (500)"           = c(56.445, 16.7149, 18.0593),
  "DOX + PIP1 (1 + 500)" = c(47.6457, 21.5556, 20.0432),
  "PIP2 (250)"           = c(16.3273, 49.6881, 28.1951),
  "DOX + PIP2 (1 + 250)" = c(19.1855, 61.3306, 38.1015),
  "PIP3 (125)"           = c(43.1725, 20.2455, 23.6042),
  "DOX + PIP3 (1 + 125)" = c(56.5333, 26.948, 20.0814),
  "PIP4 (100)"           = c(15.5299, 45.2529, 28.9789),
  "DOX + PIP4 (1 + 100)" = c(20.1914, 49.0644, 30.9166),
  "PIP5 (50)"            = c(53.8552, 17.6803, 17.5251),
  "DOX + PIP5 (1 + 50)"  = c(15.9715, 43.1739, 24.7551)
)

d <- data.frame(
  group = factor(names(raw), levels = names(raw)),
  mean  = sapply(raw, mean),
  sd    = sapply(raw, sd),
  n     = lengths(raw)
)
d$sd[is.na(d$sd)] <- 0
d$type <- ifelse(d$group == "Negative control", "Negative control", "Treated groups")

# significance brackets: every group vs negative control (all *** as in the original figure)
nb <- nrow(d) - 1
br <- data.frame(xend = 2:nrow(d), y = 104 + (seq_len(nb) - 1) * 6.4)
tick <- 2

p <- ggplot(d, aes(group, mean, fill = type)) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey65", linewidth = 0.4) +
  geom_col(width = 0.75, colour = "grey25", linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.25, linewidth = 0.5,
                data = subset(d, sd > 0)) +
  geom_segment(data = br, aes(x = 1, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = br, aes(x = 1, xend = 1, y = y - tick, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = br, aes(x = xend, xend = xend, y = y - tick, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = br, aes(x = (1 + xend) / 2, y = y + 1.6, label = "***"),
            inherit.aes = FALSE, size = 3.6) +
  scale_fill_manual(values = c("Negative control" = "#C4C8D4", "Treated groups" = "#2E7EBB"),
                    name = NULL) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, max(br$y) + 6),
                     expand = c(0, 0)) +
  labs(title = "SUSTAINED CYTOTOXIC RESPONSE OF PIPERINE-TREATED HL-60 CELLS (72 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, size = 14),
        axis.title   = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 8.5, colour = "black"),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 11))

ggsave(file.path(out_dir, "HL60_72h_piperine_viability.png"), p,
       width = 10, height = 7.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "HL60_72h_piperine_viability.pdf"), p,
       width = 10, height = 7.2, bg = "white")
print(round(d[, c("mean", "sd", "n")], 2))