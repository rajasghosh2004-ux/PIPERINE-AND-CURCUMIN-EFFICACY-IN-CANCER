# ---- Intermediate cytotoxic response of piperine-treated HL-60 cells (48 h, MTT) ----
# Source: HL-60_CELLS_PIPERINE_TREATED_48_HOURS_UPDATED_OBS_14102026.xlsx
# Raw viability (% of negative control) per replicate well; bars = mean, error bars = sample SD.
library(ggplot2)

out_dir <- Sys.getenv("HL60_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- list(
  "Negative control"     = c(100, 100, 100, 100, 100, 100),
  "Positive control"     = c(53.746398, 48.552523, 35, 26.213736, 14.697865, 15.076949),
  "Doxorubicin (1)"      = c(48.32853, 48.331955, 33.493976, 25.325636, 13.895199, 16.142398),
  "Piperine (1000)"      = c(36.801153, 34.188034, 26.465863, 22.039668, 9.753143, 10.434636),
  "DOX + PIP (1 + 1000)" = c(42.478386, 41.411635, 28.895582, 23.357016, 11.850674, 13.301201),
  "PIP1 (500)"           = c(33.976945, 38.847532, 25.843373),
  "DOX + PIP1 (1 + 500)" = c(41.700288, 44.389302, 32.570281),
  "PIP2 (250)"           = c(19.952635, 10.782977, 10.502283),
  "DOX + PIP2 (1 + 250)" = c(44.841499, 44.279018, 31.686747),
  "PIP3 (125)"           = c(34.409222, 42.900469, 32.088353),
  "DOX + PIP3 (1 + 125)" = c(40.893372, 45.547284, 31.646585),
  "PIP4 (100)"           = c(22.098875, 9.889444, 10.61221),
  "DOX + PIP4 (1 + 100)" = c(36.930136, 16.098743, 12.988331),
  "PIP5 (50)"            = c(21.671470, 21.808657, 15),
  "DOX + PIP5 (1 + 50)"  = c(13.869153, 6.799939, 7.652630)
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
  labs(title = "INTERMEDIATE CYTOTOXIC RESPONSE OF PIPERINE-TREATED HL-60 CELLS (48 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, size = 14),
        axis.title   = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 8.5, colour = "black"),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 11))

ggsave(file.path(out_dir, "HL60_48h_piperine_viability.png"), p,
       width = 10, height = 7.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "HL60_48h_piperine_viability.pdf"), p,
       width = 10, height = 7.2, bg = "white")
print(round(d[, c("mean", "sd", "n")], 2))