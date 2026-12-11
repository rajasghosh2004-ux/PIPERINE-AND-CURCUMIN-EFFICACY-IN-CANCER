# ---- Early cytotoxic response of piperine + curcumin treated HL-60 cells (24 h, MTT) ----
# Source: HL-60_CELLS_PIP_CUR_TREATED_24_HOURS_28102026.xlsx
# Raw viability (% of negative control) per replicate well; bars = mean, error bars = sample SD.
library(ggplot2)

out_dir <- Sys.getenv("HL60_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- list(
  "Negative control"                  = c(100, 100, 100, 100, 100, 100),
  "Positive control"                  = c(61.7647, 71.6758, 53.34, 70.9993, 54.1392, 57.7989),
  "DOX (1)"                           = c(59.9673, 68.3515, 48.4214, 54.7791, 56.6332, 56.7362),
  "PIP (1000)"                        = c(61.152, 59.2896, 44.3337),
  "CUR (1000)"                        = c(51.412, 44.7523, 54.3454),
  "PIP + CUR (1000 + 1000)"           = c(62.9902, 63.2969, 44.8322, 55.6481, 48.8743, 69.2979),
  "PIP + CUR + DOX (1000 + 1000 + 1)" = c(55.2696, 53.8707, 43.7022, 47.0673, 46.1032, 51.1575)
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
  labs(title = "EARLY CYTOTOXIC RESPONSE OF PIPERINE+CURCUMIN TREATED HL-60 CELLS (24 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, size = 13),
        axis.title   = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 9, colour = "black"),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 11))

ggsave(file.path(out_dir, "HL60_24h_PIP_CUR_viability.png"), p,
       width = 10, height = 7, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "HL60_24h_PIP_CUR_viability.pdf"), p,
       width = 10, height = 7, bg = "white")
print(round(d[, c("mean", "sd", "n")], 2))