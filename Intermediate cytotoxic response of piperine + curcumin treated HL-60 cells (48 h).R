# ---- Intermediate cytotoxic response of piperine + curcumin treated HL-60 cells (48 h, MTT) ----
# Source: HL-_PIP_CUR_TREATED_48_HOURS_OBS_29102026.xlsx
# Raw viability (% of negative control) per replicate well; bars = mean, error bars = sample SD.
library(ggplot2)

out_dir <- Sys.getenv("HL60_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- list(
  "Negative control"                  = c(100, 100, 100, 100, 100, 100),
  "Positive control"                  = c(60.0733, 60.6275, 64.247, 65.0596, 52.3026, 49.5837),
  "DOX (1)"                           = c(56.4103, 58.4514, 60.5634, 62.026, 87.5548, 42.3813),
  "PIP (1000)"                        = c(49.7122, 50.1012, 54.7129),
  "CUR (1000)"                        = c(50.9209, 46.3268, 42.2565),
  "PIP + CUR (1000 + 1000)"           = c(47.933, 48.9879, 55.4171, 54.3879, 46.7105, 38.1349),
  "PIP + CUR + DOX (1000 + 1000 + 1)" = c(46.6248, 48.6336, 50.1625, 48.4832, 45.2303, 38.5928)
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
  labs(title = "INTERMEDIATE CYTOTOXIC RESPONSE OF PIPERINE+CURCUMIN TREATED HL-60 CELLS (48 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, size = 12.5),
        axis.title   = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 9, colour = "black"),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 11))

ggsave(file.path(out_dir, "HL60_48h_PIP_CUR_viability.png"), p,
       width = 10, height = 7, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "HL60_48h_PIP_CUR_viability.pdf"), p,
       width = 10, height = 7, bg = "white")
print(round(d[, c("mean", "sd", "n")], 2))