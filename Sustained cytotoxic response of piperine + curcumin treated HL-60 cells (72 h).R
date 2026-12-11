# ---- Sustained cytotoxic response of piperine + curcumin treated HL-60 cells (72 h, MTT) ----
# Source: HL-60_cells_pip_cur_72_hours_30102026.xlsx
# Raw viability (% of negative control) per replicate well; bars = mean, error bars = sample SD.
library(ggplot2)

out_dir <- Sys.getenv("HL60_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- list(
  "Negative control"                  = c(100, 100, 100, 100, 100, 100),
  "Positive control"                  = c(93.503, 73.8985, 83.6661, 73.3554, 68.3268, 66.4572),
  "DOX (1)"                           = c(76.0214, 69.5402, 72.7768, 78.5517, 86.2339, 77.2354),
  "PIP (1000)"                        = c(93.2351, 80.2682, 87.7193),
  "CUR (1000)"                        = c(85.5721, 79.9664, 52.7308),
  "PIP + CUR (1000 + 1000)"           = c(73.2753, 68.1513, 96.2492, 42.565, 53.4975, 46.4476),
  "PIP + CUR + DOX (1000 + 1000 + 1)" = c(80.0402, 38.0747, 50.6352, 45.7711, 49.4124, 50.7492)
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
# Labels are as in the original figure (one per treated group, in plot order);
# edit them here if you change the statistics.
sig <- c("**", "**", "ns", "ns", "***", "***")
nb <- nrow(d) - 1
br <- data.frame(xend = 2:nrow(d), y = 104 + (seq_len(nb) - 1) * 6.4, lab = sig)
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
  labs(title = "SUSTAINED CYTOTOXIC RESPONSE OF PIPERINE+CURCUMIN TREATED HL-60 CELLS (72 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, size = 12.5),
        axis.title   = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 9, colour = "black"),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 11))

ggsave(file.path(out_dir, "HL60_72h_PIP_CUR_viability.png"), p,
       width = 10, height = 7, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "HL60_72h_PIP_CUR_viability.pdf"), p,
       width = 10, height = 7, bg = "white")
print(round(d[, c("mean", "sd", "n")], 2))