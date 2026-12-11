# ---- Early cytotoxic response of piperine-treated HL-60 cells (24 h, MTT) ----
library(ggplot2)

out_dir <- Sys.getenv("HL60_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Values read off the figure (mean +/- error bar half-width); replace with your own
# raw means / SD if they differ.
d <- data.frame(
  group = c("Negative control","Positive control","Doxorubicin (1)","Piperine (1000)",
            "PIP + DOX (1000 + 1)","PIP1 (500)","PIP1 + DOX (500 + 1)","PIP2 (250)",
            "PIP2 + DOX (250 + 1)","PIP3 (125)","PIP3 + DOX (125 + 1)","PIP4 (100)",
            "PIP4 + DOX (100 + 1)","PIP5 (50)","PIP5 + DOX (50 + 1)"),
  mean  = c(100, 48.5, 50, 44, 47.5, 45, 47.5, 41.5, 43, 48.5, 50, 48, 47.5, 46, 40.5),
  err   = c(0, 12.5, 14, 11.5, 18.5, 2.5, 5.5, 16, 16, 2.7, 3.5, 22, 16.8, 1.3, 15.5)
)
d$group <- factor(d$group, levels = d$group)
d$type  <- ifelse(d$group == "Negative control", "Negative control", "Treated groups")

# significance brackets: every group vs negative control (all *** in the original)
n <- nrow(d) - 1
br <- data.frame(
  xend = 2:nrow(d),
  y    = 104 + (seq_len(n) - 1) * 6.4     # stacked, shortest first
)
tick <- 2

p <- ggplot(d, aes(group, mean, fill = type)) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey65", linewidth = 0.4) +
  geom_col(width = 0.75, colour = "grey25", linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean - err, ymax = mean + err), width = 0.25, linewidth = 0.5,
                data = subset(d, err > 0)) +
  geom_segment(data = br, aes(x = 1, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = br, aes(x = 1, xend = 1, y = y - tick, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
  geom_segment(data = br, aes(x = xend, xend = xend, y = y - tick, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = br, aes(x = (1 + xend) / 2, y = y + 1.6, label = "***"),
            inherit.aes = FALSE, size = 3.6) +
  scale_fill_manual(values = c("Negative control" = "#C4C8D4", "Treated groups" = "#2E7EBB"),
                    name = NULL) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, max(br$y) + 6),
                     expand = c(0, 0)) +
  labs(title = "EARLY CYTOTOXIC RESPONSE OF PIPERINE-TREATED HL-60 CELLS (24 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, size = 14),
        axis.title   = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 8.5, colour = "black"),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 11))

ggsave(file.path(out_dir, "HL60_24h_piperine_viability.png"), p,
       width = 10, height = 7.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "HL60_24h_piperine_viability.pdf"), p,
       width = 10, height = 7.2, bg = "white")