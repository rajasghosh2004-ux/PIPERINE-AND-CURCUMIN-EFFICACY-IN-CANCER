# ---- Piperine IC50 plot, MDA cells (MTT, 48 h) ----
library(ggplot2)

out_dir <- Sys.getenv("PIP_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# mean viability (% of untreated control) per piperine dose; values from the 48 h MDA sheet
df <- data.frame(
  conc      = c(125, 250, 500, 1000),                 # piperine, uM
  viability = c(49.4356, 35.5911, 35.0342, 39.0136)
)

p <- ggplot(df, aes(conc, viability)) +
  geom_hline(yintercept = 100, colour = "grey40", linewidth = 0.4) +
  geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.7) +
  annotate("text", x = 125, y = 103, label = "Untreated control = 100% viability",
           hjust = 0, size = 3.6, colour = "grey30") +
  annotate("text", x = 1000, y = 53.5, label = "50% viability (IC50 level)",
           hjust = 1, size = 3.6, colour = "grey20") +
  geom_smooth(method = "lm", se = FALSE, colour = "firebrick",
              linewidth = 1.6, formula = y ~ x) +
  geom_point(shape = 21, size = 4.5, stroke = 1.1, fill = "firebrick", colour = "black") +
  geom_text(aes(label = sprintf("%.1f%%", viability)), vjust = -1.3,
            fontface = "bold", size = 4) +
  annotate("label", x = 875, y = 9,
           label = "IC50 < 125 \u00b5M\n(50% already reached at lowest dose)",
           hjust = 1, fontface = "bold", colour = "firebrick",
           fill = "#FDE8E8", size = 4.2, lineheight = 1.1) +
  scale_x_log10(breaks = df$conc, labels = df$conc,
                expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 115), expand = c(0, 0)) +
  labs(x = "Piperine concentration (\u00b5M, log scale)",
       y = "Cell viability (% of untreated control)") +
  theme_classic(base_size = 14) +
  theme(axis.text = element_text(colour = "black"),
        axis.title = element_text(colour = "black"))

ggsave(file.path(out_dir, "Piperine_MDA_IC50_plot.png"), p,
       width = 9, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Piperine_MDA_IC50_plot.pdf"), p,
       width = 9, height = 5.5, bg = "white")