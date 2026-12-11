# ---- HL-60 flow cytometry (Annexin V / PI): live, apoptotic and necrotic cells, 24 h ----
# Source: flow_cytometry_analysis.xlsx  (raw replicate values below)
# Bars = mean; error bars = SEM (sample SD / sqrt(n)) -- this equals the "Error" column in the sheet.
# Significance brackets: apoptotic cells vs negative control only (p-values from the sheet:
#   positive control 0.0001, DOX 0.0009, PIP <0.0001, PIP+DOX <0.0001, CUR 0.0085, CUR+DOX 0.0006)
library(ggplot2)

out_dir <- Sys.getenv("FLOW_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# raw % of cells per replicate (live / apoptotic / necrotic)
raw <- list(
  "Negative\ncontrol"         = list(live = c(91, 61, 70),      apop = c(6.7, 16, 10.5),     nec = c(2.3, 23, 19.5)),
  "Positive\ncontrol"         = list(live = c(3.2, 3.3, 2.4),   apop = c(89.6, 81.3, 93.1),  nec = c(7.2, 15.4, 4.5)),
  "Doxorubicin\n(1\u00b5M)"  = list(live = c(5.7, 27.5, 10.8), apop = c(80, 58.9, 70.3),    nec = c(14.3, 13.6, 18.9)),
  "Piperine\n(1mM)"           = list(live = c(2.8, 2.5, 3.3),   apop = c(90.4, 94.2, 91),    nec = c(6.8, 3.3, 5.7)),
  "Pip\n(1mM)+Dox\n(1\u00b5M)"  = list(live = c(3.1, 6, 3.9), apop = c(88.9, 82.7, 82.1),  nec = c(8, 11.3, 14)),
  "Curcumin\n(1mM)"           = list(live = c(4.2, 7, 2.8),     apop = c(89.5, 49.9, 89.9),  nec = c(6.3, 43.1, 7.3)),
  "Cur\n(1mM)+Dox\n(1\u00b5M)"  = list(live = c(6.2, 9.3, 13.3), apop = c(81.8, 62.2, 72.8), nec = c(12, 28.5, 13.9)),
  "Pip\n(1mM)+Cur\n(1mM)"    = list(live = 8.8,                apop = 44.3,                 nec = 46.9),   # single run (n = 1)
  "Pip+Cur+Dox"               = list(live = 9.1,                apop = 54.8,                 nec = 36.1)    # single run (n = 1)
)

sem <- function(x) if (length(x) > 1) sd(x) / sqrt(length(x)) else 0
lev <- names(raw)
d <- do.call(rbind, lapply(lev, function(g) {
  data.frame(group = g,
             cell  = c("average live cells", "average apoptotic cells", "average necrotic cells"),
             mean  = c(mean(raw[[g]]$live), mean(raw[[g]]$apop), mean(raw[[g]]$nec)),
             err   = c(sem(raw[[g]]$live),  sem(raw[[g]]$apop),  sem(raw[[g]]$nec)))
}))
d$group <- factor(d$group, levels = lev)
d$cell  <- factor(d$cell, levels = c("average live cells", "average apoptotic cells", "average necrotic cells"))

# brackets: negative control (group 1) vs each group with replicate data, apoptotic p-values
sig <- c("***", "***", "***", "***", "**", "***")
br  <- data.frame(xend = 2:7, lab = sig, y = 102 + (0:5) * 12)
tick <- 3

p <- ggplot(d, aes(group, mean, fill = cell)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.85) +
  geom_errorbar(aes(ymin = mean - err, ymax = mean + err),
                position = position_dodge(width = 0.9), width = 0.25, linewidth = 0.4,
                data = subset(d, err > 0)) +
  geom_segment(data = br, aes(x = 1, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.5) +
  geom_segment(data = br, aes(x = 1, xend = 1, y = y - tick, yend = y), inherit.aes = FALSE, linewidth = 0.5) +
  geom_segment(data = br, aes(x = xend, xend = xend, y = y - tick, yend = y), inherit.aes = FALSE, linewidth = 0.5) +
  geom_text(data = br, aes(x = (1 + xend) / 2, y = y + 2.2, label = lab),
            inherit.aes = FALSE, size = 4) +
  scale_fill_manual(values = c("average live cells"      = "#17607F",
                               "average apoptotic cells" = "#E8743B",
                               "average necrotic cells"   = "#1B6B2A"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, max(br$y) + 8), expand = c(0, 0)) +
  labs(title = "HL-60 CELL DISTRIBUTION BASED ON TREATMENT: LIVE, APOPTOTIC AND NECROTIC CELLS",
       x = "Treatment conditions (\u00b5M)", y = "Average Cell Count (%)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, face = "bold", size = 12.5),
        axis.text    = element_text(colour = "black", size = 9),
        axis.text.x  = element_text(lineheight = 0.9),
        axis.title   = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 10))

ggsave(file.path(out_dir, "HL60_flow_cytometry_distribution.png"), p,
       width = 11, height = 7.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "HL60_flow_cytometry_distribution.pdf"), p,
       width = 11, height = 7.2, bg = "white")
d_out <- d; d_out$mean <- round(d_out$mean, 2); d_out$err <- round(d_out$err, 2)
print(d_out, row.names = FALSE)