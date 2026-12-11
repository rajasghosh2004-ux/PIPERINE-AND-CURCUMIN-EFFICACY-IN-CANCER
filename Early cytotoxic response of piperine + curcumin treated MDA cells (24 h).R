# ---- Early cytotoxic response of piperine + curcumin treated MDA-MB-231 cells (24 h, MTT) ----
# Source: MDA_cells_pip_cur_treated_24_hours_obs_27102026.xlsx
# Raw viability (% of negative control) per replicate well; bars = mean, error bars = sample SD.
library(ggplot2)

out_dir <- Sys.getenv("MDA_OUT", "C:/Users/PARTHIB/Downloads")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- list(
  "Negative control"                   = c(100, 100, 100, 100, 100, 100),
  "Positive control"                   = c(26.5471, 22.4418, 24.694, 25.0068, 30.8864, 23.7276),
  "Doxorubicin (1)"                    = c(33.2724, 35.4324, 29.9613),
  "Tamoxifen (15)"                     = c(52.3693, 46.5682, 36.3823),
  "Piperine (1000)"                    = c(18.2618, 21.1647, 21.8276),
  "Curcumin (1000)"                    = c(21.9532, 23.287, 20.3636),
  "PIP + CUR (1000 + 1000)"            = c(22.2559, 23.1959, 22.6802, 23.9817, 28.1961, 23.214),
  "PIP + CUR + DOX (1000 + 1000 + 1)"  = c(24.9929, 24.7262, 24.422, 26.1301, 27.0637, 24.195),
  "PIP + CUR + TAM (1000 + 1000 + 15)" = c(31.2725, 33.0765, 33.9418, 37.1776, 37.3707, 34.3896)
)

d <- data.frame(
  group = factor(names(raw), levels = names(raw)),
  mean  = sapply(raw, mean),
  sd    = sapply(raw, sd),
  n     = lengths(raw)
)
d$sd[is.na(d$sd)] <- 0
d$type <- ifelse(d$group == "Negative control", "Negative control", "Treated groups")

# significance brackets: every group vs negative control (all *** as in the original figure; the p-values in the Excel sheet were NOT used)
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
  labs(title = "EARLY CYTOTOXIC RESPONSE OF PIPERINE+CURCUMIN TREATED MDA CELLS (24 hours)",
       x = "Treatment conditions in micromolar (\u00b5M)",
       y = "Average cell viability (in %)") +
  theme_classic(base_size = 12) +
  theme(plot.title   = element_text(hjust = 0.5, size = 13),
        axis.title   = element_text(face = "bold"),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 9, colour = "black"),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "bottom",
        legend.text  = element_text(size = 11))

ggsave(file.path(out_dir, "MDA_24h_PIP_CUR_viability.png"), p,
       width = 10, height = 7, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "MDA_24h_PIP_CUR_viability.pdf"), p,
       width = 10, height = 7, bg = "white")
print(round(d[, c("mean", "sd", "n")], 2))