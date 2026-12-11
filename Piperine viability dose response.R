## =====================================================================
##  Piperine dose-response: cell viability vs concentration (log scale)
##  Replicates the reference figure; replace the numbers in `dat`
##  with your own to reuse it.
## =====================================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(ggplot2)

out_dir <- "C:/Users/PARTHIB/Downloads"
if (!dir.exists(out_dir)) out_dir <- getwd()

## ---- data -------------------------------------------------------------
dat <- data.frame(
  conc      = c(50, 100, 125, 250, 500, 1000),          # piperine, uM
  viability = c(19.5, 14.2, 36.5, 13.7, 32.9, 23.3)      # % of untreated control
)

red   <- "#B22222"   # points / trend line / annotation
pink  <- "#FDE8E8"   # annotation box fill

## ---- plot -------------------------------------------------------------
p <- ggplot(dat, aes(x = conc, y = viability)) +
  
  ## reference lines
  geom_hline(yintercept = 100, colour = "grey45", linewidth = 0.5) +
  geom_hline(yintercept = 50, colour = "black", linewidth = 0.8,
             linetype = "dashed") +
  annotate("text", x = 50, y = 103.5, hjust = 0, size = 4.2, colour = "grey30",
           label = "Untreated control = 100% viability") +
  annotate("text", x = 50, y = 53.5, hjust = 0, size = 4.2, colour = "grey15",
           label = "50% viability (IC50 level)") +
  
  ## linear trend through the points (fitted on the log10 dose axis)
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = red, linewidth = 1.6, lineend = "round") +
  
  ## data points and % labels
  geom_point(shape = 21, size = 5, stroke = 1.2, fill = red, colour = "black") +
  geom_text(aes(label = paste0(viability, "%")), vjust = -1.2,
            fontface = "bold", size = 4.6, colour = "black") +
  
  ## IC50 call-out
  annotate("label", x = 1000, y = 72, hjust = 1, size = 5, fontface = "bold",
           colour = red, fill = pink, lineheight = 1.05,
           label = "IC50 < 50 \u00b5M\n(50% already reached at lowest dose)") +
  
  ## axes
  scale_x_log10(breaks = dat$conc, labels = dat$conc,
                expand = expansion(mult = c(0.06, 0.06))) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 115),
                     expand = c(0.01, 0)) +
  labs(x = "Piperine concentration (\u00b5M, log scale)",
       y = "Cell viability (% of untreated control)") +
  
  theme_classic(base_size = 15) +
  theme(
    axis.title   = element_text(size = 17, colour = "black"),
    axis.text    = element_text(size = 13, colour = "black"),
    axis.line    = element_line(colour = "black", linewidth = 0.7),
    axis.ticks   = element_line(colour = "black"),
    plot.margin  = margin(12, 18, 10, 12))

print(p)

ggsave(file.path(out_dir, "Piperine_viability_dose_response.png"), p,
       width = 9, height = 5.8, dpi = 600, bg = "white")
try(ggsave(file.path(out_dir, "Piperine_viability_dose_response.pdf"), p,
           width = 9, height = 5.8, device = cairo_pdf), silent = TRUE)
message("Saved to ", out_dir)