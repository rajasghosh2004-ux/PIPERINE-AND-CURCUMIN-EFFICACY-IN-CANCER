## =====================================================================
##  Rising cost of leukaemia treatment over time - blue gradient figure
##  Input : Leukemia_Costs_Merged.xlsx (Downloads)
##  Output: Leukemia_Cost_Over_Time.png (+ .pdf) in Downloads
## =====================================================================

pkgs <- c("readxl", "dplyr", "ggplot2", "patchwork", "scales")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(readxl); library(dplyr); library(ggplot2); library(patchwork); library(scales)

dl <- "C:/Users/PARTHIB/Downloads"
d  <- read_excel(file.path(dl, "Leukemia_Costs_Merged.xlsx"))

## ---- blue palette ------------------------------------------------------
blues <- c("#E3F0FB", "#B5D5F2", "#7FB3E6", "#4A8FD6", "#2366B4", "#0B3C7D")
navy  <- "#0B2F66"; mid <- "#2F6DB5"; soft <- "#D6E6F5"

## each bar is drawn as many thin slices, so the blue gradient works on
## every graphics device (light at the base, deep navy at the top)
grad_slices <- function(bars, width = 0.7, n = 150) {
  top <- max(bars$cost)
  do.call(rbind, lapply(seq_len(nrow(bars)), function(i) {
    k <- seq_len(n); h <- bars$cost[i]
    data.frame(xmin = bars$x[i] - width / 2, xmax = bars$x[i] + width / 2,
               ymin = h * (k - 1) / n, ymax = h * k / n,
               f = ((k - 0.5) / n) * h / top)
  }))
}

theme_blue <- theme_minimal(base_size = 13, base_family = "sans") +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_line(colour = soft, linetype = "dashed", linewidth = 0.4),
    axis.text   = element_text(colour = "black"),
    axis.text.x = element_text(face = "bold", size = 11.5),
    axis.title.x = element_blank(),
    axis.title.y = element_text(colour = "black", face = "bold", size = 11.5),
    plot.title    = element_text(face = "bold", colour = "black", size = 14.5,
                                 lineheight = 1.1, margin = margin(b = 6)),
    plot.subtitle = element_text(colour = "black", size = 10.5,
                                 margin = margin(b = 22)),
    plot.background = element_rect(fill = "#F5F9FE", colour = "#C9DDF2",
                                   linewidth = 0.8),
    plot.margin = margin(14, 16, 14, 14),
    legend.position = "none")

grad_fill <- scale_fill_gradientn(colours = blues, limits = c(0, 1))

base_bars <- function(bars, width = 0.7) {
  list(
    geom_rect(data = bars, inherit.aes = FALSE,            # soft shadow
              aes(xmin = x - width / 2 + 0.05, xmax = x + width / 2 + 0.05,
                  ymin = 0, ymax = cost * 0.995),
              fill = "#0B2F66", alpha = 0.10),
    geom_rect(data = grad_slices(bars, width), inherit.aes = FALSE,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = f),
              colour = NA),
    geom_rect(data = bars, inherit.aes = FALSE,
              aes(xmin = x - width / 2, xmax = x + width / 2, ymin = 0, ymax = cost),
              fill = NA, colour = navy, linewidth = 0.35),
    grad_fill)
}

## ================= Panel A: acute leukaemia, 2002 vs 2017 ================
ac <- d %>%
  filter(dataset == "acute_leukemia", !is.na(`2002`)) %>%
  mutate(type = ifelse(grepl("myeloid", leukemia_type_mean_cost_per_hospitalization_us,
                             ignore.case = TRUE), "AML", "ALL"))
barsA <- data.frame(
  type = rep(ac$type, each = 2),
  year = rep(c("2002", "2017"), nrow(ac)),
  cost = as.vector(rbind(ac$`2002`, ac$`2017`)))
barsA$x <- ifelse(barsA$type == "AML", 0, 2.6) + ifelse(barsA$year == "2002", 1, 2)
mA <- max(barsA$cost)
chgA <- barsA %>% group_by(type) %>%
  summarise(x1 = min(x), x2 = max(x), c1 = cost[year == "2002"],
            c2 = cost[year == "2017"], .groups = "drop") %>%
  mutate(pct = sprintf("+%d%%", round(100 * (c2 / c1 - 1))))

pA <- ggplot() + base_bars(barsA) +
  geom_text(data = barsA, aes(x, cost, label = dollar(cost)),
            vjust = -0.6, size = 3.6, fontface = "bold", colour = "black") +
  geom_curve(data = chgA, aes(x = x1, y = c1 + 0.13 * mA, xend = x2, yend = c2 + 0.13 * mA),
             curvature = -0.35, colour = mid, linewidth = 0.8,
             arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
  geom_label(data = chgA, aes(x = (x1 + x2) / 2, y = pmax(c1, c2) + 0.30 * mA, label = pct),
             fill = "#CFE3F7", colour = "black", fontface = "bold", size = 4,
             label.r = unit(3, "mm")) +
  annotate("text", x = c(1.5, 4.1), y = -0.13 * mA,
           label = c("Acute myeloid leukaemia", "Acute lymphoblastic leukaemia"),
           fontface = "bold", colour = "black", size = 3.7) +
  scale_x_continuous(breaks = barsA$x, labels = barsA$year) +
  scale_y_continuous(labels = dollar, expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, mA * 1.42), clip = "off") +
  labs(title = "A  Acute leukaemia",
       subtitle = "Mean cost per chemotherapy hospitalisation (US$, inflation-adjusted)",
       y = "Cost per hospitalisation") +
  theme_blue + theme(plot.margin = margin(14, 16, 30, 14))

## ================= Panel B: CLL Australia, treatment eras =================
cl <- d %>% filter(dataset == "cll_australia",
                   cost_per_patient_over_15_years_a == "Total healthcare cost")
barsB <- data.frame(era = c("Chemo-\nimmunotherapy era", "Targeted-\ntherapy era"),
                    cost = c(cl$cit_era, cl$targeted_therapy_era), x = c(1, 2))
mB <- max(barsB$cost)
foldB <- sprintf("\u00d7%.1f", barsB$cost[2] / barsB$cost[1])

pB <- ggplot() + base_bars(barsB, width = 0.62) +
  geom_text(data = barsB, aes(x, cost, label = dollar(cost, prefix = "A$")),
            vjust = -0.6, size = 3.6, fontface = "bold", colour = "black") +
  annotate("curve", x = 1, y = barsB$cost[1] + 0.12 * mB, xend = 1.85, yend = mB * 1.06,
           curvature = -0.3, colour = mid, linewidth = 0.8,
           arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
  annotate("label", x = 1.25, y = mB * 0.72, label = foldB, fill = "#CFE3F7",
           colour = "black", fontface = "bold", size = 4.6,
           label.r = unit(3, "mm")) +
  scale_x_continuous(breaks = barsB$x, labels = barsB$era,
                     expand = expansion(add = 0.55)) +
  scale_y_continuous(labels = dollar_format(prefix = "A$"), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, mB * 1.22), clip = "off") +
  labs(title = "B  Chronic lymphocytic leukaemia\n    AUSTRALIA",
       subtitle = "Modelled cost per patient over 15 years (A$)",
       y = "Cost per patient") +
  theme_blue

## ================= Panel C: CLL/SLL US, across the disease course =========
tr <- d %>% filter(dataset == "cll_sll_yang",
                   per_patient_year_us_2021 == "Total (medical + pharmacy)")
bl <- d %>% filter(dataset == "cll_sll_yang",
                   `12_months_before_diagnosis_us` == "Total (medical + pharmacy)")
barsC <- data.frame(
  stage = c("Before\ndiagnosis", "After diagnosis\n(all)", "1st line+", "2nd line+", "3rd line+"),
  cost  = c(bl$all_patients_n_18_418_mean, tr$all_patients_n_18_418_mean,
            tr$`1l_n_5_226_mean`, tr$`2l_n_1_728_mean`, tr$`3l_n_647_mean`),
  x = 1:5)
mC <- max(barsC$cost)

pC <- ggplot() + base_bars(barsC, width = 0.66) +
  geom_line(data = barsC, aes(x, cost), colour = navy, linewidth = 1,
            linetype = "22") +
  geom_point(data = barsC, aes(x, cost), shape = 21, size = 3.4,
             fill = "white", colour = navy, stroke = 1.3) +
  geom_text(data = barsC, aes(x, cost, label = dollar(cost)),
            vjust = -1.25, size = 3.4, fontface = "bold", colour = "black") +
  annotate("label", x = 1.5, y = mC * 0.92,
           label = sprintf("\u00d7%.1f from\npre-diagnosis\nto 3rd line",
                           barsC$cost[5] / barsC$cost[1]),
           fill = "#CFE3F7", colour = "black", fontface = "bold", size = 3.5,
           label.r = unit(3, "mm"), lineheight = 0.9) +
  scale_x_continuous(breaks = barsC$x, labels = barsC$stage) +
  scale_y_continuous(labels = dollar, expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, mC * 1.18), clip = "off") +
  labs(title = "C  CLL / SLL (United States)",
       subtitle = "Mean all-cause cost per patient-year along the disease course (US$)",
       y = "Cost per patient-year") +
  theme_blue

## ================= combine and save ======================================
fig <- (pA | pB | pC) +
  plot_layout(widths = c(1.25, 0.85, 1.45)) +
  plot_annotation(
    title = "The rising cost of leukaemia treatment over time",
    subtitle = "Costs climb with time and with each new treatment era or line of therapy. Currencies and cost measures differ between panels and are not directly comparable.",
    caption = paste0("Sources: A, Gil K et al. Clin Hematol Int 2022 (US National Inpatient Sample).  ",
                     "B, Gao L et al. Eur J Haematol 2026 (Markov model, PBS prices).  ",
                     "C, Yang X et al. The Oncologist 2024 (Optum claims 2013\u20132021; line groups overlap)."),
    theme = theme(
      plot.title    = element_text(face = "bold", size = 21, colour = "black", family = "sans"),
      plot.subtitle = element_text(size = 12, colour = "black", margin = margin(b = 12)),
      plot.caption  = element_text(size = 9.5, colour = "black", hjust = 0),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(18, 18, 12, 18)))

out_png <- file.path(dl, "Leukemia_Cost_Over_Time.png")
ggsave(out_png, fig, width = 18, height = 7.8, dpi = 600, bg = "white")
try(ggsave(file.path(dl, "Leukemia_Cost_Over_Time.pdf"), fig, width = 18,
           height = 7.8, device = cairo_pdf), silent = TRUE)
print(fig)
message("Saved: ", out_png)