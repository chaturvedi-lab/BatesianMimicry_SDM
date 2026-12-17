source("00_common.R")
dir.create("04_Phenology",showWarnings=FALSE)
d <- read.csv("filtered_five_species.csv");d$Date <- as.Date(d$Date)
min_species_bin_count <- 30; min_dates_species_bin <- 3;min_individuals_species_circle_bin <- 10;min_dates_species_circle_bin <- 3
wquant <- function(x, w, p) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  x <- x[ok]; w <- w[ok]
  if (!length(x)) return(NA_real_)
  o <- order(x); x <- x[o]; w <- w[o]
  x[which(cumsum(w)/sum(w) >= p)[1]]
}
calc_metrics <- function(dat) {
  tibble(total_count=sum(dat$NumSeen), n_dates=n_distinct(dat$Date),
         onset=wquant(dat$DOY,dat$NumSeen,.10),
         median_doy=wquant(dat$DOY,dat$NumSeen,.50),
         end=wquant(dat$DOY,dat$NumSeen,.90),
         mean_doy=weighted.mean(dat$DOY,dat$NumSeen),
         season_length=wquant(dat$DOY,dat$NumSeen,.90)-wquant(dat$DOY,dat$NumSeen,.10))
}
phenology <- d %>% group_by(ScientificName, Bin5) %>%
  group_modify(~calc_metrics(.x)) %>% ungroup() %>%
  filter(total_count >= min_species_bin_count, n_dates >= min_dates_species_bin)
write.csv(phenology, "04_Phenology/phenology_5year.csv", row.names=FALSE)
print(phenology)
circle_bin <- d %>% group_by(CircleID, ScientificName, Bin5) %>%
  group_modify(~calc_metrics(.x)) %>% ungroup() %>%
  filter(total_count >= min_individuals_species_circle_bin,
         n_dates >= min_dates_species_circle_bin)
battus <- circle_bin %>% filter(ScientificName==model_species) %>%
  select(CircleID,Bin5,b_onset=onset,b_median=median_doy)
pairwise <- circle_bin %>% filter(ScientificName %in% mimic_species) %>%
  inner_join(battus,by=c("CircleID","Bin5")) %>%
  mutate(delta_onset=onset-b_onset, delta_median=median_doy-b_median)
write.csv(pairwise,"04_Phenology/pairwise_circle_bin_dates.csv",row.names=FALSE)
# Equal weight to each circle rather than each count circle x time bin.
pair_circle <- pairwise %>% group_by(ScientificName,CircleID) %>%
  dplyr::summarise(delta_onset=mean(delta_onset),
                   delta_median=mean(delta_median),n_bins=n(),.groups="drop")
paired_test <- function(x) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n<3 || sd(x)==0) return(tibble(n_circles=n,mean_delta=if(n) mean(x) else NA_real_,
                                     lo=NA_real_,hi=NA_real_,p_two_sided=NA_real_))
  tt <- t.test(x,mu=0)
  tibble(n_circles=n,mean_delta=mean(x),lo=tt$conf.int[1],hi=tt$conf.int[2],
         p_two_sided=tt$p.value)
}
precedence <- pair_circle %>% pivot_longer(c(delta_onset,delta_median),names_to="metric",values_to="delta") %>%
  group_by(ScientificName,metric) %>% group_modify(~paired_test(.x$delta)) %>% ungroup() %>%
  group_by(metric) %>% mutate(q_BH=p.adjust(p_two_sided,method="BH")) %>% ungroup()
write.csv(precedence,"04_Phenology/model_precedence_effect_sizes.csv",row.names=FALSE)

metrics <- c("onset", "end", "season_length", "median_doy")
calculate_slope <- function(dat, met) {
  d <- dat[,c("Bin5",met),drop=FALSE]
  names(d) <- c("Bin5","response")
  d <- d[is.finite(d$Bin5) & is.finite(d$response),,drop=FALSE]
  d <- d[order(d$Bin5),,drop=FALSE]
  if (nrow(d)<4 || length(unique(d$Bin5))<4) {
    return(tibble(n_bins=nrow(d),slope_days_decade=NA_real_,
                  SE_days_decade=NA_real_,lo=NA_real_,hi=NA_real_,
                  p=NA_real_,first_last_delta=NA_real_))
  }
  fit <- lm(response ~ Bin5,data=d)
  co <- summary(fit)$coefficients["Bin5",]
  ci <- confint(fit)["Bin5",]
  tibble(n_bins=nrow(d),slope_days_decade=10*unname(co["Estimate"]),
         SE_days_decade=10*unname(co["Std. Error"]),
         lo=10*unname(ci[1]),hi=10*unname(ci[2]),
         p=unname(co["Pr(>|t|)"]),
         first_last_delta=tail(d$response,1)-head(d$response,1))
}
shift_slopes <- tidyr::expand_grid(ScientificName=species_keep,metric=metrics) %>%
  mutate(result=purrr::map2(ScientificName,metric,function(sp,met) {
    d <- phenology[phenology$ScientificName==sp,,drop=FALSE]
    calculate_slope(d,met)
  })) %>% tidyr::unnest(result) %>% group_by(metric) %>%
  mutate(q_BH=p.adjust(p,method="BH")) %>% ungroup()
write.csv(shift_slopes, "04_Phenology/season_shift_slopes_and_deltas.csv", row.names=FALSE)

# ============================================================
# FINAL TWO-PANEL PHENOLOGY FIGURE
#
# A: Mimic onset relative to Battus philenor
# B: Temporal shifts in onset, end, and season length
# ============================================================

library(ggplot2)
library(dplyr)
library(cowplot)
# ------------------------------------------------------------
# 1. SIGNIFICANCE LABELS
# ------------------------------------------------------------

sig_label <- function(p) {
  dplyr::case_when(
    is.na(p)  ~ "",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ""
  )
}

# ------------------------------------------------------------
# 2. PREPARE PANEL A DATA
# ------------------------------------------------------------

pre_plot <- precedence %>%
  filter(
    metric == "delta_onset",
    ScientificName %in% mimic_species
  ) %>%
  mutate(
    ScientificName = factor(
      ScientificName,
      levels = rev(mimic_species)
    ),
    sig = sig_label(q_BH),
    effect_label = sprintf("%+.1f days", mean_delta)
  )

# ------------------------------------------------------------
# 3. PREPARE PANEL B DATA
# ------------------------------------------------------------

trend_plot <- shift_slopes %>%
  filter(
    metric %in% c("onset", "end", "season_length"),
    ScientificName %in% species_keep
  ) %>%
  mutate(
    ScientificName = factor(
      ScientificName,
      levels = rev(species_keep)
    ),
    metric = factor(
      metric,
      levels = c("onset", "end", "season_length"),
      labels = c("Onset", "Season end", "Season length")
    ),
    sig = sig_label(q_BH)
  )

metric_colors <- c(
  "Onset" = "black",
  "Season end" = "purple4",
  "Season length" = "darkcyan"
)

# ------------------------------------------------------------
# 4. COMMON THEME — LARGER TEXT
# ------------------------------------------------------------

figure_theme <- theme_bw(base_size = 19) +
  theme(
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 1
    ),
    
    panel.grid = element_blank(),
    
    # Larger axis titles
    axis.title.x = element_text(
      size = 21,
      face = "plain",
      margin = margin(t = 12)
    ),
    
    axis.title.y = element_text(
      size = 21,
      margin = margin(r = 8)
    ),
    
    # Larger tick labels
    axis.text.x = element_text(
      size = 18,
      colour = "black"
    ),
    
    axis.text.y = element_text(
      size = 18,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.8
    ),
    
    axis.ticks.length = grid::unit(0.2, "cm"),
    
    legend.background = element_rect(
      fill = scales::alpha("white", 0.95),
      colour = NA
    ),
    
    legend.key = element_blank(),
    
    legend.text = element_text(size = 15),
    
    legend.title = element_blank(),
    
    plot.margin = margin(15, 15, 15, 10)
  )

# ============================================================
# PANEL A — MODEL–MIMIC ONSET DIFFERENCES
# ============================================================

p1 <- ggplot(
  pre_plot,
  aes(
    x = mean_delta,
    y = ScientificName,
    colour = ScientificName
  )
) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey45",
    linewidth = 0.9
  ) +
  
  geom_errorbar(
    aes(xmin = lo, xmax = hi),
    orientation = "y",
    width = 0.18,
    linewidth = 1.1
  ) +
  
  geom_point(size = 4.5) +
  
  # Effect size labels in days
  geom_text(
    aes(label = effect_label),
    nudge_y = 0.27,
    size = 6,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  # Only significant asterisks
  geom_text(
    data = function(x) filter(x, sig != ""),
    aes(label = sig),
    nudge_y = -0.27,
    size = 8,
    fontface = "bold",
    colour = "black",
    show.legend = FALSE
  ) +
  
  scale_y_discrete(
    labels = italic_species,
    expand = expansion(add = c(0.5, 0.5))
  ) +
  
  scale_colour_manual(
    values = species_colors
  ) +
  
  scale_x_continuous(
    expand = expansion(mult = c(0.12, 0.12))
  ) +
  
  labs(
    x = "Mimic onset−model onset (days; 95% CI)",
    y = NULL
  ) +
  
  # Species legend removed
  guides(colour = "none") +
  
  figure_theme


# ============================================================
# PANEL B — TEMPORAL PHENOLOGICAL SHIFTS
# ============================================================

dodge <- position_dodge(width = 0.65)

p2 <- ggplot(
  trend_plot,
  aes(
    x = slope_days_decade,
    y = ScientificName,
    colour = metric
  )
) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey45",
    linewidth = 0.9
  ) +
  
  geom_errorbar(
    aes(xmin = lo, xmax = hi),
    orientation = "y",
    position = dodge,
    width = 0.15,
    linewidth = 1.1
  ) +
  
  geom_point(
    position = dodge,
    size = 4.5
  ) +
  
  # Only significant asterisks
  geom_text(
    data = function(x) filter(x, sig != ""),
    aes(
      x = hi,
      label = sig
    ),
    position = dodge,
    hjust = -0.35,
    size = 8,
    fontface = "bold",
    show.legend = FALSE
  ) +
  
  scale_y_discrete(
    labels = italic_species,
    expand = expansion(add = c(0.5, 1.1))
  ) +
  
  scale_colour_manual(
    values = metric_colors
  ) +
  
  scale_x_continuous(
    expand = expansion(mult = c(0.10, 0.22))
  ) +
  
  labs(
    x = "Phenological shift (days per decade)",
    y = NULL
  ) +
  
  guides(
    colour = guide_legend(
      nrow = 1,
      override.aes = list(size = 5)
    )
  ) +
  
  figure_theme +
  
  theme(
    # Keep only the phenological trait legend
    # inside the upper-right corner
    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.direction = "horizontal",
    legend.text = element_text(size = 14)
  )


# ============================================================
# COMBINE PANELS A AND B
# ============================================================

figure2 <- cowplot::plot_grid(
  p1,
  p2,
  labels = c("A", "B"),
  label_size = 23,
  label_fontface = "bold",
  nrow = 2,
  align = "none",
  rel_widths = c(1, 1.15)
)

print(figure2)

# ============================================================
# SAVE FIGURE
# ============================================================

ggsave(
  filename = "04_Phenology/Figure_Phenology.pdf",
  plot = figure2,
  device = grDevices::cairo_pdf,
  width = 13,
  height = 14,
  units = "in"
)

write.csv(pre,"04_Phenology/Table_PanelA_Onset_Effects.csv",row.names=FALSE)
write.csv(trend_plot,"04_Phenology/Table_PanelB_Temporal_Shifts.csv",row.names=FALSE)