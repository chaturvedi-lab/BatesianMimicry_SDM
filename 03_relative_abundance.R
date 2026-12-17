source("00_common.R")
dir.create("03_RelativeAbundance",showWarnings=FALSE)
d <- read.csv("filtered_five_species.csv"); d <- d %>% filter(is.finite(lat),is.finite(lon))
wide <- d %>% group_by(CircleID,Year,ScientificName) %>% summarise(n=sum(NumSeen),.groups="drop") %>% pivot_wider(names_from=ScientificName,values_from=n,values_fill=0)
for(s in species_keep) if(!s %in% names(wide)) wide[[s]] <- 0
xy <- d %>% group_by(CircleID) %>% summarise(lat=median(lat),lon=median(lon),.groups="drop")
pairs <- bind_rows(lapply(mimic_species,function(s) wide %>% transmute(CircleID,Year,Species=s,model=.data[[model_species]],mimic=.data[[s]]))) %>% mutate(total=model+mimic,Decade=floor(Year/10)*10) %>% filter(total>0) %>% left_join(xy,by="CircleID") %>% mutate(proportion=mimic/total,dominance=(mimic-model)/total)
site <- pairs %>% group_by(CircleID,Species,lat,lon) %>% summarise(model=sum(model),mimic=sum(mimic),total=sum(total),.groups="drop") %>% mutate(dominance=(mimic-model)/total,proportion=mimic/total)
write_table(pairs,"Table_S2_CircleYearAbundance.csv","02_RelativeAbundance");write_table(site,"Table_S3_CircleDominance.csv","02_RelativeAbundance")
pairs$Species <- factor(pairs$Species,levels=mimic_species);site$Species <- factor(site$Species,levels=mimic_species)
facet <- facet_wrap(~Species,ncol=2,labeller=labeller(Species=italic_species))
base <- theme(legend.position="bottom")

### plot 1, relative abundance map ########
library(ggplot2)
library(maps)

# State boundaries
states <- map_data("state")
# Preserve the four mimic species
site$Species <- factor(site$Species,levels = mimic_species)
# Geographic dominance map
pmap <- ggplot() +
  geom_polygon(
    data = states,
    aes(x = long, y = lat, group = group),
    fill = "grey97",
    colour = "grey80",
    linewidth = 0.2
  ) +
  geom_point(
    data = site,
    aes(
      x = lon,
      y = lat,
      fill = dominance
    ),
    shape = 21,
    size = 2.8,
    stroke = 0.2,
    colour = "grey30",
    alpha = 0.85
  ) +
  scale_fill_gradient2(
    low = species_colors[[model_species]],
    mid = "white",
    high = "firebrick",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  coord_quickmap(
    xlim = c(-125, -65),
    ylim = c(24, 51)
  ) +
  facet_wrap(
    ~ Species,
    ncol = 2
  ) +
  labs(
    x = "Longitude",
    y = "Latitude",
    fill = "Mimic-model"
  ) +
  theme_classic(base_size = 16) +
  theme(
    strip.text = element_text(
      size = 16,
      face = "italic"
    ),
    strip.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.5
    ),
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 17),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 13),
    panel.spacing = grid::unit(0.5, "cm")
  )

print(pmap)

ggsave(
  "02_RelativeAbundance/Figure_Geographic_Dominance.pdf",
  plot = pmap,
  width = 14,
  height = 9
)

### Plot 2: relative abundance clines ####
library(ggplot2)
library(dplyr)
library(scales)

# Clean species labels
clean_species <- function(x) {
  x <- as.character(x)
  x <- gsub("^italic\\(['\"](.*)['\"]\\)$", "\\1", x)
  trimws(x)
}

# Prepare data using previously calculated relative abundances
cline_data <- pairs %>%
  mutate(
    Species = clean_species(Species),
    Species = factor(Species, levels = mimic_species)
  ) %>%
  filter(
    !is.na(Species),
    is.finite(lat),
    is.finite(lon),
    is.finite(proportion),
    proportion >= 0,
    proportion <= 1
  )

# Species-specific colors
cline_colors <- species_colors[mimic_species]

# Shared manuscript theme
cline_theme <- theme_classic(base_size = 16) +
  theme(
    strip.text = element_text(
      size = 16,
      face = "italic"
    ),
    strip.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.5
    ),
    axis.title = element_text(size = 17),
    axis.text = element_text(size = 14),
    panel.spacing = grid::unit(0.6, "cm"),
    legend.position = "none"
  )

# LATITUDINAL CLINES
p_latitude <- ggplot(
  cline_data,
  aes(
    x = lat,
    y = proportion,
    colour = Species
  )
) +
  
  geom_point(
    size = 1.8,
    alpha = 0.25,
    position = position_jitter(
      width = 0.15,
      height = 0.008
    )
  ) +
  
  geom_smooth(
    method = "glm",
    method.args = list(
      family = quasibinomial(link = "logit")
    ),
    formula = y ~ x,
    se = TRUE,
    linewidth = 1.2
  ) +
  
  scale_colour_manual(values = cline_colors) +
  
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 5),
    expand = expansion(mult = 0.04)
  ) +
  
  facet_wrap(
    ~ Species,
    ncol = 2,
    scales = "free_x"
  ) +
  
  labs(
    x = "Latitude (°N)",
    y = "Mimic relative abundance"
  ) +
  
  cline_theme

print(p_latitude)


# LONGITUDINAL CLINES
p_longitude <- ggplot(
  cline_data,
  aes(
    x = lon,
    y = proportion,
    colour = Species
  )
) +
  
  geom_point(
    size = 1.8,
    alpha = 0.25,
    position = position_jitter(
      width = 0.25,
      height = 0.008
    )
  ) +
  
  geom_smooth(
    method = "glm",
    method.args = list(
      family = quasibinomial(link = "logit")
    ),
    formula = y ~ x,
    se = TRUE,
    linewidth = 1.2
  ) +
  
  scale_colour_manual(values = cline_colors) +
  
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 5),
    expand = expansion(mult = 0.04)
  ) +
  
  facet_wrap(
    ~ Species,
    ncol = 2,
    scales = "free_x"
  ) +
  
  labs(
    x = "Longitude (°W)",
    y = "Mimic relative abundance"
  ) +
  
  cline_theme

print(p_longitude)
## save figures
ggsave(
  "02_RelativeAbundance/Figure_Latitudinal_Clines.pdf",
  p_latitude,
  width = 12,
  height = 9
)

ggsave(
  "02_RelativeAbundance/Figure_Longitudinal_Clines.pdf",
  p_longitude,
  width = 12,
  height = 9
)