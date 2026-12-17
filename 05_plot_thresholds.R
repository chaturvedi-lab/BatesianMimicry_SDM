library(readxl)
library(tidyverse)

# 1. Extract species names cleanly from row 1
header_row <- read_excel("thresholds.xlsx", n_max = 1, col_names = FALSE)
species <- header_row %>%
  unlist(use.names = FALSE) %>%
  na.omit() %>%
  trimws() %>%
  as.character()

# 2. Read the data starting at row 2
raw <- read_excel("thresholds.xlsx", skip = 1)

# 3. Assign clean column names
metrics <- rep(c("Present", "Future", "Change"), times = length(species))
colnames(raw) <- c("Variable", paste(rep(species, each = 3), metrics, sep = "_"))

# 4. Reshape into tidy long format & relabel panels
df_long <- raw %>%
  pivot_longer(-Variable, names_to = c("Species", "Metric"), names_sep = "_") %>%
  pivot_wider(names_from = Metric, values_from = value) %>%
  mutate(
    Species = factor(Species, levels = rev(species)),
    Variable = trimws(Variable),
    Variable = case_when(
      grepl("minimum temperature", Variable, ignore.case = TRUE) ~ "A) Minimum temperature",
      grepl("maximum temperature", Variable, ignore.case = TRUE) ~ "B) Maximum temperature",
      grepl("precipitation", Variable, ignore.case = TRUE) ~ "C) Precipitation",
      grepl("interact", Variable, ignore.case = TRUE) ~ "D) Minimum temp x precipitation",
      TRUE ~ Variable
    ),
    Variable = factor(Variable, levels = c(
      "A) Minimum temperature",
      "B) Maximum temperature",
      "C) Precipitation",
      "D) Minimum temp x precipitation"
    )),
    Change_label = sprintf("%.2f", Change)
  )


# 5. Create Faceted Dumbbell Plot in Base R (No Grid Lines)
cairo_pdf("thresholds_plot_base.pdf", width = 10, height = 8, family = "Arial")

# Set up 2x2 grid + a narrow 3rd column on the right for the legend
layout(matrix(c(1, 2, 5,
                3, 4, 5), nrow = 2, byrow = TRUE),
       widths = c(1, 1, 0.35))

# Set outer margins for shared X-axis title and inner margins for panel spacing
par(oma = c(4, 9, 1, 1), mar = c(2, 1.5, 2.5, 1), las = 1)

panels <- levels(df_long$Variable)
n_sp   <- length(levels(df_long$Species))

for (i in seq_along(panels)) {
  sub <- df_long[df_long$Variable == panels[i], ]
  sub <- sub[order(sub$Species), ] # Ensure row order matches factor levels
  y_pos <- as.numeric(sub$Species)
  
  # Initialize empty plot canvas
  plot(NA,
       xlim = c(0.15, 1.05),
       ylim = c(0.5, n_sp + 0.5),
       xaxt = "n", yaxt = "n",
       xlab = "", ylab = "",
       bty = "o") # Draws the black panel border
  
  # Left-aligned panel header (strip text)
  mtext(panels[i], side = 3, line = 0.6, adj = 0, cex = 0.95)
  
  # Y-axis italic species labels (only on left column panels 1 and 3)
  if (i %in% c(1, 3)) {
    axis(2, at = 1:n_sp, labels = levels(df_long$Species),
         font = 3, tick = FALSE, cex.axis = 1.2)
  }
  
  # X-axis ticks (only on bottom row panels 3 and 4)
  if (i %in% c(3, 4)) {
    axis(1, at = seq(0.2, 1.0, 0.2), cex.axis = 0.95)
  }
  
  # Dumbbell segments
  segments(x0 = sub$Future, y0 = y_pos,
           x1 = sub$Present, y1 = y_pos,
           col = "grey70", lwd = 3)
  
  # Present and Future points
  points(sub$Present, y_pos, pch = 16, col = "black", cex = 2)
  points(sub$Future,  y_pos, pch = 16, col = "royalblue", cex = 2)
  
  # Change text labels above the midpoint
  text(x = (sub$Present + sub$Future) / 2,
       y = y_pos,
       labels = sub$Change_label,
       pos = 3, offset = 0.4, cex = 0.8, col = "grey30")
}

# Shared X-axis label across the bottom of the two plot columns
mtext("Proportion of suitable habitat", side = 1, outer = TRUE, line = 2, at = 0.43, cex = 1.5)

# 6. Draw the Legend in panel 5 (right column)
par(mar = c(0, 0, 2.5, 0))
plot.new()
legend("topleft",
       title = "Time Period",
       legend = c("Present", "Future"),
       col = c("black", "royalblue"),
       pch = 16,
       pt.cex = 1.5,
       bty = "n",
       cex = 1.5,
       title.adj = 0)

dev.off()
