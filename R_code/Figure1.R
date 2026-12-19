Fig.1 Salmonella prevelance and serovars distribution across retail poultry products. 

library(ggplot2)
library(openxlsx)
library(dplyr)
library(tidyr)
library(ggalluvial)
library(viridis)

sal <- read.xlsx( "/Users/anna/Desktop/sample_info.xlsx", colNames=TRUE,rowNames = TRUE)
# Convert columns to factors
data <- sal %>%
  mutate(
    Tissue = as.factor(Tissue),
    Sal = as.factor(Sal_PCR),
    Sequencing = as.factor(Sequenced)
  )

# Count isolates for each combination
plot_data <- data %>%
  group_by(
    Tissue,
    Sal,
    Sequenced
  ) %>%
  summarise(n = n(), .groups = "drop")

# Generate alluvial plot
plot <- ggplot(
  plot_data,
  aes(
    y = n,
    axis1 = Tissue,
    axis2 = Sal,
    axis3 = Sequenced
  )
) +
  geom_alluvium(
    aes(fill = Sequenced),
    width = 1/10,
    alpha = 0.8,
    colour = "white",
    linewidth = 0.2,
    knot.pos = 0.5,
  ) +
  geom_stratum(
    width = 0.25,
    fill = "grey95",
    color = "grey30",
    linewidth = 0.4
  ) +
  geom_text(
    stat = "stratum",
    aes(label = after_stat(stratum)),
    size = 3
  ) +
  scale_x_discrete(
    limits = c(
      "Tissue",
      "Sal",
      "Sequenced"
    ),
    expand = c(0.08, 0.08)
  ) +
  scale_fill_manual(
    values = c(
      "Salmonella" = "pink",
      "not_sequenced" = "gray",
      "other" = "lightblue"
    )
  ) +
  labs(
    title = "salmonella sequencing",
    y = "Salmonella Samples",
    x = NULL,
    fill = "Sal"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(
      face = "bold",
      size = 11
    ),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    legend.position = "right"
  )

# Save figure
ggsave(plot, file="/Users/anna/Desktop/alluvial.pdf",width = 12,height = 7)

