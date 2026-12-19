library(ggplot2)
library(openxlsx)
library(grid) 
library(dplyr)


# 1.  Import files
AMR<- read.xlsx( "/Users/anna/Desktop/AST_AMR.xlsx",sheet="AMR", colNames=TRUE,rowNames = FALSE)
AST<- read.xlsx( "/Users/anna/Desktop/AST_AMR.xlsx",sheet="AST", colNames=TRUE,rowNames = FALSE)

# 2.  Change data format
AMR <- AMR %>%
  rename(seq_ID = seqID) %>%
  distinct(seq_ID, Element)

ast_long <- AST %>%
  pivot_longer(
    cols = -seq_ID,
    names_to = "feature",
    values_to = "result"
  ) %>%
  mutate(type = "AST")

# 3. Generate presence/absence data for AMR genes
all_isolates <- unique(AST$seq_ID)
all_genes <- sort(unique(AMR$Element))

amr_long <- expand_grid(
  seq_ID = all_isolates,
  Element = all_genes
) %>%
  left_join(
    AMR %>% mutate(present = "Present"),
    by = c("seq_ID", "Element")
  ) %>%
  mutate(
    feature = Element,
    result = if_else(is.na(present), "Absent", "Present"),
    type = "AMR genes"
  ) %>%
  select(seq_ID, feature, result, type)

# 4. Combine both datasets
plot_data <- bind_rows(
  ast_long,
  amr_long
)

# 5. Set isolate order
isolate_order <- rev(unique(AST$seq_ID))

plot_data <- plot_data %>%
  mutate(
    seq_ID = factor(seq_ID, levels = isolate_order),
    type = factor(type, levels = c("AST", "AMR genes"))
  )

# 6. Draw heatmap
plot <- ggplot(
  plot_data,
  aes(x = feature, y = seq_ID, fill = result)
) +
  geom_tile(
    color = "white",
    linewidth = 0.3
  ) +
  facet_grid(
    . ~ type,
    scales = "free_x",
    space = "free_x",
    switch = "x"
  ) +
  scale_fill_manual(
    values = c(
      "R" = "#B45A63",
      "I" = "#E5BD70",
      "S" = "#829B79",
      "Present" = "#8DB8D8",
      "Absent" = "#F0F0F0"
    ),
    name = "Result"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Antimicrobial Resistance Profiles of Salmonella Isolates"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1,
      color = "black",
      size = 9
    ),
    axis.text.y = element_text(
      color = "black",
      size = 8
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    strip.placement = "outside",
    strip.background = element_blank(),
    panel.grid = element_blank(),
    panel.spacing.x = unit(0.8, "lines"),
    legend.position = "right",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

# 7. Save
ggsave(plot,file="/Users/anna/Desktop/heatmap_resistence.pdf", width = 16, height = 9)
