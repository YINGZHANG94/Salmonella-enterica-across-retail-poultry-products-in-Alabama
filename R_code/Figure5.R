library(tidyverse)
library(ggforce)
library(ComplexHeatmap)
library(circlize)

 
# 1. Read Panaroo gene presence/absence data
mat <- read.xlsx( "/Users/anna/Desktop/gene_presence_absence.xlsx",colNames=TRUE,rowNames = TRUE)
sample <- read.xlsx( "/Users/anna/Desktop/sample.xlsx",colNames=TRUE,rowNames = FALSE)

# 2.  gene frequency
gene_frequency <- rowSums(mat)
n_isolates <- ncol(mat)

core_genes <- sum(gene_frequency == n_isolates)

accessory_genes <- sum(
  gene_frequency > 0 &
    gene_frequency < n_isolates
)

unique_genes <- colSums(
  mat[gene_frequency == 1, , drop = FALSE]
)

# 3.  heatmap for accessory_genes
heatmap_anno <- HeatmapAnnotation(
  Serovar = sample$Serovar,
  Tissue = sample$Type,
  Source = sample$Source
)

heatmap <- Heatmap(
  accessory_mat,
  name = "Presence/Absence",
  col = c(
    "0" = "white",
    "1" = "#2878B5"
  ),
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  clustering_distance_rows = "binary",
  clustering_method_rows = "complete",
  show_row_names = FALSE,
  show_column_names = TRUE,
  column_names_rot = 45,
  top_annotation = heatmap_anno,
  border = TRUE,
  rect_gp = gpar(col = NA),
  heatmap_legend_param = list(
    at = c(0, 1),
    labels = c("Absent", "Present")
  )
)

# Display heatmap
draw(ht)
pdf( "/Users/anna/Desktop/Salmonella_accessory_gene_heatmap1.pdf", width = 12, height = 10)
draw(ht)
dev.off()



# 4.  Flower plot
# Prepare petal positions
n <- n_isolates

flower_data <- data.frame(
  Isolate = colnames(mat),
  Unique = unique_genes
) %>%
  mutate(
    angle = seq(0, 2 * pi, length.out = n + 1)[1:n],
    radius = 3.6,
    x0 = radius * cos(angle),
    y0 = radius * sin(angle),
    a = 1.65,
    b = 0.55,
    rotation = angle * 180 / pi,
    label_angle = ifelse(
      rotation > 90 & rotation < 270,
      rotation - 180,
      rotation
    ),
    label = paste0(Isolate, "\nn=", Unique)
  )

# Create flower plot
Plot <- ggplot() +
  geom_ellipse(
    data = flower_data,
    aes(
      x0 = x0,
      y0 = y0,
      a = a,
      b = b,
      angle = angle,
      fill = Isolate
    ),
    color = "white",
    linewidth = 0.5
  ) +
  geom_text(
    data = flower_data,
    aes(
      x = x0,
      y = y0,
      label = label,
      angle = label_angle
    ),
    size = 3.2
  ) +
  geom_circle(
    aes(x0 = 0, y0 = 0, r = 2.25),
    fill = "#F6CFE5",
    color = NA
  ) +
  geom_circle(
    aes(x0 = 0, y0 = 0, r = 0.7),
    fill = "#C9DDF8",
    color = NA
  ) +
  annotate(
    "text",
    x = 0,
    y = 0.55,
    label = paste0(
      "Accessory genes\n",
      accessory_genes
    ),
    size = 5,
    fontface = "bold"
  ) +
  annotate(
    "text",
    x = 0,
    y = -0.05,
    label = paste0(
      "Core genes\n",
      core_genes
    ),
    size = 4.5,
    fontface = "bold"
  ) +
  scale_fill_viridis_d(option = "turbo") +
  
  coord_fixed(
    xlim = c(-5.8, 5.8),
    ylim = c(-5.8, 5.8),
    clip = "off"
  ) +
  
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(15, 15, 15, 15)
  )

# Export
ggsave(Plot, "Salmonella_pangenome_flower.pdf", width = 12, height = 12)
