# 1.  Import data
virulence <- read.xlsx( "/Users/anna/Desktop/virulence.xlsx",colNames=TRUE,rowNames = FALSE)

# 2.  Change data format
virulence$seqID <- factor(
  virulence$seqID,
  levels = unique(virulence$seqID)
)

Plot_data <- virulence %>%
  distinct(Element.symbol, seqID) %>%
  mutate(Presence = 1) %>%
  complete(
    Element.symbol,
    seqID,
    fill = list(Presence = 0)
  )

# 3.  heatmap
vir_heatmap <- ggplot(Plot_data, aes(x = seqID,
                                    y = Element.symbol,
                                    fill = factor(Presence))) +
  geom_tile(color = "gray", linewidth = 0.3) +
  scale_fill_manual(
    values = c("0" = "white", "1" = "#0064D9"),
    labels = c("0" = "Absent", "1" = "Present"),
    name = "AMR determinant"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 8),
    theme(panel.background = element_rect(fill="transparent",colour = "black",linewidth = 1))
  )

# Save
ggsave(vir_heatmap,file="/Users/anna/Desktop/heatmap_virulence.pdf",width = 10,height = 10)
