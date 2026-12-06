if (!requireNamespace("gplots", quietly = TRUE)) {
  install.packages("gplots", repos = "https://cloud.r-project.org")
}
library(gplots)

train_df <- readRDS("Projet3\\train_df.rds")
top50_pvals <- readRDS("Projet3\\50smallest.rds")
top50_names <- names(top50_pvals)
mat_top50 <- as.matrix(train_df[, top50_names])

#rouge pour Glioblastoma, Bleu (ou Vert) pour No tumor
patient_colors <- ifelse(train_df$labels == "Glioblastoma", "firebrick", "dodgerblue")

png("heatmap_top50.png", width = 1200, height = 1000, res = 130)

heatmap.2(
  mat_top50,
  scale = "column",
  col = colorRampPalette(c("green", "black", "red"))(75),
  RowSideColors = patient_colors,
  trace = "none",
  dendrogram = "both",
  margins = c(8, 8),
  cexRow = 0.6,
  cexCol = 0.7,
  main = "Heatmap of Top 50 Differentially Expressed Probesets",
  xlab = "Probesets (Top 50)",
  ylab = "Patients",
  key.title = "Z-score",
  key.xlab = "Scaled Expression"
)

legend(
  "topright",
  legend = c("Glioblastoma", "No tumor"),
  col = c("firebrick", "dodgerblue"),
  pch = 15,
  pt.cex = 1.5,
  bty = "n",
  cex = 0.9
)

dev.off()