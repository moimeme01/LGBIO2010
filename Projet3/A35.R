if (!requireNamespace("gplots", quietly = TRUE)) {
  install.packages("gplots", repos = "https://cloud.r-project.org")
}
library(gplots)

# 1. Chargement des données sauvegardées précédemment
train_df <- readRDS("Projet3\\train_df.rds")
top50_pvals <- readRDS("Projet3\\50smallest.rds")
top50_names <- names(top50_pvals)

# 2. Extraction de la matrice des 50 probesets (patients en lignes, sondes en colonnes)
mat_top50 <- as.matrix(train_df[, top50_names])

# 3. Code couleur pour la condition de chaque patient
# Rouge pour Glioblastoma, Bleu (ou Vert) pour No tumor
patient_colors <- ifelse(train_df$labels == "Glioblastoma", "firebrick", "dodgerblue")

# 4. Export en PNG (haute résolution, lisible, < 1 Mo)
png("heatmap_top50.png", width = 1200, height = 1000, res = 130)

heatmap.2(
  mat_top50,
  scale = "column",                         # Centrage-réduction par probeset (z-score)
  col = colorRampPalette(c("green", "black", "red"))(75), # Palette classique expression génique
  RowSideColors = patient_colors,           # Barre latérale indiquant le diagnostic
  trace = "none",                           # Supprime les lignes cyan parasites
  dendrogram = "both",                      # Clustering hiérarchique lignes et colonnes
  margins = c(8, 8),                        # Marges pour éviter que les noms soient coupés
  cexRow = 0.6,                             # Taille police patients
  cexCol = 0.7,                             # Taille police probesets
  main = "Heatmap of Top 50 Differentially Expressed Probesets",
  xlab = "Probesets (Top 50)",
  ylab = "Patients",
  key.title = "Z-score",
  key.xlab = "Scaled Expression"
)

# Ajout de la légende pour les couleurs des conditions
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