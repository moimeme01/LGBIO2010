train_df <- readRDS("Projet3\\train_df.rds")
top50_pvals <- readRDS("Projet3\\50smallest.rds") # Trié par p-value non corrigée croissante
fdr_sig <- readRDS("Projet3\\A34Q3.rds")          # Sondes significatives après correction FDR (alpha = 0.05)

#2 sondes the most discriminative 
top2_names <- names(top50_pvals)[1:2]
gene1 <- top2_names[1] # Sur l'axe X
gene2 <- top2_names[2] # Sur l'axe Y

cat("Sonde #1 (X-axis) :", gene1, "\n")
cat("Sonde #2 (Y-axis) :", gene2, "\n")

patient_colors <- ifelse(train_df$labels == "Glioblastoma", "firebrick", "dodgerblue")
patient_pch    <- ifelse(train_df$labels == "Glioblastoma", 16, 17) # Cercle vs Triangle pour encore plus de lisibilité

png("A36_scatter_top2.png", width = 900, height = 750, res = 120)

plot(
  x = train_df[[gene1]],
  y = train_df[[gene2]],
  col = patient_colors,
  pch = patient_pch,
  cex = 1.2,
  xlab = gene1,
  ylab = gene2,
  main = paste("2-D Distribution of Top 2 Discriminative Probesets:", gene1, "vs", gene2)
)

grid(col = "lightgray", lty = "dotted")

legend(
  "topright",
  legend = c("Glioblastoma", "No tumor"),
  col = c("firebrick", "dodgerblue"),
  pch = c(16, 17),
  pt.cex = 1.2,
  bg = "white"
)

dev.off()

#q2
status_vec <- numeric(2)
names(status_vec) <- top2_names

for (g in top2_names) {
  if (!(g %in% names(fdr_sig))) {
    # Non significatif après correction FDR à 5%
    status_vec[g] <- 0
  } else {
    mean_glio <- mean(train_df[train_df$labels == "Glioblastoma", g])
    mean_norm <- mean(train_df[train_df$labels == "No tumor", g])
    status_vec[g] <- ifelse(mean_glio > mean_norm, 1, -1)
  }
}

print(status_vec)
saveRDS(status_vec, "Projet3\\A36Q2.rds")