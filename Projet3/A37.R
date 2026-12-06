train_df <- readRDS("Projet3\\train_df.rds")
ns_filtered <- readRDS("Projet3\\nsFilteredVector.rds")
fdr_sig <- readRDS("Projet3\\A34Q3.rds") # Sondes significatives après correction FDR (alpha = 0.05)

kept_probesets <- names(ns_filtered)
dataset <- subset(train_df, select = c(kept_probesets, "labels"))
subset_glio <- subset(dataset, labels == "Glioblastoma")
subset_norm <- subset(dataset, labels == "No tumor")

all_pvals <- numeric(length(kept_probesets))
names(all_pvals) <- kept_probesets

for (colname in kept_probesets) {
  all_pvals[colname] <- t.test(subset_glio[[colname]], subset_norm[[colname]])$p.value
}

#tri par p-value décroissante :[1] = la - discriminante ; [2] = la 2e - discriminante
sorted_desc <- sort(all_pvals, decreasing = TRUE)
least2_names <- names(sorted_desc)[1:2]

least1 <- least2_names[1]
least2 <- least2_names[2]

cat("Sonde la - discriminante (X-axis) :", least1, "(p-value =", sorted_desc[1], ")\n")
cat("2e sonde la - discriminante (Y-axis) :", least2, "(p-value =", sorted_desc[2], ")\n")

#q1
patient_colors <- ifelse(train_df$labels == "Glioblastoma", "firebrick", "dodgerblue")
patient_pch    <- ifelse(train_df$labels == "Glioblastoma", 16, 17)

png("A37_scatter_least2.png", width = 900, height = 750, res = 120)

plot(
  x = train_df[[least1]],
  y = train_df[[least2]],
  col = patient_colors,
  pch = patient_pch,
  cex = 1.2,
  xlab = least1,
  ylab = least2,
  main = paste("2-D Distribution of Least 2 Discriminative Probesets:", least1, "vs", least2)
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
status_vec_least <- numeric(2)
names(status_vec_least) <- least2_names

for (g in least2_names) {
  if (!(g %in% names(fdr_sig))) {
    status_vec_least[g] <- 0
  } else {
    mean_glio <- mean(train_df[train_df$labels == "Glioblastoma", g])
    mean_norm <- mean(train_df[train_df$labels == "No tumor", g])
    status_vec_least[g] <- ifelse(mean_glio > mean_norm, 1, -1)
  }
}

print(status_vec_least)
saveRDS(status_vec_least, "Projet3\\A37Q2.rds")