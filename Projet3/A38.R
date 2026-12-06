if (!requireNamespace("LiblineaR", quietly = TRUE)) {
  install.packages("LiblineaR", repos = "https://cloud.r-project.org")
}
library(LiblineaR)

train_df <- readRDS("Projet3\\train_df.rds")
ns_filtered <- readRDS("Projet3\\nsFilteredVector.rds")
kept_probesets <- names(ns_filtered)
X_train <- train_df[, kept_probesets]
y_train <- as.factor(train_df$labels)
X_train_scaled <- scale(X_train, center = TRUE, scale = TRUE)

set.seed(42)
model <- LiblineaR(data = X_train_scaled, target = y_train, type = 2)

saveRDS(model, "Projet3\\svm_model.rds")
saveRDS(X_train_scaled, "Projet3\\X_train_scaled.rds")
weights_all <- model$W[1, ]
weights_probesets <- weights_all[names(weights_all) != "Bias"]

abs_weights <- abs(weights_probesets)
top10_weights <- sort(abs_weights, decreasing = TRUE)[1:10]
top10_names <- names(top10_weights)
subset_glio <- subset(train_df, labels == "Glioblastoma")
subset_norm <- subset(train_df, labels == "No tumor")
p_values <- numeric(length(kept_probesets))
names(p_values) <- kept_probesets

for (colname in kept_probesets) {
  p_values[colname] <- t.test(subset_glio[[colname]], subset_norm[[colname]])$p.value
}

p_ranks <- rank(p_values, ties.method = "min")
result_df <- data.frame(
  Weight = as.numeric(top10_weights),
  Rank = as.integer(p_ranks[top10_names]),
  row.names = top10_names
)

print(result_df)
saveRDS(result_df, "Projet3\\A38Q1.rds")