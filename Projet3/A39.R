library(LiblineaR)

test_df <- readRDS("Projet3\\test_df.rds")
ns_filtered <- readRDS("Projet3\\nsFilteredVector.rds")
model <- readRDS("Projet3\\svm_model.rds")
X_train_scaled <- readRDS("Projet3\\X_train_scaled.rds")
kept_probesets <- names(ns_filtered)

X_test <- test_df[, kept_probesets]
X_test_scaled <- scale(
  X_test,
  center = attr(X_train_scaled, "scaled:center"),
  scale  = attr(X_train_scaled, "scaled:scale")
)

pred_res <- predict(model, X_test_scaled)
levels_order <- c("Glioblastoma", "No tumor")
prediction <- factor(pred_res$predictions, levels = levels_order)
truth      <- factor(test_df$labels, levels = levels_order)

#q1
conf_mat <- table(prediction, truth)
print(conf_mat)
saveRDS(conf_mat, "Projet3\\A39Q1.rds")

#q2
classification_accuracy = function(confusion_matrix){
  return(sum(diag(confusion_matrix)) / sum(confusion_matrix))
}

#q3
acc <- classification_accuracy(conf_mat)
cat("Classification accuracy sur le test set :", acc, "\n")