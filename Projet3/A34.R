train_df <- readRDS("train_df.RDS")
dataset <- readRDS("nsFilteredVector.rds") # Only the labels of the probeset to keep
dataset <- subset(train_df, select=c(names(dataset), "labels")) # the datas of the probeset to keep

differential_selection = function(data, target, alpha){
  subset1 <- subset(data, data[[target]]=="Glioblastoma")
  subset2 <- subset(data, data[[target]]=="No tumor")
  p_values <- c()
  for (colname in setdiff(colnames(subset1), target)) {
    valeur <- t.test(subset1[[colname]], subset2[[colname]])
    p_values[colname] <- valeur$p.value
  }
  corrected_p <- sort(p_values[p_values < alpha]) # Attention on modifie ce que l'on retourne
  return(corrected_p)
}

p_values <- differential_selection(dataset, "labels", 0.05)
saveRDS(p_values, "p_valuesA33.rds")
smallest <- p_values[1:50]
saveRDS(smallest, "50smallest.rds")

correct = function(data, target, alpha, method){
  subset1 <- subset(data, data[[target]]=="Glioblastoma")
  subset2 <- subset(data, data[[target]]=="No tumor")
  p_values <- c()
  for (colname in setdiff(colnames(subset1), target)) {
    valeur <- t.test(subset1[[colname]], subset2[[colname]])
    p_values[colname] <- valeur$p.value
  }
  p_values <- p.adjust(p_values, method=method)
  corrected_p <- sort(p_values[p_values < alpha])
  return(corrected_p)
}


Q2 <- correct(dataset, 'labels', 0.05, 'bonferroni')
saveRDS(Q2, "A34Q2.rds")
Q3 <- correct(dataset, 'labels', 0.05, 'fdr')
saveRDS(Q3, "A34Q3.rds")














