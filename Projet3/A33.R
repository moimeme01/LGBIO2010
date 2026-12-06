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
  return(sum(p_values < alpha))
}

result <- differential_selection(dataset, 'labels', 0.05)
print(result)
