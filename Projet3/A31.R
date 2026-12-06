test_df <- read.csv("test.csv.bz2", header = TRUE, sep = ",", row.names = 1)
train_df <- read.csv("train.csv.bz2", header = TRUE, sep = ",", row.names = 1)

saveRDS(test_df, "test_df.rds")
saveRDS(train_df, "train_df.rds")

dimension <- dim(train_df)
saveRDS(dimension, "dimension_train.rds")
