library(tidyverse)

train_df <- readRDS("train_df.RDS")
dataset <- subset(train_df, select = -labels)

#ns_filtering: R function identifying the probesets with largest variance kept after non-specific filtering
#
#args:
#   df: a data frame with rows corresponding to patients and columns corresponding to probesets.
#   kept: a floating-point value corresponding to the fraction or percentage of probesets that are kept (typically 0.25) (if the number of probesets to keep is not an integer, round the number of probesets to keep),
#
#returns:
# a vector of the variance of kept probesets:
#   values are sorted by decreasing variance,
#   variance values are named after the associated probesets names,
#   the vector contains variances of probesets that are kept after non-specific filtering.
#


ns_filtering = function(df, kept){
  variance <- apply(df, 2, var)
  orderedVar <- variance[order(variance, decreasing = TRUE)]
  longueur = length(variance)
  max_len = round(longueur * kept)
  result <- orderedVar[1:max_len] #Keep the values from 1 to max_len included
  result
}

result <- ns_filtering(dataset, 0.25)
print(result)
saveRDS(result, "nsFilteredVector.rds")


















