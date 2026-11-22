library(ape)

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) > 0) {
  script_path <- sub("^--file=", "", file_arg[1])
  if (file.exists(script_path)) {
    setwd(dirname(normalizePath(script_path)))
  }
}

rds_candidates <- unique(c(
  "relative_frequencies.rds",
  list.files(path = c(".", ".."), pattern = "^relative_frequencies\\.rds$", recursive = TRUE, full.names = TRUE)
))
rds_candidates <- rds_candidates[file.exists(rds_candidates)]

if (length(rds_candidates) == 0) {
  stop("Cannot find 'relative_frequencies.rds'. Make sure task [A2.4] has been run.")
}
message("Loading matrix from: ", normalizePath(rds_candidates[1]))

freq2dist <- function(freq, nbStates) {
  ratio <- (nbStates - 1) / nbStates
  return(-ratio * log(1 - freq / ratio) + 0)
}

rel_freq_mat <- readRDS(rds_candidates[1])
jc_mat <- freq2dist(rel_freq_mat, nbStates = 4)
jc_dist <- as.dist(jc_mat)

hc_upgma <- hclust(jc_dist, method = "average")
tree_upgma <- as.phylo(hc_upgma)

plot(tree_upgma, main = "UPGMA Phylogenetic Tree (JC Model)", cex = 0.6)
saveRDS(tree_upgma, file = "tree_upgma.rds")

tree_nj <- nj(jc_dist)

plot(tree_nj, main = "Neighbor Joining Phylogenetic Tree (JC Model)", cex = 0.6)
saveRDS(tree_nj, file = "tree_nj.rds")


stopifnot(
  inherits(tree_upgma, "phylo"),
  inherits(tree_nj, "phylo"),
  identical(sort(tree_upgma$tip.label), sort(rownames(jc_mat))),
  identical(sort(tree_nj$tip.label), sort(rownames(jc_mat)))
)

cat("Question 1 (UPGMA) file ready:           ", normalizePath("tree_upgma.rds"), "\n")
cat("Question 2 (Neighbor Joining) file ready:", normalizePath("tree_nj.rds"), "\n")

library(ape)

tree <- readRDS("./Projet2/tree_upgma.rds")

print(tree)
head(tree$tip.label)

plot(tree, main = "UPGMA Tree", cex = 0.6)