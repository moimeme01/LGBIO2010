library(ape)


args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) > 0) {
  script_path <- sub("^--file=", "", file_arg[1])
  if (file.exists(script_path)) {
    setwd(dirname(normalizePath(script_path)))
  }
}

freq2dist <- function(freq, nbStates) {
  ratio <- (nbStates - 1) / nbStates
  return(-ratio * log(1 - freq / ratio) + 0)
}

rel_freq_mat <- readRDS("../relative_frequencies.rds")
jc_mat <- freq2dist(rel_freq_mat, nbStates = 4)

tree_upgma <- readRDS("./tree_upgma.rds")
tree_nj <- readRDS("./tree_nj.rds")

sars2_names <- setdiff(rownames(jc_mat), c("Y10051.1", "CY125943.1", "A22884.1"))

upgma_mat <- cophenetic.phylo(tree_upgma)[sars2_names, sars2_names]
nj_mat <- cophenetic.phylo(tree_nj)[sars2_names, sars2_names]
orig_mat <- jc_mat[sars2_names, sars2_names]

stopifnot(
  identical(rownames(orig_mat), rownames(upgma_mat)),
  identical(rownames(orig_mat), rownames(nj_mat))
)

correctDist <- as.vector(orig_mat)
upgmaDist <- as.vector(upgma_mat)
njDist <- as.vector(nj_mat)

cor_upgma <- cor(correctDist, upgmaDist)
cor_nj <- cor(correctDist, njDist)

cat("Correlation (Original JC vs UPGMA):           ", cor_upgma, "\n")
cat("Correlation (Original JC vs Neighbor Joining):", cor_nj, "\n")

n_pts <- length(correctDist)
plot(
  x = c(correctDist, correctDist),
  y = c(upgmaDist, njDist),
  xlab = "Distance (JC corrected relative frequency of substitutions from an alignment)",
  ylab = "Distance (observed in a tree)",
  col = c(rep("red", n_pts), rep("blue", n_pts)),
  cex = 0.5,
  main = "Which approach best represents the sequence distances?"
)
legend(
  "bottomright",
  inset = 0.05,
  title = "Method",
  c("UPGMA", "NJ"),
  fill = c("red", "blue"),
  horiz = TRUE
)
abline(lm(upgmaDist ~ correctDist), col = "red")
abline(lm(njDist ~ correctDist), col = "blue")