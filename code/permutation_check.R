# Reuse only an identical analysis, including row order, seed, code and software.
permutation_check <- function(bs, m_bs, refresh = FALSE) {
  key <- digest::digest(list(as.data.frame(bs[c("mID","Tx","GT","Sex","bs_marks","bs_exposure")]),
    coef(m_bs), readLines("code/permutation.R"), RNGkind(), R.version.string,
    packageVersion("MASS"), packageVersion("dplyr")))
  file <- "results/permutation.rds"
  if (!refresh && file.exists(file)) {
    cached <- readRDS(file)
    if (identical(cached$key, key)) return(cached$result)
  }
  source("code/permutation.R", local = TRUE)
  saveRDS(list(key = key, result = permutation_summary), file)
  permutation_summary
}
