# Optional positional arguments specify the data root and output directory.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && args[1] != ".") {
  Sys.setenv(PKO_TABULAR_DIR = args[1])
}
out <- if (length(args) > 1) args[2] else "results/cross_tissue_output"

source("code/setup.R")
chapter(5)

master_hash <- tools::md5sum(dpath("per_animal_master.csv"))
writeLines(
  c(paste("Source MD5:", master_hash), capture.output(sessionInfo())),
  file.path(out, "provenance.txt")
)
