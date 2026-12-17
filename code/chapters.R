# The executable chunks in analysis/ are also the batch analysis source.
# Setup and display-only chunks use purl=FALSE so they run only in the reader.
chapter <- function(number, envir = parent.frame()) {
  path <- Sys.glob(sprintf("analysis/%02d_*.qmd", number))
  stopifnot(length(path) == 1L)
  script <- tempfile(fileext = ".R")
  on.exit(unlink(script))
  knitr::purl(path, output = script, documentation = 0, quiet = TRUE)
  sys.source(script, envir = envir)
  invisible(NULL)
}
