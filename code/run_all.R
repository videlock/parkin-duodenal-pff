# RStudio: open PKO.Rproj and run source("code/run_all.R").
# Terminal: Rscript code/run_all.R
# Use separate R sessions so objects, attached packages and arguments cannot
# leak from one analysis into the next. All input files remain read-only.
run_pko <- function() {
  cli <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(cli) && basename(sub("^--file=", "", cli[1])) == "run_all.R") {
    script <- normalizePath(sub("^--file=", "", cli[1]), mustWork = TRUE)
    old <- setwd(dirname(dirname(script)))
    on.exit(setwd(old), add = TRUE)
  }
  if (!file.exists("code/inputs.R"))
    stop('Open PKO.Rproj and run source("code/run_all.R") from the folder containing code/.')
  source("code/inputs.R", local = TRUE)
  root <- tabular_dir()
  required_inputs(root)
  message("Using Figshare tables in ", root)
  pkgs <- c("MASS", "tidyverse", "emmeans", "car", "ggbeeswarm",
            "cowplot", "jsonlite", "digest", "png", "knitr")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Run this in R, then rerun the analysis:\ninstall.packages(c(",
      paste(sprintf('"%s"', missing), collapse = ", "), "))", call. = FALSE)
  if (!capabilities("cairo")) stop("This figure requires an R build with Cairo PDF support.")
  dir.create("results", showWarnings = FALSE)
  run_script <- function(script) {
    log <- file.path("results", paste0(script, ".log"))
    message("Running ", script, ".R. See ", log)
    status <- system2(file.path(R.home("bin"), "Rscript"),
                      c("--vanilla", file.path("code", paste0(script, ".R"))),
                      stdout = log, stderr = log)
    lines <- readLines(log, warn = FALSE)
    if (status != 0L) stop(script, " failed. See ", log, "\n",
                           paste(tail(lines, 12), collapse = "\n"), call. = FALSE)
    if (script == "main_analysis" && any(grepl("Caution: the subset", lines, fixed = TRUE)))
      message("A subset sensitivity fit did not converge. See the batch analyses in ", log)
    if (script == "figure_layout") message(paste(lines, collapse = "\n"))
    if (script == "manuscript_checks") message(tail(lines, 1))
  }
  message("The main analysis includes 20,000 permutations and can take several minutes.")
  run_script("main_analysis")
  run_script("manuscript_checks")
  run_script("cross_tissue_analysis")

  # Reuse supplied crops. The optional Python step never blocks the numerical run.
  sections <- file.path(dirname(root), "brainstem_pS129_sections")
  crops <- list.files("images/figure_crops", pattern = "(_wb|bar50um)\\.png$")
  if (!length(crops) && file.exists(file.path(sections, "image_manifest.csv")) &&
      requireNamespace("magick", quietly = TRUE)) {
    python <- Sys.getenv("PKO_PYTHON", unset = Sys.which("python3"))
    if (nzchar(python)) {
      message("Rebuilding the five representative images from section TIFFs.")
      status <- tryCatch(
        system2(python, c("code/recrop_representative_dmv_figshare.py", shQuote(sections)),
                stdout = "results/recrop.log", stderr = "results/recrop.log"),
        error = function(e) {
          writeLines(conditionMessage(e), "results/recrop.log")
          1L
        }
      )
      if (status != 0L) message("Optional recrop skipped or incomplete. See results/recrop.log.")
    } else message("Python 3 was not found. Continuing without image reconstruction.")
  }
  run_script("figure_layout")
  quarto <- Sys.which("quarto")
  if (nzchar(quarto) && Sys.getenv("PKO_REPORTS", "yes") != "no") {
    message("Rendering analysis reports and supplement. See results/reports.log")
    status <- system2(quarto, "render", stdout = "results/reports.log", stderr = "results/reports.log")
    if (status != 0L) stop("Quarto rendering failed. See results/reports.log")
    message("Open docs/index.html to browse the reports.")
  } else message("Reports skipped. Use quarto render to create the HTML and PDF files.")
  message("Reproduction complete. Analysis files and logs are in ", normalizePath("results"))
  invisible(NULL)
}
run_pko()
