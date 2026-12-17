suppressPackageStartupMessages({
  library(MASS) # BEFORE tidyverse: MASS::select masks dplyr::select
  library(tidyverse)
  library(emmeans)
  library(car)
  library(ggbeeswarm)
  library(cowplot)
  library(jsonlite)
})
options(width = 110)
source("code/inputs.R")
ROOT <- tabular_dir()
DATA <- file.path(ROOT, "data")
dpath <- function(...) file.path(DATA, ...)
RESULTS <- "results"
dir.create(RESULTS, showWarnings = FALSE)
inputs <- analysis_inputs(ROOT)
TX_LEV <- c("PBS", "PFF")
GT_LEV <- c("WT", "PKO") # MODEL order: keeps every estimate identical
GT_DISP <- c("PKO", "WT") # DISPLAY order: PKO-first facets in the figure
TX_COL <- c(PBS = "#4A7BB5", PFF = "#C0392B")
BASE <- 8 # panel font size, points

fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
m <- as_tibble(inputs$master) |>
  mutate(
    GT = factor(GT, GT_LEV),
    Tx = factor(Tx, TX_LEV),
    Sex = factor(Sex),
    l_db = log10(db_per_ng_ul),
    # Use the original counts and exposures for the rate.
    bs_rate_exact = bs_marks / bs_exposure
  )
stopifnot(nrow(m) == 37)

mice <- read.delim(dpath("mice.txt")) |>
  mutate(GT = ifelse(GT == "C57", "WT", GT))
check_mice <- function(d, id = "mID", label = "table") {
  j <- left_join(
    transmute(
      d,
      mID = .data[[id]],
      GT = as.character(GT),
      Tx = as.character(Tx)
    ),
    mice,
    by = "mID",
    suffix = c("", ".ref")
  )
  bad <- filter(j, GT != GT.ref | Tx != Tx.ref)
  if (nrow(bad)) {
    print(bad)
    stop(label, " disagrees with mice.txt")
  }
}
check_mice(m, "mID", "master")
stopifnot(
  all(c("4708-1", "4708-2") %in% mice$mID[mice$GT == "PKO"]),
  nrow(mice) == 37,
  setequal(as.integer(table(paste(mice$GT, mice$Tx))), c(6L, 8L, 9L, 14L))
)

bs <- filter(m, !is.na(bs_marks), bs_exposure > 0)
LOWEST_STANDARD <- 7.8 # Lowest ELISA standard concentration (pg/mL)
DILUTION <- 3

raw_il <- read_csv(dpath("il1b_raw.csv"), show_col_types = FALSE)
check_mice(raw_il, "mID", "il1b_raw")

norm_il <- raw_il |>
  transmute(
    mID,
    il1b_od = od_mean,
    il1b_cv_pct = cv_pct,
    il1b_protein_mg_ml = protein_mg_ml,
    il1b_pg_mg_raw = ifelse(is.na(stock_pg_ml), 0, stock_pg_ml / protein_mg_ml),
    il1b_lloq_pg_mg = LOWEST_STANDARD * DILUTION / protein_mg_ml,
    il1b_censored = below_floor,
    il1b_pg_mg_used = ifelse(below_floor, il1b_lloq_pg_mg / 2, il1b_pg_mg_raw)
  )

chk_il <- left_join(
  norm_il,
  dplyr::select(m, mID, starts_with("il1b_")),
  by = "mID",
  suffix = c("", ".stored")
)
for (v in c(
  "il1b_protein_mg_ml",
  "il1b_pg_mg_raw",
  "il1b_lloq_pg_mg",
  "il1b_pg_mg_used"
)) {
  d <- max(abs(chk_il[[v]] - chk_il[[paste0(v, ".stored")]]))
  stopifnot(d < 1e-8)
}
stopifnot(identical(chk_il$il1b_censored, chk_il$il1b_censored.stored))

m <- m |>
  dplyr::select(-starts_with("il1b_")) |>
  left_join(norm_il, by = "mID") |>
  mutate(l_il1b = log10(il1b_pg_mg_used))
stopifnot(nrow(m) == 37, !any(is.na(m$l_il1b)))
source("code/plotting.R")
source("code/chapters.R")
source("code/permutation_check.R")
PANELS <- list()

# A common display for the two genotype contrasts. Both limits and estimates
# must be returned to the measurement scale for log10 outcomes.
contrast_table <- function(x, log_scale = FALSE, digits = 2) {
  transform <- if (log_scale) function(v) 10^v else identity
  values <- data.frame(Genotype = x$GT, Estimate = transform(x$estimate),
                       Lower = transform(x$lower.CL), Upper = transform(x$upper.CL),
                       P = x$p.value)
  knitr::kable(values, row.names = FALSE, digits = c(0, rep(digits, 3), 4),
    col.names = c("Genotype", if (log_scale) "PFF/PBS" else "PFF − PBS",
                  "95% lower", "95% upper", "Adjusted P"))
}
