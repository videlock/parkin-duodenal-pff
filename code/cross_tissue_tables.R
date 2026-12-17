# Table S3 uses a separate family of four tests for each analysis sample.
main_samples <- c("All mice", "Adjusted: GT*Tx + Sex", "PFF only", "PBS only")

rank_comparison <- function(data, gut, brain, adjusted = FALSE) {
  paired <- data |>
    drop_na(all_of(c(gut, brain, "GT", "Tx", "Sex")))

  x <- paired[[gut]]
  y <- paired[[brain]]
  if (adjusted) {
    x_model <- lm(rank(x) ~ GT * Tx + Sex, data = paired)
    y_model <- lm(rank(y) ~ GT * Tx + Sex, data = paired)
    rho <- cor(residuals(x_model), residuals(y_model))
    df <- df.residual(x_model) - 1
    p <- 2 * pt(-abs(rho * sqrt(df / (1 - rho^2))), df)
  } else {
    test <- cor.test(x, y, method = "spearman", exact = FALSE)
    rho <- unname(test$estimate)
    p <- test$p.value
    df <- nrow(paired) - 2
  }

  tibble(gut, brain, n = nrow(paired), rho, p, df)
}

four_comparisons <- function(data, label, adjusted = FALSE) {
  pairs <- expand.grid(
    gut = c("db_per_ng_ul", "il1b_pg_mg_used"),
    brain = c("bs_rate_exact", "dmv_od_bg_corr"),
    stringsAsFactors = FALSE
  )
  map2_dfr(
    pairs$gut, pairs$brain,
    function(gut, brain) rank_comparison(data, gut, brain, adjusted)
  ) |>
    mutate(analysis = label, p_BH = p.adjust(p, "BH"))
}

cross_tissue_results <- function(data) {
  above_standard <- four_comparisons(
    filter(data, !il1b_censored),
    "IL-1beta: exclude below-standard values"
  ) |>
    filter(gut == "il1b_pg_mg_used") |>
    mutate(p_BH = NA_real_)

  bind_rows(
    four_comparisons(data, "All mice"),
    four_comparisons(data, "Adjusted: GT*Tx + Sex", adjusted = TRUE),
    four_comparisons(filter(data, Tx == "PFF"), "PFF only"),
    four_comparisons(filter(data, Tx == "PBS"), "PBS only"),
    four_comparisons(filter(data, GT == "PKO"), "PKO only"),
    four_comparisons(filter(data, GT == "WT"), "WT only"),
    four_comparisons(
      filter(data, mID != "4723-2"),
      "Exclude high dot-blot mouse (sensitivity only)"
    ),
    above_standard
  )
}

rank_table <- function(data) {
  data |>
    transmute(
      Sample = analysis,
      Duodenum = if_else(gut == "db_per_ng_ul", "Aggregates", "IL-1β"),
      Brainstem = if_else(brain == "bs_rate_exact", "Inclusion rate", "DMV density"),
      Mice = n,
      ρ = rho,
      P = p,
      `BH P` = p_BH
    ) |>
    knitr::kable(digits = 3, row.names = FALSE)
}
