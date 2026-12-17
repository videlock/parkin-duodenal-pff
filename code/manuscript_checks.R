# Run independently from the project root with Rscript code/manuscript_checks.R.
source("code/inputs.R")
root <- tabular_dir()
d <- analysis_inputs(root)$master
dir.create("results", showWarnings = FALSE)

# Check mouse identities against the original allocation table.
key <- read.delim(file.path(root, "data/mice.txt"))
key$GT[key$GT == "C57"] <- "WT"
stopifnot(nrow(d) == 37, !anyDuplicated(d$mID))
mouse_index <- match(d$mID, key$mID)
for (field in c("GT", "Sex", "Tx")) {
  stopifnot(all(d[[field]] == key[[field]][mouse_index]))
}
stopifnot(all(d$GT[d$mID %in% c("4708-1", "4708-2")] == "PKO"))

# Verify the two protein-normalized measurements.
low <- d$il1b_censored
stopifnot(sum(low) == 9L)
check_values(
  (7.8 / 2) * 3 / d$il1b_protein_mg_ml[low],
  d$il1b_pg_mg_used[low],
  "IL-1beta substitution and dilution correction"
)
normalized_signal <- d$db_net_signal / d$db_protein_ng_ul
stopifnot(max(abs(normalized_signal - d$db_per_ng_ul)) < 1e-10)

# Fit each follow-up visit separately.
for (day in c(14, 30)) {
  water <- d[[paste0("fecal_moist_", day, "dpi")]]
  fit <- lm(water ~ Tx * GT + Sex, d)
  expected_n <- if (day == 14) 33L else 37L
  expected_difference <- if (day == 14) 9.348 else 10.772
  stopifnot(
    fit$rank == 5L,
    nobs(fit) == expected_n,
    abs(coef(fit)["SexM"] - expected_difference) < 0.0005
  )
}

# Compare pooled treatment estimates with the manuscript.
eps_fit <- lm(beam_eps_30dpi ~ beam_eps_0dpi + Tx + GT + Sex, d)
od_fit <- lm(I(1000 * dmv_od_bg_corr) ~ Tx + GT + Sex, d)
stopifnot(
  abs(coef(eps_fit)["TxPFF"] - 0.0317) < 0.00005,
  abs(coef(od_fit)["TxPFF"] - 5.21) < 0.005
)

# Verify the two reported PFF correlations independently of chapter 5.
d$rate <- d$bs_marks / d$bs_exposure
stopifnot(sum(!is.na(d$rate)) == 35, sum(d$bs_marks, na.rm = TRUE) == 120)
beam <- subset(d, Tx == "PFF" & !is.na(rate) & !is.na(beam_eps_30dpi))
test <- cor.test(beam$rate, beam$beam_eps_30dpi, method = "spearman", exact = FALSE)
stopifnot(
  nrow(beam) == 18,
  abs(test$estimate + 0.477) < 0.001,
  abs(test$p.value - 0.046) < 0.001
)

# Rank the paired measurements before adjusting for genotype and sex.
fields <- c("il1b_pg_mg_used", "dmv_od_bg_corr", "GT", "Sex")
paired <- d[d$Tx == "PFF" & complete.cases(d[fields]), ]
design <- qr(model.matrix(~ GT + Sex, paired))
il1b <- qr.resid(design, rank(paired$il1b_pg_mg_used))
density <- qr.resid(design, rank(paired$dmv_od_bg_corr))
rho <- cor(il1b, density)
df <- nrow(paired) - design$rank - 1
statistic <- rho * sqrt(df / (1 - rho^2))
p_value <- 2 * pt(-abs(statistic), df)
stopifnot(
  nrow(paired) == 18,
  abs(rho - 0.54) < 0.005,
  abs(p_value - 0.029) < 0.0005
)

checks <- data.frame(
  comparison = c(
    "Beam errors vs inclusion rate, PFF only",
    "IL-1beta vs DMV OD, PFF only, adjusted genotype and sex"
  ),
  n = c(nrow(beam), nrow(paired)),
  rho = c(unname(test$estimate), rho),
  p = c(test$p.value, p_value)
)
write.csv(checks, "results/manuscript_checks.csv", row.names = FALSE)
print(checks)
message("PASS: sample labels, counts, assay normalization and manuscript estimates.")
