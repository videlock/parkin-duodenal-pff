# Run from the package root: Rscript code/main_analysis.R
# Rebuild the beam summaries and verify DMV weighting before fitting models.
suppressPackageStartupMessages({
  library(MASS) # BEFORE tidyverse: MASS::select masks dplyr::select
  library(tidyverse)
  library(emmeans)
  library(car)
  library(survival)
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
cat("Input folder:", ROOT, "\n")
inputs <- analysis_inputs(ROOT)
write_csv(inputs$beam, file.path(RESULTS, "beam_by_mouse.csv"))
write_csv(inputs$master, file.path(RESULTS, "per_animal_analysis.csv"))
write_csv(data.frame(
  file = inputs$files,
  sha256 = vapply(file.path(ROOT, inputs$files), digest::digest, character(1),
                  algo = "sha256", file = TRUE)
), file.path(RESULTS, "source_manifest.csv"))

TX_LEV <- c("PBS", "PFF")
GT_LEV <- c("WT", "PKO") # MODEL order: keeps every estimate identical
GT_DISP <- c("PKO", "WT") # DISPLAY order: PKO-first facets in the figure
TX_COL <- c(PBS = "#4A7BB5", PFF = "#C0392B")
BASE <- 8 # panel font size, points

fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
rule <- function(x) {
  cat("\n", strrep("=", 72), "\n", x, "\n", strrep("=", 72), "\n", sep = "")
}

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
  cat(sprintf("  %-14s %2d animals agree with mice.txt\n", label, nrow(j)))
}
check_mice(m, "mID", "master")
stopifnot(
  all(c("4708-1", "4708-2") %in% mice$mID[mice$GT == "PKO"]),
  nrow(mice) == 37,
  setequal(as.integer(table(paste(mice$GT, mice$Tx))), c(6L, 8L, 9L, 14L))
)
cat("  4708-1 and 4708-2 confirmed PKO; group sizes 8/6/9/14\n\n")

rule("the design, as it was actually run")
print(with(m, table(GT, Tx)))
cat("\n")
print(ftable(xtabs(~ GT + Tx + Sex, m)))

bs <- filter(m, !is.na(bs_marks), bs_exposure > 0)
cat(sprintf(
  "\nbrainstem subset: %d mice | %d inclusions | exposure %.2f-%.2f sections (%.1f-fold)\n",
  nrow(bs),
  sum(bs$bs_marks),
  min(bs$bs_exposure),
  max(bs$bs_exposure),
  max(bs$bs_exposure) / min(bs$bs_exposure)
))
cat("per-outcome n, reported with every result below and never replaced by residual df:\n")
tibble(
  outcome = c(
    "brainstem inclusions",
    "DMV optical density",
    "dot blot",
    "IL-1beta",
    "beam 30 dpi",
    "body weight",
    "pellets 30 dpi"
  ),
  n = c(
    nrow(bs),
    35L,
    sum(!is.na(m$db_per_ng_ul)),
    nrow(m),
    sum(!is.na(m$beam_eps_30dpi) & !is.na(m$beam_eps_0dpi)),
    37L,
    sum(!is.na(m$pellets_30dpi) & !is.na(m$pellets_0dpi))
  )
) |>
  as.data.frame() |>
  print()

# IL-1 beta is normalized HERE, from the raw readings, not read from a stored
# column. Two constants, both from `il1B/il1b_analysis.R`: a 7.8 pg/mL in-well
# floor from the standard curve and a 3x dilution from in-well to stock. The
# divisor is the BCA protein on the same ELISA tube, so the fixed in-well floor
# maps to an ANIMAL-SPECIFIC limit on the pg/mg scale. The old single constants
# (0.585 pg/mg, and an assumed 20 mg/mL denominator) do not exist here.
#
# Three samples (4691-1, 4717-2, 4717-4) read a negative background-corrected
# OD and carry no stock value. They are held at 0, as in the analysis package;
# all three are below-floor, so their analysis value is LLOQ/2 either way.
FLOOR_IW <- 7.8 # in-well LLOQ, pg/mL
DILUTION <- 3 # in-well -> stock

raw_il <- read_csv(dpath("il1b_raw.csv"), show_col_types = FALSE)
check_mice(raw_il, "mID", "il1b_raw")

norm_il <- raw_il |>
  transmute(
    mID,
    il1b_od = od_mean,
    il1b_cv_pct = cv_pct,
    il1b_protein_mg_ml = protein_mg_ml,
    il1b_pg_mg_raw = ifelse(is.na(stock_pg_ml), 0, stock_pg_ml / protein_mg_ml),
    il1b_lloq_pg_mg = FLOOR_IW * DILUTION / protein_mg_ml,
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
  cat(sprintf("  %-20s recomputed vs stored: max |diff| = %.2e\n", v, d))
  stopifnot(d < 1e-8)
}
stopifnot(identical(chk_il$il1b_censored, chk_il$il1b_censored.stored))
cat("  censoring flag: identical\n")

m <- m |>
  dplyr::select(-starts_with("il1b_")) |>
  left_join(norm_il, by = "mID") |>
  mutate(l_il1b = log10(il1b_pg_mg_used))
stopifnot(nrow(m) == 37, !any(is.na(m$l_il1b)))
cat(sprintf(
  "\n  %d of %d below the floor | protein %.2f-%.2f mg/mL (median %.2f)\n",
  sum(m$il1b_censored),
  nrow(m),
  min(m$il1b_protein_mg_ml),
  max(m$il1b_protein_mg_ml),
  median(m$il1b_protein_mg_ml)
))
cat(sprintf(
  "  LLOQ %.2f-%.2f pg/mg, substituted LLOQ/2 %.2f-%.2f\n",
  min(m$il1b_lloq_pg_mg),
  max(m$il1b_lloq_pg_mg),
  min(m$il1b_lloq_pg_mg) / 2,
  max(m$il1b_lloq_pg_mg) / 2
))

# Shared panel geometry. Points are animals, the wide bar is the group center,
# the narrow bars are +/- 1 SE where the panel shows model means. Facets are in
# DISPLAY order (PKO first); models never see this ordering.
theme_panel <- function() {
  theme_classic(base_size = BASE) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold",
        size = BASE,
        margin = margin(b = 2)
      ),
      axis.text.x = element_text(
        face = "bold",
        size = BASE * 0.95,
        colour = TX_COL
      ),
      axis.title.y = element_text(size = BASE, margin = margin(r = 3)),
      axis.line = element_line(linewidth = 0.35),
      axis.ticks = element_line(linewidth = 0.35),
      panel.spacing = unit(0.7, "lines"),
      plot.margin = margin(3, 3, 1, 3),
      plot.caption = element_text(
        size = BASE * 0.875,
        colour = "grey10",
        lineheight = 1.05,
        hjust = 0.5,
        margin = margin(t = 2)
      )
    )
}

panel <- function(
  d,
  bars,
  ylab,
  ybreaks = waiver(),
  ylabels = waiver(),
  trans = "identity",
  zero = TRUE,
  note = NULL,
  open = NULL,
  top = 0.08
) {
  d <- mutate(d, GT = factor(as.character(GT), GT_DISP), Tx = factor(Tx, TX_LEV))
  bars <- mutate(
    bars,
    GT = factor(as.character(GT), GT_DISP),
    Tx = factor(Tx, TX_LEV)
  )
  n_df <- count(d, GT, Tx)
  tr <- if (trans == "log10") log10 else identity
  inv <- if (trans == "log10") function(x) 10^x else identity
  rng <- tr(range(c(d$y, bars$mid, bars[["lo"]], bars[["hi"]]), na.rm = TRUE))
  span <- diff(rng)
  lo_l <- if (trans == "log10") {
    rng[1] - span * 0.18
  } else if (zero) {
    min(0, rng[1] - span * 0.16)
  } else {
    rng[1] - span * 0.22
  }
  lims <- c(lo_l, rng[2] + span * top)
  n_y <- lims[1] + diff(lims) * 0.035

  p <- ggplot() +
    {
      if ("lo" %in% names(bars)) {
        geom_errorbar(
          data = bars,
          aes(Tx, ymin = lo, ymax = hi, colour = Tx),
          width = 0.18,
          linewidth = 0.45
        )
      }
    } +
    geom_errorbar(
      data = bars,
      aes(Tx, ymin = mid, ymax = mid, colour = Tx),
      width = 0.5,
      linewidth = 0.6
    ) +
    {
      if (is.null(open)) {
        geom_beeswarm(
          data = d,
          aes(Tx, y, colour = Tx),
          size = 1.15,
          cex = 2.2,
          alpha = 0.85,
          stroke = 0
        )
      } else {
        geom_beeswarm(
          data = mutate(d, .op = .data[[open]]),
          aes(Tx, y, colour = Tx, shape = .op),
          size = 1.15,
          cex = 2.2,
          alpha = 0.85,
          stroke = 0.35
        )
      }
    } +
    {
      if (!is.null(open)) {
        scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none")
      }
    } +
    geom_text(
      data = n_df,
      aes(Tx, inv(n_y), label = paste0("n=", n)),
      size = BASE * 0.30,
      colour = "grey35"
    ) +
    facet_grid(~GT) +
    scale_colour_manual(values = TX_COL, guide = "none") +
    labs(x = NULL, y = ylab, caption = note) +
    theme_panel()

  if (trans == "log10") {
    p +
      scale_y_log10(
        limits = inv(lims),
        expand = c(0, 0),
        breaks = ybreaks,
        labels = ylabels
      )
  } else {
    p +
      scale_y_continuous(
        limits = lims,
        expand = c(0, 0),
        breaks = ybreaks,
        labels = ylabels
      )
  }
}

PANELS <- list()

m_bs <- glm.nb(bs_marks ~ Tx * GT + Sex + offset(log(bs_exposure)), data = bs)
m_bs0 <- glm.nb(bs_marks ~ Tx + GT + Sex + offset(log(bs_exposure)), data = bs)

rule("full model: inclusions ~ Tx * GT + Sex + offset(log exposure)")
print(round(summary(m_bs)$coefficients, 4))
cat(sprintf("\n  theta = %.3f (SE %.3f); dispersion about %.1f\n", m_bs$theta, m_bs$SE.theta, 1 + 1 / m_bs$theta))

ct_bs <- summary(
  contrast(emmeans(m_bs, ~ Tx | GT, offset = 0), "revpairwise", by = "GT"),
  type = "response",
  adjust = "none",  # one PFF/PBS contrast per genotype, no multiplicity correction
  infer = c(TRUE, TRUE)
) |>
  as.data.frame()
rule("within-genotype PFF/PBS rate ratios, sex-adjusted full model, no multiplicity adjustment")
print(ct_bs)
for (g in c("PKO", "WT")) {
  r <- ct_bs[as.character(ct_bs$GT) == g, ]
  cat(sprintf(
    "\n  %-3s PFF/PBS rate ratio %.2f (95%% CI %.2f to %.2f), p = %.4f   [n = %d]\n",
    g,
    r$ratio,
    r$asymp.LCL,
    r$asymp.UCL,
    r$p.value,
    sum(bs$GT == g)
  ))
}
cat("  Both genotype contrasts use the full model with a common dispersion estimate.\n")

bs$pos <- bs$bs_marks > 0
rule("animals bearing any inclusion")
print(
  bs |>
    mutate(GT = factor(as.character(GT), GT_DISP)) |>
    group_by(GT, Tx) |>
    summarise(positive = sum(pos), n = n(), .groups = "drop") |>
    as.data.frame()
)
for (g in c("PKO", "WT")) {
  d <- filter(bs, GT == g)
  cat(sprintf(
    "  %-3s descriptive Fisher: %d/%d PFF vs %d/%d PBS, p = %.4f\n",
    g,
    sum(d$pos[d$Tx == "PFF"]),
    sum(d$Tx == "PFF"),
    sum(d$pos[d$Tx == "PBS"]),
    sum(d$Tx == "PBS"),
    fisher.test(table(d$Tx, d$pos))$p.value
  ))
}
cat(sprintf(
  "\n  POOLED (the test Methods describes): %d/%d PFF vs %d/%d PBS, Fisher p = %.4f\n",
  sum(bs$pos[bs$Tx == "PFF"]),
  sum(bs$Tx == "PFF"),
  sum(bs$pos[bs$Tx == "PBS"]),
  sum(bs$Tx == "PBS"),
  fisher.test(table(bs$Tx, bs$pos))$p.value
))
cat("  Chi-square is not used: the WT table has expected counts below 2.\n")

rr <- exp(c(coef(m_bs0)["TxPFF"], confint.default(m_bs0)["TxPFF", ]))
gt <- exp(c(coef(m_bs0)["GTPKO"], confint.default(m_bs0)["GTPKO", ]))
p_i <- anova(m_bs0, m_bs)$`Pr(Chi)`[2]
rrr <- exp(c(
  coef(m_bs)["TxPFF:GTPKO"],
  suppressMessages(confint(m_bs))["TxPFF:GTPKO", ]
))

rule("pooled additive model, and the interaction")
cat(sprintf(
  "  pooled PFF rate ratio   %.2f  (95%% CI %.2f to %.2f)   p = %.2g   [additive model, n = %d]\n",
  rr[1],
  rr[2],
  rr[3],
  summary(m_bs0)$coefficients["TxPFF", 4],
  nrow(bs)
))
cat(sprintf(
  "  pooled PKO rate ratio   %.2f  (95%% CI %.2f to %.2f)   p = %.3f  [additive model]\n",
  gt[1],
  gt[2],
  gt[3],
  summary(m_bs0)$coefficients["GTPKO", 4]
))
cat(sprintf(
  "  interaction, LR test, full vs additive                p = %.3f\n",
  p_i
))
cat(sprintf(
  "  PFF effect in PKO / PFF effect in WT: %.2f (95%% CI %.2f to %.2f, profile)\n",
  rrr[1],
  rrr[2],
  rrr[3]
))
cat(
  "    The interval is the finding: the study excludes neither a four-fold\n",
  "    smaller nor a fifteen-fold larger effect in PKO mice. Genotype\n",
  "    modification is UNRESOLVED, not absent.\n",
  sep = ""
)

pko <- filter(bs, GT == "PKO")
m_pko <- glm.nb(bs_marks ~ Tx + Sex + offset(log(bs_exposure)), data = pko)
rule(sprintf("PKO-ONLY sensitivity fit, n = %d", nrow(pko)))
print(round(summary(m_pko)$coefficients, 4))
rr_p <- exp(c(coef(m_pko)["TxPFF"], confint.default(m_pko)["TxPFF", ]))
cat(sprintf(
  "\n  PKO-only PFF/PBS rate ratio %.2f (95%% CI %.2f to %.2f), p = %.4f\n",
  rr_p[1],
  rr_p[2],
  rr_p[3],
  summary(m_pko)$coefficients["TxPFF", 4]
))
cat(sprintf(
  "  convergence: %s (%d iterations) | theta = %.3f (SE %.3f) | residual df = %d\n",
  if (m_pko$converged) "yes" else "NO",
  m_pko$iter,
  m_pko$theta,
  m_pko$SE.theta,
  m_pko$df.residual
))
cat(sprintf(
  "  full-model PKO contrast for comparison: %.2f (%.2f to %.2f)\n",
  ct_bs$ratio[ct_bs$GT == "PKO"],
  ct_bs$asymp.LCL[ct_bs$GT == "PKO"],
  ct_bs$asymp.UCL[ct_bs$GT == "PKO"]
))

cat("\n  influence: leave-one-animal-out on the PKO-only treatment rate ratio\n")
loo <- map_dfr(pko$mID, function(id) {
  f <- try(
    glm.nb(
      bs_marks ~ Tx + Sex + offset(log(bs_exposure)),
      data = filter(pko, mID != id)
    ),
    silent = TRUE
  )
  if (inherits(f, "try-error")) {
    return(tibble(mID = id, rr = NA_real_, p = NA_real_))
  }
  tibble(
    mID = id,
    rr = exp(coef(f)["TxPFF"]),
    p = summary(f)$coefficients["TxPFF", 4]
  )
})
cat(sprintf(
  "    rate ratio range %.2f to %.2f | p range %.4f to %.4f | %d fits converged of %d\n",
  min(loo$rr, na.rm = TRUE),
  max(loo$rr, na.rm = TRUE),
  min(loo$p, na.rm = TRUE),
  max(loo$p, na.rm = TRUE),
  sum(!is.na(loo$rr)),
  nrow(loo)
))
print(as.data.frame(arrange(loo, desc(rr))[1:3, ]), digits = 3)
cat(
  "\n  Reported as a sensitivity analysis only. The lead estimate stays the\n",
  "  full-model within-PKO contrast; neither was chosen on its p-value.\n",
  sep = ""
)

reg <- read_csv(dpath("brainstem_region_counts.csv"), show_col_types = FALSE)
stopifnot(sum(reg$n_marks) == sum(bs$bs_marks))
rule("localization, with region-specific denominators")
reg_sum <- reg |>
  group_by(region) |>
  summarise(
    animals = n_distinct(mID),
    sections = sum(sections),
    exposure = sum(exposure),
    marks = sum(n_marks),
    rate = sum(n_marks) / sum(exposure),
    .groups = "drop"
  ) |>
  mutate(pct_of_marks = 100 * marks / sum(marks))
print(as.data.frame(reg_sum), digits = 3)
PCT_DMV <- reg_sum$pct_of_marks[reg_sum$region == "DMV"]
cat(sprintf(
  "\n  DMV share of inclusions: %.1f%% (%d of %d marks). \n",
  PCT_DMV,
  reg_sum$marks[reg_sum$region == "DMV"],
  sum(reg_sum$marks)
))
cat(sprintf(
  "  PKO PFF mice only: %.1f%% in DMV\n",
  {
    rp <- reg |>
      filter(GT == "PKO", Tx == "PFF") |>
      group_by(region) |>
      summarise(marks = sum(n_marks), .groups = "drop")
    100 * rp$marks[rp$region == "DMV"] / sum(rp$marks)
  }
))

info <- fromJSON(dpath("EXPORT_INFO.json"))
cat(sprintf(
  "export %s | git %s | %d sections / %d animals | %d artifact marks dropped at export\n",
  info$exported_at,
  info$git_rev,
  info$counts$sections,
  info$counts$animals,
  info$artifact_marks_dropped
))

ch <- cols(.default = col_character())
secs <- read_csv(
  dpath("brainstem_analysis_sections.csv"),
  col_types = ch,
  show_col_types = FALSE
) |>
  filter(refined == "1", is.na(excluded) | excluded != "1")
cov <- read_csv(
  dpath("brainstem_analysis_coverage.csv"),
  col_types = ch,
  show_col_types = FALSE
) |>
  semi_join(secs, by = c("mouse", "section_id")) |>
  mutate(
    exposure = as.numeric(exposure),
    usable = coverage_assessed == "1" & !is.na(exposure) & exposure > 0
  )
marks <- read_csv(
  dpath("brainstem_analysis_data.csv"),
  col_types = ch,
  show_col_types = FALSE
)
REG <- c("DMV", "NTS")
TYPES <- c("lewy_body", "compact")
CONF <- c("high", "medium")

cat(sprintf(
  "  sections flagged excluded: %d (the filter is live but a no-op in this export)\n",
  sum(secs$excluded == "1", na.rm = TRUE)
))
cat(sprintf(
  "  sections flagged no_staining: %d | deferred: %d -- neither is filtered, here or in the primary analysis\n",
  sum(secs$no_staining == "1", na.rm = TRUE),
  sum(secs$deferred == "1", na.rm = TRUE)
))

# Section exposure: mean over the DMV/NTS regions present, so a section
# hosting both counts once.
sec_exp <- cov |>
  filter(usable, region %in% REG) |>
  group_by(mouse, section_id) |>
  summarise(
    exp = mean(exposure),
    n_reg = n(),
    min_cov = min(exposure),
    .groups = "drop"
  ) |>
  left_join(
    dplyr::select(secs, mouse, section_id, plate, batch, dab_mean),
    by = c("mouse", "section_id")
  )

burden <- function(keep_sections) {
  num <- marks |>
    filter(type %in% TYPES, confidence %in% CONF, region %in% REG) |>
    semi_join(keep_sections, by = c("mouse", "section_id")) |>
    count(mouse, name = "n_marks")
  keep_sections |>
    group_by(mouse) |>
    summarise(n_sections = n(), exposure = sum(exp), .groups = "drop") |>
    left_join(num, by = "mouse") |>
    mutate(n_marks = replace_na(n_marks, 0L)) |>
    inner_join(
      dplyr::select(m, mID, GT, Tx, Sex),
      by = c("mouse" = "mID")
    ) |>
    filter(exposure > 0)
}

prim <- burden(sec_exp)
agree <- inner_join(
  dplyr::select(prim, mouse, n_marks, exposure),
  dplyr::select(bs, mouse = mID, bs_marks, bs_exposure),
  by = "mouse"
)
stopifnot(
  nrow(agree) == nrow(bs),
  all(agree$n_marks == agree$bs_marks),
  max(abs(agree$exposure - agree$bs_exposure)) < 1e-9
)
cat(sprintf(
  "\n  burden rule reproduces the master exactly: %d animals, %d marks, max |exposure diff| %.1e\n",
  nrow(agree),
  sum(agree$n_marks),
  max(abs(agree$exposure - agree$bs_exposure))
))

fit_sub <- function(d, lab) {
  cells <- table(d$GT, d$Tx)
  cat(sprintf(
    "\n%-44s n = %2d | marks %3d | cells WT %d/%d PKO %d/%d\n",
    lab,
    nrow(d),
    sum(d$n_marks),
    cells["WT", "PBS"],
    cells["WT", "PFF"],
    cells["PKO", "PBS"],
    cells["PKO", "PFF"]
  ))
  if (min(cells) == 0) {
    cat("   ** an empty cell: not fitted **\n")
    return(invisible(NULL))
  }
  f1 <- try(
    glm.nb(n_marks ~ Tx * GT + Sex + offset(log(exposure)), data = d),
    silent = TRUE
  )
  f0 <- try(
    glm.nb(n_marks ~ Tx + GT + Sex + offset(log(exposure)), data = d),
    silent = TRUE
  )
  if (inherits(f0, "try-error")) {
    cat("   ** additive fit failed **\n")
    return(invisible(NULL))
  }
  if (!is.null(f0$th.warn) || !isTRUE(f0$converged)) {
    cat("   Caution: the subset additive fit did not converge. Its ratio and LR test are unreliable.\n")
  }
  r <- exp(c(coef(f0)["TxPFF"], confint.default(f0)["TxPFF", ]))
  cat(sprintf(
    "   pooled PFF rate ratio %.2f (95%% CI %.2f to %.2f), p = %.4g\n",
    r[1],
    r[2],
    r[3],
    summary(f0)$coefficients["TxPFF", 4]
  ))
  if (!inherits(f1, "try-error")) {
    e <- summary(
      contrast(emmeans(f1, ~ Tx | GT, offset = 0), "revpairwise", by = "GT"),
      type = "response"
    ) |>
      as.data.frame()
    for (i in seq_len(nrow(e))) {
      # A stratum with no inclusions at all in one cell gives a ratio that is
      # not identified: the fit runs away to the boundary and prints an
      # enormous estimate with p = 1. Say so rather than printing the number as
      # though it meant something.
      if (e$ratio[i] > 1e3 || !is.finite(e$ratio[i])) {
        cat(sprintf(
          "     %-3s PFF/PBS NOT IDENTIFIED (a treatment cell has no inclusions)\n",
          as.character(e$GT[i])
        ))
      } else {
        cat(sprintf(
          "     %-3s PFF/PBS %.2f-fold, p = %.4f\n",
          as.character(e$GT[i]),
          e$ratio[i],
          e$p.value[i]
        ))
      }
    }
    cat(sprintf(
      "   interaction LR p = %.3f\n",
      anova(f0, f1)$`Pr(Chi)`[2]
    ))
  }
  invisible(NULL)
}

rule("intact-tissue and staining-batch sensitivities, regenerated")
fit_sub(prim, "PRIMARY: all assessable sections (manuscript)")
fit_sub(
  burden(filter(sec_exp, abs(exp - 1) < 1e-9)),
  "INTACT: section exposure == 1.0"
)
fit_sub(
  burden(filter(sec_exp, n_reg == 2, abs(min_cov - 1) < 1e-9)),
  "STRICT: DMV and NTS both present and complete"
)
cat(sprintf(
  "\n  tissue retained by the intact restriction: %.0f%% of sections, %.0f%% of exposure\n",
  100 * mean(abs(sec_exp$exp - 1) < 1e-9),
  100 * sum(sec_exp$exp[abs(sec_exp$exp - 1) < 1e-9]) / sum(sec_exp$exp)
))

dab <- sec_exp |>
  mutate(dab = as.numeric(dab_mean)) |>
  group_by(batch) |>
  summarise(sections = n(), dab_mean = mean(dab, na.rm = TRUE), .groups = "drop") |>
  arrange(desc(dab_mean))
cat("\n  staining batches, by mean section DAB (the darker batch is first):\n")
print(as.data.frame(dab), digits = 3)
DARK <- dab$batch[1]
for (b in dab$batch) {
  fit_sub(
    burden(filter(sec_exp, batch == b)),
    sprintf("BATCH '%s'%s", b, if (b == DARK) " (darker)" else "")
  )
}
cat("  The lighter batch has a treatment cell with zero inclusions.\n",
    "  Its within-PKO contrast is not estimable. Interpret that batch with caution.\n", sep = "")

rule("archival exploratory check: permutation of treatment within genotype")
set.seed(20261021)
obs <- coef(m_bs)["TxPFF:GTPKO"]
# Preserve the original finite-estimate calculation and report warning counts.
# A finite coefficient alone does not establish that a fit converged.
permutation_fit <- function(draw) {
  dd <- bs |> group_by(GT) |> mutate(Tx = sample(Tx)) |> ungroup()
  issues <- character()
  estimate <- tryCatch(
    withCallingHandlers(
      coef(glm.nb(bs_marks ~ Tx * GT + Sex + offset(log(bs_exposure)), data = dd))["TxPFF:GTPKO"],
      warning = function(w) {
        issues <<- c(issues, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      issues <<- c(issues, conditionMessage(e))
      NA_real_
    }
  )
  list(estimate = unname(estimate), issues = unique(issues))
}
draws <- lapply(seq_len(20000), permutation_fit)
perm <- vapply(draws, `[[`, numeric(1), "estimate")
issues <- lapply(draws, `[[`, "issues")
cat(sprintf(
  "  observed log interaction %+.3f | Monte Carlo p = %.3f (%d finite estimates of 20000)\n",
  obs, mean(abs(perm) >= abs(obs), na.rm = TRUE), sum(is.finite(perm))
))
cat("  Draws with fit warnings or errors:", sum(lengths(issues) > 0), "\n")
if (any(lengths(issues))) print(sort(table(unlist(issues)), decreasing = TRUE))
rm(draws, issues)
cat("  The manuscript uses the likelihood ratio test for the interaction.\n",
    "  This exploratory permutation assumes exchangeability within genotype.\n", sep = "")

bs_bars <- bs |>
  group_by(GT, Tx) |>
  summarise(mid = median(bs_rate_exact), .groups = "drop")
pko_r <- ct_bs[ct_bs$GT == "PKO", ]
# Captions are set at 7 pt in a 1.88 in panel, which holds about 34 characters
# per line. Longer lines are silently clipped at the page edge, which is how a
# previous figure printed "p = 0.00" for p = 0.002. Keep every line short.
bs_note <- sprintf(
  "PKO %.1f× (%.1f-%.1f), %s\npooled %.1f× (%.1f-%.1f)\ninteraction %s",
  pko_r$ratio,
  pko_r$asymp.LCL,
  pko_r$asymp.UCL,
  fmt_p(pko_r$p.value),
  rr[1],
  rr[2],
  rr[3],
  fmt_p(p_i)
)
p_bs <- panel(
  mutate(bs, y = bs_rate_exact),
  bs_bars,
  ylab = "pS129 inclusions per\nexposed DMV/NTS section",
  ybreaks = seq(0, 6, 2),
  note = bs_note
)
PANELS$brainstem <- p_bs
print(as.data.frame(bs_bars), digits = 3)

od <- as_tibble(inputs$od) |>
  mutate(
    GT = factor(GT, GT_LEV),
    Tx = factor(Tx, TX_LEV),
    Sex = factor(Sex),
    y = 1000 * od_bg_corr # x1000 for display only
  )
check_mice(od, "mID", "dmv_od")
cat(sprintf(
  "  %d mice, %d DMV outlines, area-weighted od_bg_corr\n",
  nrow(od),
  sum(od$n_outlines)
))

m_od <- lm(y ~ Tx * GT + Sex, od)
m_od0 <- lm(y ~ Tx + GT + Sex, od)
rule("DMV pS129 OD above local background (x1000)")
print(Anova(m_od, type = 2))
ci_od <- confint(m_od0)["TxPFF", ]
cat(sprintf(
  "\n  ADDITIVE model pooled PFF effect: %+.2f display units (95%% CI %+.2f to %+.2f), p = %.4f  [n = %d]\n",
  coef(m_od0)["TxPFF"],
  ci_od[1],
  ci_od[2],
  summary(m_od0)$coefficients["TxPFF", 4],
  nrow(od)
))
cat(sprintf(
  "  FULL model Type II treatment test: F(%d,%d) = %.3f, p = %.4f -- a different\n  model from the estimate above; do not pair this p with that interval\n",
  1,
  m_od$df.residual,
  Anova(m_od, type = 2)["Tx", "F value"],
  Anova(m_od, type = 2)["Tx", "Pr(>F)"]
))
cat(sprintf(
  "  FULL model interaction p = %.3f\n",
  Anova(m_od, type = 2)["Tx:GT", "Pr(>F)"]
))


ct_od <- summary(
  contrast(emmeans(m_od, ~ Tx | GT), "revpairwise"),
  infer = TRUE,
  adjust = "sidak",
  by = NULL
) |>
  as.data.frame()
cat("\n  within-genotype contrasts, Sidak over the two comparisons:\n")
for (i in seq_len(nrow(ct_od))) {
  cat(sprintf(
    "    %-3s %+.2f (95%% CI %+.2f to %+.2f), p = %.3f\n",
    as.character(ct_od$GT[i]),
    ct_od$estimate[i],
    ct_od$lower.CL[i],
    ct_od$upper.CL[i],
    ct_od$p.value[i]
  ))
}
cat("    Neither establishes a separate within-PKO optical-density effect.\n")

cat(sprintf(
  "\n  residual normality, Shapiro-Wilk %s\n",
  fmt_p(shapiro.test(residuals(m_od))$p.value)
))
cat(sprintf(
  "  rank sensitivity, pooled PFF vs PBS, unadjusted for genotype and sex: %s\n",
  fmt_p(wilcox.test(y ~ Tx, od, exact = FALSE)$p.value)
))

rule("the treatment effect is measure-dependent")
for (alt in c(
  "od_bg_corr",
  "iod_corr_mm2",
  "pos_frac_20",
  "od_mean",
  "od_bg_lo_corr"
)) {
  a <- Anova(lm(reformulate("Tx * GT + Sex", alt), od), type = 2)
  cat(sprintf(
    "  %-15s Tx %-11s interaction %s%s\n",
    alt,
    fmt_p(a["Tx", "Pr(>F)"]),
    fmt_p(a["Tx:GT", "Pr(>F)"]),
    if (alt == "od_bg_corr") "   <- the measure in the figure" else ""
  ))
}
cat("  The OD and inclusion measurements use the same sections.\n")

rule("optical density against the annotator counts (same tissue)")
j <- inner_join(
  dplyr::select(bs, mID, Tx, GT, rate = bs_rate_exact),
  dplyr::select(od, mID, y),
  by = "mID"
)
for (s in list(
  list("all animals", j),
  list("PFF-injected", filter(j, Tx == "PFF")),
  list("PKO only", filter(j, GT == "PKO"))
)) {
  ct <- suppressWarnings(cor.test(s[[2]]$rate, s[[2]]$y, method = "spearman"))
  cat(sprintf(
    "  %-13s n = %2d  Spearman rho = %+.3f  p = %.4f\n",
    s[[1]],
    nrow(s[[2]]),
    ct$estimate,
    ct$p.value
  ))
}


od_bars <- as.data.frame(emmeans(m_od, ~ Tx | GT)) |>
  transmute(GT, Tx, mid = emmean, lo = emmean - SE, hi = emmean + SE)
od_note <- sprintf(
  "pooled %+.1f (%.1f–%.1f)\n%s\ninteraction %s",
  coef(m_od0)["TxPFF"],
  ci_od[1],
  ci_od[2],
  fmt_p(summary(m_od0)$coefficients["TxPFF", 4]),
  fmt_p(Anova(m_od, type = 2)["Tx:GT", "Pr(>F)"])
)
p_od <- panel(
  od,
  od_bars,
  zero = FALSE,
  ylab = "DMV pS129 optical density\n(×10⁻³ above background)",
  ybreaks = seq(0, 30, 10),
  note = od_note
)
PANELS$dmv_od <- p_od
print(od_bars, digits = 3)

m_db <- lm(l_db ~ GT * Tx + Sex, m)
rule("log10(net dot blot signal per ng/ul) ~ GT * Tx + Sex")
print(Anova(m_db, type = 2))

ct_db <- summary(
  contrast(emmeans(m_db, ~ Tx | GT), "revpairwise"),
  infer = TRUE,
  adjust = "sidak",
  by = NULL
) |>
  as.data.frame()
cat("\nPFF/PBS within genotype, Sidak over the two comparisons:\n")
for (i in seq_len(nrow(ct_db))) {
  cat(sprintf(
    "  %-3s ratio %.2f (95%% CI %.2f to %.2f), p = %.3f\n",
    as.character(ct_db$GT[i]),
    10^ct_db$estimate[i],
    10^ct_db$lower.CL[i],
    10^ct_db$upper.CL[i],
    ct_db$p.value[i]
  ))
}
cat("  Neither adjusted within-genotype contrast is conclusive.\n")

pb <- summary(
  contrast(emmeans(m_db, ~ GT | Tx), "revpairwise"),
  adjust = "none",
  by = NULL
) |>
  as.data.frame()
cat(sprintf(
  "\n  PKO vs WT within PBS, uncorrected and exploratory: p = %.3f\n",
  pb$p.value[pb$Tx == "PBS"]
))
cat(
  "    The PKO baseline is lower, so part of the interaction is a difference in\n",
  "    terminal control levels, not a response to fibrils. PBS values are\n",
  "    terminal controls, not pretreatment measurements.\n",
  sep = ""
)
a2 <- Anova(lm(l_db ~ GT * Tx + Sex, filter(m, mID != "4723-2")), type = 2)
cat(sprintf(
  "  influence check, excluding 4723-2 (high WT PBS animal): F(1,%d) = %.2f, p = %.3f\n",
  a2["Residuals", "Df"],
  a2["GT:Tx", "F value"],
  a2["GT:Tx", "Pr(>F)"]
))
cat("    The animal stays in the main analysis.\n")

db_bars <- as.data.frame(emmeans(m_db, ~ Tx | GT)) |>
  transmute(
    GT,
    Tx,
    mid = 10^emmean,
    lo = 10^(emmean - SE),
    hi = 10^(emmean + SE)
  )
db_note <- sprintf(
  "treatment × genotype %s\nPKO %.2f× (%.2f-%.2f)\nWT %.2f× (%.2f-%.2f), Sidak",
  fmt_p(Anova(m_db, type = 2)["GT:Tx", "Pr(>F)"]),
  10^ct_db$estimate[ct_db$GT == "PKO"],
  10^ct_db$lower.CL[ct_db$GT == "PKO"],
  10^ct_db$upper.CL[ct_db$GT == "PKO"],
  10^ct_db$estimate[ct_db$GT == "WT"],
  10^ct_db$lower.CL[ct_db$GT == "WT"],
  10^ct_db$upper.CL[ct_db$GT == "WT"]
)
p_db <- panel(
  mutate(m, y = db_per_ng_ul),
  db_bars,
  note = db_note,
  ylab = "Aggregated α-Syn\n(signal per ng/µl protein)",
  trans = "log10",
  ybreaks = c(0.05, 0.1, 0.25, 0.5, 1, 2.5),
  ylabels = c("0.05", "0.1", "0.25", "0.5", "1", "2.5")
)
PANELS$dotblot <- p_db
print(db_bars, digits = 3)

m_il <- lm(l_il1b ~ GT * Tx + Sex, m)
m_il0 <- lm(l_il1b ~ GT + Tx + Sex, m)
rule("log10(duodenal IL-1beta, pg/mg) ~ GT * Tx + Sex")
print(Anova(m_il, type = 2))

ci_il <- confint(m_il0)["TxPFF", ]
cat(sprintf(
  "\n  additive pooled PFF/PBS ratio %.2f (95%% CI %.2f to %.2f), p = %.3f  [n = %d]\n",
  10^coef(m_il0)["TxPFF"],
  10^ci_il[1],
  10^ci_il[2],
  summary(m_il0)$coefficients["TxPFF", 4],
  nrow(m)
))

ct_il <- summary(
  contrast(emmeans(m_il, ~ Tx | GT), "revpairwise"),
  infer = TRUE,
  adjust = "sidak",
  by = NULL
) |>
  as.data.frame()
cat("  within-genotype contrasts, Sidak, back-transformed as ratios:\n")
for (i in seq_len(nrow(ct_il))) {
  cat(sprintf(
    "    %-3s ratio %.2f (95%% CI %.2f to %.2f), p = %.3f   [log10 %+.3f]\n",
    as.character(ct_il$GT[i]),
    10^ct_il$estimate[i],
    10^ct_il$lower.CL[i],
    10^ct_il$upper.CL[i],
    ct_il$p.value[i],
    ct_il$estimate[i]
  ))
}

sr <- survreg(
  Surv(
    ifelse(m$il1b_censored, log10(m$il1b_lloq_pg_mg), m$l_il1b),
    ifelse(m$il1b_censored, 0, 1),
    type = "left"
  ) ~ GT * Tx + Sex,
  data = m,
  dist = "gaussian"
)
cat(sprintf(
  "\n  left-censored (Tobit) regression, each animal's own limit: interaction p = %.3f\n",
  summary(sr)$table["GTPKO:TxPFF", "p"]
))

cat("\n  denominator diagnostic: protein is not flat across groups either\n")
print(Anova(lm(log10(il1b_protein_mg_ml) ~ GT * Tx + Sex, m), type = 2))
cat(
  "    So part of any IL-1beta group pattern is a denominator effect. No clear\n",
  "    group difference was detected; that is not equivalence, and not an\n",
  "    absence of inflammation.\n",
  sep = ""
)

il_bars <- as.data.frame(emmeans(m_il, ~ Tx | GT)) |>
  transmute(
    GT,
    Tx,
    mid = 10^emmean,
    lo = 10^(emmean - SE),
    hi = 10^(emmean + SE)
  )
il_note <- sprintf(
  "pooled %.2f× (%.2f-%.2f)\n%s; interaction %s",
  10^coef(m_il0)["TxPFF"],
  10^ci_il[1],
  10^ci_il[2],
  fmt_p(summary(m_il0)$coefficients["TxPFF", 4]),
  fmt_p(Anova(m_il, type = 2)["GT:Tx", "Pr(>F)"])
)
p_il <- panel(
  mutate(m, y = il1b_pg_mg_used, censored = il1b_censored),
  il_bars,
  ylab = "Duodenal IL-1β\n(pg per mg protein)",
  trans = "log10",
  ybreaks = c(2, 5, 10, 20, 50),
  ylabels = c("2", "5", "10", "20", "50"),
  note = il_note,
  open = "censored"
)
PANELS$il1b <- p_il

rule("IL-1beta against aggregated alpha-synuclein")
for (s in list(
  list("all animals", m),
  list("excluding 9 censored", filter(m, !il1b_censored)),
  list("excluding 4723-2", filter(m, mID != "4723-2")),
  list("PKO animals only", filter(m, GT == "PKO"))
)) {
  ct2 <- suppressWarnings(cor.test(
    s[[2]]$l_db,
    s[[2]]$l_il1b,
    method = "spearman"
  ))
  cat(sprintf(
    "  %-21s n = %2d  rho = %+.3f  p = %.4f\n",
    s[[1]],
    nrow(s[[2]]),
    ct2$estimate,
    ct2$p.value
  ))
}
crc <- m |>
  group_by(GT, Tx) |>
  mutate(ldc = l_db - mean(l_db), lcc = l_il1b - mean(l_il1b)) |>
  ungroup()
r_ctr <- suppressWarnings(cor.test(crc$ldc, crc$lcc, method = "spearman"))
cat(sprintf(
  "  %-21s n = %2d  rho = %+.3f  p = %.4f   <- regenerated, not carried over\n",
  "group-centered",
  nrow(crc),
  r_ctr$estimate,
  r_ctr$p.value
))
cat(
  "    Group centring means log10, subtract the genotype-by-treatment cell mean,\n",
  "    then rank. It is not a partial Pearson correlation, and it does not\n",
  "    resolve the shared protein denominator.\n",
  sep = ""
)

fa <- lm(l_il1b ~ l_db + GT * Tx + Sex, m)
co <- summary(fa)$coefficients["l_db", ]
cat(sprintf(
  "\n  adjusted log-linear association: slope %.2f, p = %.5f, partial r = %.3f (residual df %d)\n",
  co[1],
  co[4],
  sqrt(co[3]^2 / (co[3]^2 + fa$df.residual)),
  fa$df.residual
))
cat(
  "    Does not show inflammasome activation, and does not establish that\n",
  "    aggregates cause cytokine production or the reverse.\n",
  sep = ""
)

rule("duodenal readouts against brainstem inclusion rate, PFF animals only")
pf <- filter(m, Tx == "PFF", !is.na(bs_rate_exact))
for (v in c("l_db", "l_il1b")) {
  ct3 <- suppressWarnings(cor.test(
    pf$bs_rate_exact,
    pf[[v]],
    method = "spearman"
  ))
  cat(sprintf(
    "  brainstem rate vs %-7s n = %d  rho = %+.3f  p = %.3f\n",
    v,
    nrow(pf),
    ct3$estimate,
    ct3$p.value
  ))
}
cat(
  "  Exploratory, n = 18. The IL-1beta estimate is compatible with a positive\n",
  "  relationship. Neither supports calling intestinal and central pathology\n",
  "  'uncoupled', and neither gets a figure panel.\n",
  sep = ""
)

r_all <- suppressWarnings(cor.test(m$l_db, m$l_il1b, method = "spearman"))
cr_note <- sprintf(
  "Spearman ρ = %.2f, %s\ngroup-centered ρ = %.2f, %s",
  r_all$estimate,
  fmt_p(r_all$p.value),
  r_ctr$estimate,
  fmt_p(r_ctr$p.value)
)
p_cr <- ggplot(
  mutate(m, GTd = factor(as.character(GT), GT_DISP)),
  aes(db_per_ng_ul, il1b_pg_mg_used)
) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    colour = "grey60",
    linewidth = 0.4
  ) +
  geom_point(
    aes(colour = Tx, shape = interaction(GTd, il1b_censored)),
    size = 1.3,
    stroke = 0.4,
    alpha = 0.9
  ) +
  scale_shape_manual(
    values = c(PKO.FALSE = 15, WT.FALSE = 16, PKO.TRUE = 0, WT.TRUE = 1),
    guide = "none"
  ) +
  scale_colour_manual(values = TX_COL, guide = "none") +
  scale_x_log10(
    breaks = c(0.05, 0.1, 0.25, 0.5, 1, 2.5),
    labels = c("0.05", "0.1", "0.25", "0.5", "1", "2.5")
  ) +
  scale_y_log10(breaks = c(2, 5, 10, 20, 50), labels = c("2", "5", "10", "20", "50")) +
  labs(
    x = "Aggregated α-Syn (per ng/µl)",
    y = "Duodenal IL-1β (pg/mg)",
    caption = cr_note
  ) +
  theme_panel() +
  theme(
    axis.text.x = element_text(face = "plain", size = BASE * 0.95, colour = "grey20"),
    axis.title.x = element_text(size = BASE, margin = margin(t = 2))
  )
PANELS$db_il1b <- p_cr

b <- filter(m, !is.na(beam_eps_30dpi), !is.na(beam_eps_0dpi))
cat(sprintf(
  "  n = %d mice; one trial excluded (4718-1, 30 dpi, trial 5), the mouse retained\n",
  nrow(b)
))
m_bm <- lm(beam_eps_30dpi ~ beam_eps_0dpi + Tx * GT + Sex, b)
m_bm0 <- lm(beam_eps_30dpi ~ beam_eps_0dpi + Tx + GT + Sex, b)
rule("errors per step at 30 dpi ~ baseline + Tx * GT + Sex")
print(Anova(m_bm, type = 2))

ci_bm <- confint(m_bm0)["TxPFF", ]
cat(sprintf(
  "\n  ADDITIVE baseline-adjusted pooled PFF effect: %+.4f errors/step (95%% CI %+.4f to %+.4f), p = %.4f\n",
  coef(m_bm0)["TxPFF"],
  ci_bm[1],
  ci_bm[2],
  summary(m_bm0)$coefficients["TxPFF", 4]
))
cat("    Estimate, interval and p-value regenerated together from one model, for the legend.\n")

ct_bm <- summary(
  contrast(emmeans(m_bm, ~ Tx | GT), "revpairwise"),
  infer = TRUE,
  adjust = "sidak",
  by = NULL
) |>
  as.data.frame()
cat("\n  within-genotype contrasts, Sidak over the two comparisons:\n")
for (i in seq_len(nrow(ct_bm))) {
  cat(sprintf(
    "    %-3s %+.4f errors/step (95%% CI %+.4f to %+.4f), p = %.4f\n",
    as.character(ct_bm$GT[i]),
    ct_bm$estimate[i],
    ct_bm$lower.CL[i],
    ct_bm$upper.CL[i],
    ct_bm$p.value[i]
  ))
}
cat(
  "    Beam impairment is detected across the experiment. The within-PKO\n",
  "    contrast is inconclusive after adjustment, so there is no established\n",
  "    motor deficit specific to PKO mice.\n",
  sep = ""
)

cat(sprintf(
  "\n  sensitivity, adding 30 dpi traversal time to the full model: treatment p = %.5f\n",
  Anova(
    lm(beam_eps_30dpi ~ beam_eps_0dpi + beam_time_30dpi + Tx * GT + Sex, b),
    type = 2
  )["Tx", "Pr(>F)"]
))
cat("    Traversal time is post-treatment, so this is not automatically less biased.\n")

rule("traversal time as its own outcome: the p depends on the specification")
for (f in list(
  "Tx*GT + Sex + beam_time_0dpi",
  "Tx*GT + Sex",
  "Tx+GT + Sex + beam_time_0dpi",
  "Tx*GT + beam_time_0dpi",
  "Tx"
)) {
  a <- Anova(
    lm(reformulate(strsplit(f, " \\+ ")[[1]], "beam_time_30dpi"), b),
    type = 2
  )
  cat(sprintf("  %-32s Tx p = %.3f\n", f, a["Tx", "Pr(>F)"]))
}
cat("  Exploratory traversal-time models are not reported in the manuscript.\n")

rule("beam errors against brainstem burden among PFF-injected mice")
pbm <- filter(m, Tx == "PFF", !is.na(bs_rate_exact), !is.na(beam_eps_30dpi))
ct4 <- suppressWarnings(cor.test(
  pbm$bs_rate_exact,
  pbm$beam_eps_30dpi,
  method = "spearman"
))
cat(sprintf(
  "  n = %d  rho = %+.3f  p = %.3f -- NEGATIVE\n",
  nrow(pbm),
  ct4$estimate,
  ct4$p.value
))
cat("  This exploratory inverse association cannot establish causation.\n")

bm_bars <- as.data.frame(emmeans(m_bm, ~ Tx | GT)) |>
  transmute(GT, Tx, mid = emmean, lo = emmean - SE, hi = emmean + SE)
bm_note <- sprintf(
  "full cohort %+.3f (%.3f–%.3f)\n%s\ninteraction %s",
  coef(m_bm0)["TxPFF"],
  ci_bm[1],
  ci_bm[2],
  fmt_p(summary(m_bm0)$coefficients["TxPFF", 4]),
  fmt_p(Anova(m_bm, type = 2)["Tx:GT", "Pr(>F)"])
)
p_bm <- panel(
  mutate(b, y = beam_eps_30dpi),
  bm_bars,
  ylab = "Beam errors per step\n(30 dpi)",
  ybreaks = seq(0, 0.2, 0.05),
  note = bm_note
)
PANELS$beam <- p_bm
print(bm_bars, digits = 3)

bw <- read_csv(dpath("body_weight.csv"), show_col_types = FALSE) |>
  mutate(GT = factor(GT, GT_LEV), Tx = factor(Tx, TX_LEV), Sex = factor(Sex))
check_mice(bw, "mID", "body weight")
cat(sprintf(
  "  all %d mice survived to 30 dpi; nine timepoints 0-30 dpi, %d missing cell (4717-5 at 18 dpi)\n",
  nrow(bw),
  sum(is.na(dplyr::select(bw, matches("^bw_[0-9]+$"))))
))

m_bw <- lm(bw_pct_change_30dpi ~ Tx * GT + Sex, bw)
rule("body weight, percent change 0 -> 30 dpi ~ Tx * GT + Sex")
print(Anova(m_bw, type = 2))
ct_bw <- summary(contrast(emmeans(m_bw, ~Tx), "revpairwise"), infer = TRUE)
cat(sprintf(
  "\n  equally weighted marginal PFF - PBS: %+.1f points (95%% CI %+.1f to %+.1f), p = %.3f\n",
  ct_bw$estimate,
  ct_bw$lower.CL,
  ct_bw$upper.CL,
  ct_bw$p.value
))
cat("  The marginal contrast weights the genotypes equally. The Type II test uses different weights.\n")

print(
  bw |>
    mutate(GT = factor(as.character(GT), GT_DISP)) |>
    group_by(GT, Tx) |>
    summarise(
      n = n(),
      bw_0 = mean(bw_0),
      bw_30 = mean(bw_30),
      pct_change = mean(bw_pct_change_30dpi),
      .groups = "drop"
    ) |>
    as.data.frame(),
  digits = 3
)

rule("fecal output and water content, baseline-adjusted linear models")
for (v in c(
  "pellets_14dpi",
  "pellets_30dpi",
  "fecal_moist_14dpi",
  "fecal_moist_30dpi"
)) {
  base <- if (grepl("pellets", v)) "pellets_0dpi" else "fecal_moist_0dpi"
  dd <- m[!is.na(m[[v]]) & !is.na(m[[base]]), ]
  aliased <- any(table(dd$GT, dd$Tx) == 0)
  form <- if (aliased) c("Tx", "GT", "Sex", base) else c("Tx*GT", "Sex", base)
  a <- Anova(lm(reformulate(form, v), dd), type = 2)
  cat(sprintf(
    "  %-18s n = %2d  %-26s Tx p = %.3f  GT p = %.3f  interaction %s\n",
    v,
    nrow(dd),
    if (aliased) "REDUCED additive model" else "full model",
    a["Tx", "Pr(>F)"],
    a["GT", "Pr(>F)"],
    if (aliased) "not estimable" else sprintf("p = %.3f", a["Tx:GT", "Pr(>F)"])
  ))
  if (aliased) {
    cat("      cells with no animals:\n")
    print(table(dd$GT, dd$Tx))
  }
}
cat("  The complete-case moisture models have an empty genotype-by-treatment cell.\n",
    "  Only additive models can be estimated for these outcomes.\n", sep = "")

cat(sprintf(
  "  pellet output had little within-animal stability 0 to 30 dpi: rho = %.2f\n",
  suppressWarnings(cor(
    m$pellets_0dpi,
    m$pellets_30dpi,
    method = "spearman",
    use = "complete.obs"
  ))
))

rule("sex main effect and treatment x sex, every outcome")
f_full <- glm.nb(bs_marks ~ Tx * GT + Sex + offset(log(bs_exposure)), bs)
f_sex <- glm.nb(bs_marks ~ Tx * Sex + GT + offset(log(bs_exposure)), bs)
f_add <- glm.nb(bs_marks ~ Tx + GT + Sex + offset(log(bs_exposure)), bs)
cat(sprintf(
  "  %-22s male/female RR %.2f  p = %.3f | Tx:Sex p = %.3f\n",
  "brainstem (NB)",
  exp(coef(f_full)["SexM"]),
  summary(f_full)$coefficients["SexM", 4],
  anova(f_add, f_sex)$`Pr(Chi)`[2]
))
sex_rows <- list(
  list("DMV optical density", od, y ~ Tx * GT + Sex, y ~ Tx * Sex + GT),
  list("dot blot log10", m, l_db ~ Tx * GT + Sex, l_db ~ Tx * Sex + GT),
  list("IL-1beta log10", m, l_il1b ~ Tx * GT + Sex, l_il1b ~ Tx * Sex + GT),
  list(
    "beam eps 30 dpi",
    b,
    beam_eps_30dpi ~ beam_eps_0dpi + Tx * GT + Sex,
    beam_eps_30dpi ~ beam_eps_0dpi + Tx * Sex + GT
  ),
  list(
    "pellets 30 dpi",
    filter(m, !is.na(pellets_30dpi), !is.na(pellets_0dpi)),
    pellets_30dpi ~ pellets_0dpi + Tx * GT + Sex,
    pellets_30dpi ~ pellets_0dpi + Tx * Sex + GT
  ),
  list(
    "body weight % change",
    bw,
    bw_pct_change_30dpi ~ Tx * GT + Sex,
    bw_pct_change_30dpi ~ Tx * Sex + GT
  )
)
for (r in sex_rows) {
  fit <- lm(r[[3]], r[[2]])
  fi <- lm(r[[4]], r[[2]])
  co <- summary(fit)$coefficients["SexM", ]
  ci <- confint(fit)["SexM", ]
  cat(sprintf(
    "  %-22s male-female %+8.4f (%+.4f to %+.4f) p = %.3f | Tx:Sex p = %.3f\n",
    r[[1]],
    co[1],
    ci[1],
    ci[2],
    co[4],
    summary(fi)$coefficients["TxPFF:SexM", 4]
  ))
}
cat("  These sex effects and treatment-by-sex interactions are exploratory.\n")

flip <- function(d) mutate(d, GT = factor(as.character(GT), GT_DISP))
# brainstem: within-genotype rate ratios and the pooled effect
f_rev <- glm.nb(bs_marks ~ Tx * GT + Sex + offset(log(bs_exposure)), flip(bs))
ct_rev <- summary(
  contrast(emmeans(f_rev, ~ Tx | GT, offset = 0), "revpairwise", by = "GT"),
  type = "response"
) |>
  as.data.frame()
d1 <- max(abs(
  sort(ct_rev$ratio) - sort(ct_bs$ratio)
))
f0_rev <- glm.nb(bs_marks ~ Tx + GT + Sex + offset(log(bs_exposure)), flip(bs))
d2 <- abs(coef(f0_rev)["TxPFF"] - coef(m_bs0)["TxPFF"])
# OD, dot blot, IL-1beta, beam: pooled treatment coefficients and interaction p
d3 <- max(
  abs(coef(lm(y ~ Tx + GT + Sex, flip(od)))["TxPFF"] - coef(m_od0)["TxPFF"]),
  abs(coef(lm(l_db ~ GT + Tx + Sex, flip(m)))["TxPFF"] - coef(lm(l_db ~ GT + Tx + Sex, m))["TxPFF"]),
  abs(coef(lm(l_il1b ~ GT + Tx + Sex, flip(m)))["TxPFF"] - coef(m_il0)["TxPFF"]),
  abs(
    coef(lm(beam_eps_30dpi ~ beam_eps_0dpi + Tx + GT + Sex, flip(b)))["TxPFF"] -
      coef(m_bm0)["TxPFF"]
  )
)
d4 <- max(
  abs(Anova(lm(l_db ~ GT * Tx + Sex, flip(m)), type = 2)["GT:Tx", "Pr(>F)"] -
    Anova(m_db, type = 2)["GT:Tx", "Pr(>F)"]),
  abs(Anova(lm(y ~ Tx * GT + Sex, flip(od)), type = 2)["Tx:GT", "Pr(>F)"] -
    Anova(m_od, type = 2)["Tx:GT", "Pr(>F)"])
)
cat(sprintf(
  "  max |diff| under reversed genotype levels:\n    within-genotype rate ratios %.2e\n    pooled brainstem log RR  %.2e\n    pooled Tx coefficients   %.2e\n    interaction p-values     %.2e\n",
  d1,
  d2,
  d3,
  d4
))
stopifnot(d1 < 1e-6, d2 < 1e-8, d3 < 1e-8, d4 < 1e-8)
cat("  PKO-first display is cosmetic, as intended.\n")

OUTDIR <- file.path(RESULTS, "panels")
dir.create(OUTDIR, showWarnings = FALSE)
saveRDS(PANELS, file.path(OUTDIR, "panels.rds"))
for (nm in names(PANELS)) {
  ggsave(
    file.path(OUTDIR, paste0(nm, ".pdf")),
    PANELS[[nm]],
    width = 2.4,
    height = 2.5,
    device = cairo_pdf
  )
  ggsave(
    file.path(OUTDIR, paste0(nm, ".png")),
    PANELS[[nm]],
    width = 2.4,
    height = 2.5,
    dpi = 300,
    bg = "white"
  )
}
cat("wrote", length(PANELS), "panels and panels.rds to", normalizePath(OUTDIR), "\n")
cat(paste(" ", sort(list.files(OUTDIR)), collapse = "\n"), "\n")

# A flat transcript of the quantities the reframed manuscript quotes, so a
# sentence in the draft can be traced to a model without rerunning anything.
NUM <- file.path(RESULTS, "reframe_numbers.txt")
con <- file(NUM, "w")
w <- function(...) cat(..., "\n", sep = "", file = con)
w("PKO manuscript estimates, ", format(Sys.time(), "%Y-%m-%d %H:%M"))
w("Generated by code/main_analysis.R. Input checksums are in source_manifest.csv.")
w("")
w("DESIGN  WT 8 PBS / 6 PFF, PKO 9 PBS / 14 PFF; 37 mice, 35 brainstem-assessable")
w("")
w("BRAINSTEM pS129 inclusions, negative binomial, offset log assessable sections")
w(sprintf("  n = %d mice, %d inclusions, exposure %.2f-%.2f sections", nrow(bs), sum(bs$bs_marks), min(bs$bs_exposure), max(bs$bs_exposure)))
for (g in c("PKO", "WT")) {
  r <- ct_bs[as.character(ct_bs$GT) == g, ]
  w(sprintf("  %s PFF/PBS rate ratio %.2f (95%% CI %.2f-%.2f), p = %.4f [full model, no multiplicity adjustment]", g, r$ratio, r$asymp.LCL, r$asymp.UCL, r$p.value))
}
w(sprintf("  pooled PFF rate ratio %.2f (95%% CI %.2f-%.2f), p = %.5f [additive model]", rr[1], rr[2], rr[3], summary(m_bs0)$coefficients["TxPFF", 4]))
w(sprintf("  interaction LR p = %.3f; PKO fold / WT fold %.2f (profile 95%% CI %.2f-%.2f)", p_i, rrr[1], rrr[2], rrr[3]))
w(sprintf("  PKO-only sensitivity fit: rate ratio %.2f (95%% CI %.2f-%.2f), p = %.4f, n = %d, theta %.3f", rr_p[1], rr_p[2], rr_p[3], summary(m_pko)$coefficients["TxPFF", 4], nrow(pko), m_pko$theta))
for (g in c("PKO", "WT")) {
  d <- filter(bs, GT == g)
  w(sprintf("  %s any inclusion: %d/%d PFF vs %d/%d PBS, Fisher p = %.4f (descriptive)", g, sum(d$pos[d$Tx == "PFF"]), sum(d$Tx == "PFF"), sum(d$pos[d$Tx == "PBS"]), sum(d$Tx == "PBS"), fisher.test(table(d$Tx, d$pos))$p.value))
}
w(sprintf("  pooled any inclusion: %d/%d PFF vs %d/%d PBS, Fisher p = %.4f", sum(bs$pos[bs$Tx == "PFF"]), sum(bs$Tx == "PFF"), sum(bs$pos[bs$Tx == "PBS"]), sum(bs$Tx == "PBS"), fisher.test(table(bs$Tx, bs$pos))$p.value))
w(sprintf("  DMV share of inclusions %.1f%%", PCT_DMV))
w("")
w("DMV OPTICAL DENSITY (area-weighted od_bg_corr x1000), n = 35")
w(sprintf("  additive pooled PFF %+.2f (95%% CI %+.2f-%+.2f), p = %.4f", coef(m_od0)["TxPFF"], ci_od[1], ci_od[2], summary(m_od0)$coefficients["TxPFF", 4]))
w(sprintf("  full-model Tx F(1,%d) = %.3f, p = %.4f; interaction p = %.3f", m_od$df.residual, Anova(m_od, type = 2)["Tx", "F value"], Anova(m_od, type = 2)["Tx", "Pr(>F)"], Anova(m_od, type = 2)["Tx:GT", "Pr(>F)"]))
w("")
w("DUODENAL DOT BLOT, log10, n = 37")
w(sprintf("  interaction F(1,%d) = %.2f, p = %.4f", Anova(m_db, type = 2)["Residuals", "Df"], Anova(m_db, type = 2)["GT:Tx", "F value"], Anova(m_db, type = 2)["GT:Tx", "Pr(>F)"]))
for (i in seq_len(nrow(ct_db))) {
  w(sprintf("  %s PFF/PBS ratio %.2f (95%% CI %.2f-%.2f), Sidak p = %.3f", as.character(ct_db$GT[i]), 10^ct_db$estimate[i], 10^ct_db$lower.CL[i], 10^ct_db$upper.CL[i], ct_db$p.value[i]))
}
w("")
w("DUODENAL IL-1BETA, protein-normalized, n = 37, nine censored")
w(sprintf("  pooled PFF/PBS ratio %.2f (95%% CI %.2f-%.2f), p = %.3f", 10^coef(m_il0)["TxPFF"], 10^ci_il[1], 10^ci_il[2], summary(m_il0)$coefficients["TxPFF", 4]))
w(sprintf("  full-model Tx p = %.3f, GT p = %.3f, interaction p = %.3f; Tobit interaction p = %.3f", Anova(m_il, type = 2)["Tx", "Pr(>F)"], Anova(m_il, type = 2)["GT", "Pr(>F)"], Anova(m_il, type = 2)["GT:Tx", "Pr(>F)"], summary(sr)$table["GTPKO:TxPFF", "p"]))
w(sprintf("  Spearman with aggregates rho = %.3f, p = %.4f; group-centered rho = %.3f, p = %.4f", r_all$estimate, r_all$p.value, r_ctr$estimate, r_ctr$p.value))
w("")
w("BEAM, errors per step at 30 dpi, n = 37")
w(sprintf("  additive pooled PFF %+.4f (95%% CI %+.4f-%+.4f), p = %.4f", coef(m_bm0)["TxPFF"], ci_bm[1], ci_bm[2], summary(m_bm0)$coefficients["TxPFF", 4]))
w(sprintf("  full-model Tx F(1,%d) = %.2f, p = %.5f; interaction p = %.3f", m_bm$df.residual, Anova(m_bm, type = 2)["Tx", "F value"], Anova(m_bm, type = 2)["Tx", "Pr(>F)"], Anova(m_bm, type = 2)["Tx:GT", "Pr(>F)"]))
for (i in seq_len(nrow(ct_bm))) {
  w(sprintf("  %s %+.4f errors/step (95%% CI %+.4f-%+.4f), Sidak p = %.4f", as.character(ct_bm$GT[i]), ct_bm$estimate[i], ct_bm$lower.CL[i], ct_bm$upper.CL[i], ct_bm$p.value[i]))
}
w("")
w("BODY WEIGHT, percent change to 30 dpi, n = 37, all survived")
w(sprintf("  marginal PFF-PBS %+.1f points (95%% CI %+.1f-%+.1f), p = %.3f", ct_bw$estimate, ct_bw$lower.CL, ct_bw$upper.CL, ct_bw$p.value))
close(con)
cat("wrote", normalizePath(NUM), "\n")
writeLines(readLines(NUM))

sessionInfo()
writeLines(capture.output(sessionInfo()), file.path(RESULTS, "sessionInfo.txt"))
