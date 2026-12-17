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
permutation_summary <- data.frame(
  p = mean(abs(perm) >= abs(obs), na.rm = TRUE),
  finite = sum(is.finite(perm)),
  flagged = sum(lengths(issues) > 0)
)
if (any(lengths(issues))) print(sort(table(unlist(issues)), decreasing = TRUE))
