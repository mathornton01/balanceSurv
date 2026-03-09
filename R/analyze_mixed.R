# ============================================================
# analyze_mixed.R -- Approach 5: Mixed-Effects Survival Models
# ============================================================
# Accounts for hierarchical data structure (observations
# nested within clusters) using:
#   (a) GLMM via lme4 (random intercept per cluster)
#   (b) Mixed-effects Cox via coxme (optional)
# ============================================================

#' Mixed-Effects Survival Analysis
#'
#' Fits mixed-effects models that account for the hierarchical
#' structure of clustered data (e.g., patients within hospitals,
#' simulations within parameter settings).
#'
#' @param data A data frame.  Can be output from [bs_prepare()]
#'   or any data frame with the appropriate columns.
#' @param col_map A [bs_colmap()] object, or NULL for defaults.
#' @param verbose Logical, print results?  Default TRUE.
#'
#' @return A `bs_result` object with:
#'   \describe{
#'     \item{table}{Data frame with GLMM balance coefficient
#'       (log-odds), odds ratio with 95\% Wald CI, random
#'       intercept variance, and optionally Cox hazard ratio.}
#'     \item{model}{List with GLMM and/or coxme model objects.}
#'     \item{plot_data}{Data frame for plotting.}
#'   }
#'
#' @details
#' **Generalised Linear Mixed Model (GLMM).** Extends the binomial
#' GLM (see [analyze_binomial()]) with a random intercept per
#' cluster \eqn{j} (Bates et al., 2015):
#' \deqn{\text{logit}(\pi_{tj}) = \beta_0 + \beta_1 B_{tj} + u_j, \quad
#'   u_j \sim N(0, \sigma^2_u)}
#' \deqn{(N_{tj} - D_{tj}) \mid \pi_{tj} \sim \text{Binomial}(N_{tj}, \pi_{tj})}
#'
#' The random intercept \eqn{u_j} absorbs between-cluster
#' variability in baseline survival.  The fixed effect
#' \eqn{\hat{\beta}_1} estimates the within-cluster association
#' between balance and survival, adjusted for clustering.
#' Estimation uses adaptive Gauss-Hermite quadrature via the
#' BOBYQA optimiser.
#'
#' **Mixed-Effects Cox Model.** When \pkg{coxme} is available,
#' we also fit a frailty-type Cox proportional hazards model
#' (Cox, 1972; Therneau et al., 2003):
#' \deqn{h(t \mid B, u_j) = h_0(t) \exp(\beta B_{tj} + u_j)}
#' where \eqn{h_0(t)} is an unspecified baseline hazard and
#' \eqn{u_j \sim N(0, \theta)} is a cluster-specific frailty.
#' The hazard ratio \eqn{\exp(\hat{\beta})} gives the
#' multiplicative change in hazard per unit increase in balance.
#'
#' @note Requires \pkg{lme4} (Bates et al., 2015) for the GLMM
#'   and optionally \pkg{coxme} (Therneau et al., 2003) +
#'   \pkg{survival} for the Cox model.
#'
#' @references
#' Bates, D., Maechler, M., Bolker, B., and Walker, S. (2015).
#' Fitting linear mixed-effects models using lme4. *Journal of
#' Statistical Software*, 67(1), 1--48.
#'
#' Cox, D.R. (1972). Regression models and life-tables. *Journal
#' of the Royal Statistical Society: Series B*, 34(2), 187--220.
#'
#' Therneau, T.M., Grambsch, P.M., and Pankratz, V.S. (2003).
#' Penalized survival models and frailty. *Journal of
#' Computational and Graphical Statistics*, 12(1), 156--175.
#'
#' @examples
#' \dontrun{
#' # Requires lme4 for GLMM; optionally coxme for Cox model
#' data(sim_effect)
#' res <- analyze_mixed_effects(sim_effect, verbose = FALSE)
#' res$table
#' }
#'
#' @importFrom stats complete.cases coef confint.default binomial vcov pnorm
#' @export
analyze_mixed_effects <- function(data, col_map = NULL, verbose = TRUE) {
  df <- .standardize_data(data, col_map,
                          required = c("balance", "n_survived", "n_died",
                                       "timepoint", "sim"))
  df <- df[complete.cases(df[, c("balance", "n_survived", "n_died")]), ]
  df$sim_f <- factor(df$sim)

  glmm_fit  <- NULL
  coxme_fit <- NULL
  tbl_rows  <- list()

  # ----------------------------------------------------------
  # (a) GLMM via lme4
  # ----------------------------------------------------------
  has_lme4 <- requireNamespace("lme4", quietly = TRUE)

  if (has_lme4) {
    glmm_fit <- lme4::glmer(
      cbind(n_survived, n_died) ~ balance + (1 | sim_f),
      data    = df,
      family  = binomial(link = "logit"),
      control = lme4::glmerControl(optimizer = "bobyqa")
    )
    glmm_s <- summary(glmm_fit)
    fe     <- coef(glmm_s)

    or    <- exp(fe["balance", "Estimate"])
    or_ci <- exp(fe["balance", "Estimate"] +
                 c(-1, 1) * 1.96 * fe["balance", "Std. Error"])

    vc <- as.data.frame(lme4::VarCorr(glmm_fit))

    tbl_rows <- c(tbl_rows, list(
      data.frame(statistic = "GLMM balance coef (log-odds)",
                 estimate = fe["balance", "Estimate"],
                 p_value = fe["balance", "Pr(>|z|)"]),
      data.frame(statistic = "GLMM odds ratio",
                 estimate = or, p_value = NA),
      data.frame(statistic = "GLMM OR 95% CI lower",
                 estimate = or_ci[1], p_value = NA),
      data.frame(statistic = "GLMM OR 95% CI upper",
                 estimate = or_ci[2], p_value = NA),
      data.frame(statistic = "Random intercept variance",
                 estimate = vc$vcov[1], p_value = NA)
    ))
  }

  # ----------------------------------------------------------
  # (b) Mixed-effects Cox (coxme)
  # ----------------------------------------------------------
  has_coxme    <- requireNamespace("coxme", quietly = TRUE)
  has_survival <- requireNamespace("survival", quietly = TRUE)

  if (has_coxme && has_survival) {
    df$event <- as.integer(df$n_died > 0)

    tryCatch({
      coxme_fit <- coxme::coxme(
        survival::Surv(timepoint, event) ~ balance + (1 | sim_f),
        data = df
      )

      cf       <- coxme_fit$coefficients
      vcov_mat <- vcov(coxme_fit)
      se_coef  <- sqrt(diag(vcov_mat))
      z_val    <- cf["balance"] / se_coef["balance"]
      p_val    <- 2 * (1 - pnorm(abs(z_val)))
      hr       <- exp(cf["balance"])
      hr_ci    <- exp(cf["balance"] + c(-1, 1) * 1.96 * se_coef["balance"])

      tbl_rows <- c(tbl_rows, list(
        data.frame(statistic = "Cox balance coef",
                   estimate = cf["balance"], p_value = p_val),
        data.frame(statistic = "Cox hazard ratio",
                   estimate = hr, p_value = NA),
        data.frame(statistic = "Cox HR 95% CI lower",
                   estimate = hr_ci[1], p_value = NA),
        data.frame(statistic = "Cox HR 95% CI upper",
                   estimate = hr_ci[2], p_value = NA)
      ))
    }, error = function(e) {
      if (verbose) message("Cox model failed: ", e$message)
    })
  }

  if (length(tbl_rows) == 0) {
    tbl <- data.frame(statistic = "No models fitted (install lme4 and/or coxme)",
                      estimate = NA, p_value = NA,
                      stringsAsFactors = FALSE)
  } else {
    tbl <- do.call(rbind, tbl_rows)
  }

  # Ensure daily_surv_prob for plotting
  if (!"daily_surv_prob" %in% names(df) && "n_alive_start" %in% names(df)) {
    df$daily_surv_prob <- df$n_survived / df$n_alive_start
  }

  result <- .bs_result(
    approach  = "Mixed-Effects Analysis",
    table     = tbl,
    model     = list(glmm = glmm_fit, coxme = coxme_fit),
    plot_data = df[, c("balance", "daily_surv_prob"), drop = FALSE]
  )

  if (verbose) print(result)
  invisible(result)
}
