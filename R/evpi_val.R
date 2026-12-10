# evpi_val(), mu_max_trunc_bvn() and calc_NB_moments(), moved from predtools
# (resplab/predtools, R/voipred.R at 4db6549), where they are now defunct and
# point here. The arguments and output columns are those of predtools, so code
# written for predtools (e.g. that of Sadatsafavi et al. 2023) runs unchanged.
# The asymptotic method (2D unit normal loss integral) is by Tae Yoon (Harry)
# Lee. Changes from predtools: `method` is matched with match.arg() (the
# default errored); with `weights`, the asymptotic net benefit is a weighted
# mean (it was divided by the number of patients); a failed integral gives NA
# with a warning (it silently gave 0).

#' EVPI for model validation, with predtools' interface
#'
#' The expected value of perfect information (EVPI) for the external
#' validation of a risk prediction model with a binary outcome, from the
#' outcomes and predicted risks, as `evpi_val()` of the predtools package
#' (Sadatsafavi et al. 2023), where it is now defunct. It takes the same
#' arguments and returns the same columns, so code written for predtools runs
#' unchanged.
#'
#' EVPI compares three strategies at each threshold \eqn{z}: using the model
#' (treat if the predicted risk is above \eqn{z}), treating all and treating
#' none:
#' \deqn{EVPI = E\{\max(NB_{model}, NB_{all}, 0)\} -
#'              \max\{E(NB_{model}), E(NB_{all}), 0\}.}
#' The expectations are over the uncertainty about the net benefits, given by
#' `method`:
#' * `"bootstrap"`: the ordinary bootstrap, with `n_sim` draws;
#' * `"bayesian_bootstrap"`: the Bayesian bootstrap, with `n_sim` draws;
#' * `"asymptotic"`: no draws. The net benefits of the model and of treating
#'   all are taken to be bivariate normal, with the means, standard deviations
#'   and correlation of [calc_NB_moments()], and the expected maximum is
#'   computed in closed form by the two-dimensional unit normal loss integral
#'   of [mu_max_trunc_bvn()] (Tae Yoon (Harry) Lee).
#'
#' For new analyses, [nb_val()] and [evpi()] give the same EVPI from the
#' bootstrap methods (and its posterior with a prior), for several models and
#' for survival and competing-risks outcomes, with relative EVPI, P(useful),
#' P(best), plots and summaries.
#'
#' Changes from predtools: `method` defaults to `"bootstrap"` (in predtools,
#' calling without `method` gave an error); with `weights`, the net benefit of
#' the asymptotic method is a weighted mean (in predtools it was divided by the
#' number of patients, not the sum of the weights); and where the integral of
#' the asymptotic method fails, `ENB_perfect` and `EVPIv` are `NA`, with a
#' warning (in predtools, `ENB_perfect` silently became 0).
#'
#' @param Y Binary outcome (0/1), one per patient.
#' @param pi Predicted risks, one per patient.
#' @param method `"bootstrap"` (default), `"bayesian_bootstrap"` or
#'   `"asymptotic"`.
#' @param n_sim Number of bootstrap draws (bootstrap methods only).
#' @param zs Risk thresholds at which EVPI is calculated.
#' @param weights Optional observation weights, one per patient.
#' @return A data frame with one row per threshold. For the bootstrap methods,
#'   columns `z` (threshold), `ENB_model`, `ENB_all` (expected net benefit of
#'   the model and of treating all), `ENB_current`, `ENB_perfect`, `EVPIv`
#'   (EVPI) and `p_useful` (the share of draws in which the model has the
#'   highest net benefit, counting ties as useful; [evpi()] does not count
#'   ties); for `"asymptotic"`, columns `z`, `ENB_perfect`, `ENB_current` and
#'   `EVPIv`.
#' @references Sadatsafavi M, Lee TY, Wynants L, Vickers AJ, Gustafson P.
#'   Value-of-information analysis for external validation of risk prediction
#'   models. Medical Decision Making 2023; 43(5): 564-575.
#' @seealso [evpi()] with [nb_val()], [mu_max_trunc_bvn()],
#'   [calc_NB_moments()]
#' @examples
#' g <- gusto[1:5000, ]
#' val <- gusto[5001:5500, ]
#' fit <- glm(day30 ~ age + Killip + sysbp + pulse, family = binomial, data = g)
#' p <- predict(fit, newdata = val, type = "response")
#' zs <- c(0.01, 0.02, 0.03, 0.05)
#' evpi_val(val$day30, p, method = "asymptotic", zs = zs)
#' set.seed(1)
#' evpi_val(val$day30, p, method = "bayesian_bootstrap", n_sim = 500, zs = zs)
#' @export
evpi_val <- function(Y, pi, method = c("bootstrap", "bayesian_bootstrap", "asymptotic"),
                     n_sim = 1000, zs = (0:99) / 100, weights = NULL) {
  method <- match.arg(method)
  n <- length(Y)

  if (method == "asymptotic") {
    if (is.null(weights)) weights <- rep(1, n)
    sw <- sum(weights)
    ENB_perfect <- ENB_current <- rep(0, length(zs))
    failed <- logical(length(zs))
    for (j in seq_along(zs)) {
      NB_model <- sum(weights * (pi > zs[j]) * (Y - (1 - Y) * zs[j] / (1 - zs[j]))) / sw
      NB_all <- sum(weights * (Y - (1 - Y) * zs[j] / (1 - zs[j]))) / sw
      ENB_current[j] <- max(0, NB_model, NB_all)
      parms <- calc_NB_moments(Y, pi, zs[j], weights)
      if (is.na(parms[5])) {
        ENB_perfect[j] <- ENB_current[j]
      } else {
        parms[5] <- min(max(parms[5], -0.999999), 0.999999)
        ENB_perfect[j] <- tryCatch(
          mu_max_trunc_bvn(parms[1], parms[2], parms[3], parms[4], parms[5]),
          error = function(e) {
            failed[j] <<- TRUE
            NA_real_
          })
      }
    }
    if (any(failed))
      warning("The expected maximum net benefit could not be computed at ",
              if (sum(failed) == 1) "threshold " else "thresholds ",
              paste(zs[failed], collapse = ", "),
              "; ENB_perfect and EVPIv are NA there.", call. = FALSE)
    return(data.frame(z = zs, ENB_perfect = unname(ENB_perfect), ENB_current = ENB_current,
                      EVPIv = unname(ENB_perfect) - ENB_current))
  }

  NB_model <- NB_all <- matrix(0, n_sim, ncol = length(zs))
  Bayesian_bootstrap <- method == "bayesian_bootstrap"
  for (i in seq_len(n_sim)) {
    w_x <- evpi_val_weights(n, Bayesian_bootstrap, weights = weights)
    for (j in seq_along(zs)) {
      NB_model[i, j] <- sum(w_x * (pi > zs[j]) * (Y - (1 - Y) * zs[j] / (1 - zs[j]))) / n
      NB_all[i, j] <- sum(w_x * (Y - (1 - Y) * zs[j] / (1 - zs[j]))) / n
    }
  }

  ENB_model <- ENB_all <- ENB_perfect <- ENB_current <- EVPIv <- p_useful <-
    rep(NA_real_, length(zs))
  for (i in seq_along(zs)) {
    ENB_model[i] <- mean(NB_model[, i])
    ENB_all[i] <- mean(NB_all[, i])
    ENB_perfect[i] <- mean(pmax(NB_model[, i], NB_all[, i], 0))
    ENB_current[i] <- max(ENB_model[i], ENB_all[i], 0)
    EVPIv[i] <- ENB_perfect[i] - ENB_current[i]
    p_useful[i] <- mean((pmax(NB_model[, i], NB_all[, i], 0) - NB_model[, i]) == 0)
  }
  data.frame(z = zs, ENB_model = ENB_model, ENB_all = ENB_all, ENB_current = ENB_current,
             ENB_perfect = ENB_perfect, EVPIv = EVPIv, p_useful = p_useful)
}

# predtools:::bootstrap(): the weights of one bootstrap draw (they add up to n).
evpi_val_weights <- function(n, Bayesian = FALSE, weights = NULL) {
  if (Bayesian) {
    u <- c(0, sort(stats::runif(n - 1)), 1)
    u <- (u[-1] - u[-length(u)]) * n
    if (!is.null(weights)) u <- u * weights * n / sum(u * weights)
  } else {
    if (is.null(weights)) weights <- rep(1 / n, n)
    u <- stats::rmultinom(1, n, weights)
  }
  as.vector(u)
}

#' Expected maximum of a bivariate normal and zero
#'
#' The two-dimensional unit normal loss integral (Tae Yoon (Harry) Lee):
#' \eqn{E\{\max(Y_1, Y_2, 0)\}} in closed form, for \eqn{(Y_1, Y_2)} bivariate
#' normal. With \eqn{Y_1} and \eqn{Y_2} the net benefits of two strategies
#' relative to a third (e.g. a model and treating all, relative to treating
#' none), it is the expected net benefit with perfect information, so the EVPI
#' is this minus \eqn{\max(\mu_1, \mu_2, 0)}. Used by the asymptotic method of
#' [evpi_val()]; moved from the predtools package.
#'
#' @param mu1,mu2 Means of \eqn{Y_1} and \eqn{Y_2}.
#' @param sigma1,sigma2 Standard deviations of \eqn{Y_1} and \eqn{Y_2}.
#' @param rho Correlation of \eqn{Y_1} and \eqn{Y_2}, strictly between -1 and
#'   1.
#' @param precision Numerical tolerance for testing that a quantity is 0.
#' @return The expected value, a number.
#' @references Sadatsafavi M, Lee TY, Wynants L, Vickers AJ, Gustafson P.
#'   Value-of-information analysis for external validation of risk prediction
#'   models. Medical Decision Making 2023; 43(5): 564-575.
#' @seealso [evpi_val()], [calc_NB_moments()]
#' @examples
#' # EVPI for three strategies with bivariate normal incremental net benefits
#' mu <- c(-2, 3); s <- sqrt(c(2, 4)); rho <- 0.7
#' mu_max_trunc_bvn(mu[1], mu[2], s[1], s[2], rho) - max(0, mu)
#' # the same by simulation
#' set.seed(1)
#' z1 <- rnorm(1e6); z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(1e6)
#' mean(pmax(mu[1] + s[1] * z1, mu[2] + s[2] * z2, 0)) - max(0, mu)
#' @export
mu_max_trunc_bvn <- function(mu1, mu2, sigma1, sigma2, rho, precision = .Machine$double.eps) {
  indicator <- function(condition) as.numeric(condition)

  # [uv] from 0 to infinity (abs(Q) < precision tests Q = 0)
  uv <- function(mu1, mu2, sigma1, sigma2, rho) {
    tmp1 <- sigma1 - rho * sigma2
    tmp2 <- (rho * sigma2 * mu1 - sigma1 * mu2) / (sigma1 * sigma2 * sqrt(1 - rho^2))
    mu1 * (indicator(tmp1 > precision) + indicator(abs(tmp1) < precision) * stats::pnorm(tmp2)) -
      stats::pnorm(tmp2) * (-sigma1 * stats::dnorm(-mu1 / sigma1) + mu1 * stats::pnorm(-mu1 / sigma1))
  }

  # the integral of v du from 0 to infinity
  vdu <- function(mu1, mu2, sigma1, sigma2, rho) {
    tmp1 <- sigma1 - rho * sigma2
    if (abs(tmp1) < precision) return(0)
    delta <- sign(tmp1)
    alpha <- sigma1 * mu2 - rho * sigma2 * mu1
    beta <- sigma1 * sigma2 * sqrt(1 - rho^2)
    denom <- sqrt(sigma1^2 + sigma2^2 - 2 * rho * sigma1 * sigma2)
    # correlation of the standard bivariate normal term
    sBVN_rho <- -sigma2 * sqrt(1 - rho^2) / denom
    T1 <- delta * mu1 * (stats::pnorm(delta * (mu2 - mu1) / denom) - as.numeric(mvtnorm::pmvnorm(
      lower = c(-Inf, -Inf),
      upper = c(delta * (mu2 - mu1) / denom, -delta * alpha / beta),
      mean = c(0, 0),
      sigma = matrix(c(1, sBVN_rho, sBVN_rho, 1), 2))[[1]]))
    a <- (mu2 - mu1) / tmp1
    b <- (beta / abs(tmp1)) / sigma1
    t <- sqrt(1 + b^2)
    T2 <- -delta * sigma1 / t * stats::dnorm(a / t) *
      (1 - stats::pnorm(-delta * t * alpha / beta + a * b / t))
    T1 + T2
  }

  uv(mu1, mu2, sigma1, sigma2, rho) + uv(mu2, mu1, sigma2, sigma1, rho) -
    vdu(mu1, mu2, sigma1, sigma2, rho) - vdu(mu2, mu1, sigma2, sigma1, rho)
}

#' Mean, SD and correlation of the net benefits of a model and of treating all
#'
#' The large-sample (normal) approximation to the joint distribution of the
#' net benefit of a model and of treating all at one threshold, from
#' validation data: their means, standard deviations and correlation. Used by
#' the asymptotic method of [evpi_val()]; moved from the predtools package.
#'
#' @param Y Binary outcome (0/1), one per patient.
#' @param pi Predicted risks, one per patient.
#' @param z Threshold.
#' @param weights Optional observation weights, one per patient.
#' @return A named vector: `mu1`, `mu2` (means), `sigma1`, `sigma2` (standard
#'   deviations) and `rho` (correlation); 1 is the model and 2 is treating
#'   all.
#' @references Sadatsafavi M, Lee TY, Wynants L, Vickers AJ, Gustafson P.
#'   Value-of-information analysis for external validation of risk prediction
#'   models. Medical Decision Making 2023; 43(5): 564-575.
#' @seealso [evpi_val()], [mu_max_trunc_bvn()]
#' @examples
#' val <- gusto[5001:5500, ]
#' fit <- glm(day30 ~ age + Killip, family = binomial, data = gusto[1:5000, ])
#' calc_NB_moments(val$day30, predict(fit, val, type = "response"), z = 0.05)
#' @export
calc_NB_moments <- function(Y, pi, z, weights = NULL) {
  n <- length(Y)
  a <- as.numeric(pi > z)
  if (is.null(weights)) {
    rho <- mean(Y)
    TPR <- mean(Y * a) / rho
    FPR <- mean(a * (1 - Y)) / (1 - rho)
  } else {
    rho <- stats::weighted.mean(Y, w = weights)
    TPR <- stats::weighted.mean(Y * a, w = weights) / rho
    FPR <- stats::weighted.mean(a * (1 - Y), w = weights) / (1 - rho)
  }
  tz <- z / (1 - z)

  mu <- c(rho * TPR - tz * (1 - rho) * FPR, rho - tz * (1 - rho))

  sig_Y <- rho * (1 - rho) / n
  sig_TPR <- rho * TPR * (1 - rho * TPR) / n
  sig_FPR <- (1 - rho) * FPR * (1 - (1 - rho) * FPR) / n
  sig11 <- sig_TPR + tz^2 * sig_FPR + 2 * tz * rho * (1 - rho) * TPR * FPR / n
  sig22 <- (1 + tz)^2 * sig_Y
  sig12 <- sig_Y * (1 + tz) * (TPR + tz * FPR)
  cor_coefficient <- sig12 / (sqrt(sig11) * sqrt(sig22))

  c(mu1 = mu[1], mu2 = mu[2], sigma1 = sqrt(sig11), sigma2 = sqrt(sig22), rho = cor_coefficient)
}
