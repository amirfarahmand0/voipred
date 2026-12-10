# evpi_val(), mu_max_trunc_bvn() and calc_NB_moments(), moved from predtools.
# The reference values are predtools::evpi_val() (fixtures/make_voi_reference.R).

test_that("evpi_val() equals predtools::evpi_val() for every method", {
  cs <- voi_case()
  ref <- cs$ref
  for (m in c("bootstrap", "bayesian_bootstrap")) {
    set.seed(42)
    o <- evpi_val(cs$val$day30, cs$pi, method = m, n_sim = 1000, zs = ref$zs)
    expect_named(o, c("z", "ENB_model", "ENB_all", "ENB_current", "ENB_perfect",
                      "EVPIv", "p_useful"))
    expect_equal(o, ref[[m]], tolerance = 1e-12, ignore_attr = TRUE, label = m)
  }
  o <- evpi_val(cs$val$day30, cs$pi, method = "asymptotic", zs = ref$zs)
  expect_named(o, c("z", "ENB_perfect", "ENB_current", "EVPIv"))
  expect_equal(o, ref$asymptotic, tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("evpi_val() agrees with evpi() on the same draws", {
  cs <- voi_case()
  zs <- cs$ref$zs
  res <- nb_val(cs$val, cs$fit, "day30", thresholds = zs, label = "Model")
  set.seed(5)
  o <- evpi_val(cs$val$day30, cs$pi, method = "bayesian_bootstrap", n_sim = 200, zs = zs)
  set.seed(5)
  W <- vapply(1:200, function(i) predtools_bootstrap(500, TRUE), numeric(500))
  e <- evpi_from_draws(fixed_draws(res, W = W))
  expect_equal(o$EVPIv, e$estimates$EVPI, tolerance = 1e-12)
})

test_that("the asymptotic EVPI is close to the bootstrap EVPI", {
  cs <- voi_case()
  ref <- cs$ref
  a <- evpi_val(cs$val$day30, cs$pi, method = "asymptotic", zs = ref$zs)
  expect_true(all(a$EVPIv >= -1e-12))
  expect_equal(a$EVPIv, ref$bayesian_bootstrap$EVPIv, tolerance = 0.3)
})

test_that("evpi_val() fixes: default method, weighted mean, failed integral", {
  cs <- voi_case()
  zs <- c(0.02, 0.1)
  # the default method is the bootstrap (predtools gave an error)
  set.seed(1)
  d <- evpi_val(cs$val$day30, cs$pi, n_sim = 50, zs = zs)
  set.seed(1)
  expect_identical(d, evpi_val(cs$val$day30, cs$pi, method = "bootstrap", n_sim = 50, zs = zs))
  expect_error(evpi_val(cs$val$day30, cs$pi, method = "monte_carlo"), "should be one of")
  # constant weights do not change the asymptotic result (predtools: scaled by them)
  a <- evpi_val(cs$val$day30, cs$pi, method = "asymptotic", zs = zs)
  a2 <- evpi_val(cs$val$day30, cs$pi, method = "asymptotic", zs = zs, weights = rep(2, 500))
  expect_equal(a2, a, tolerance = 1e-12)
  # a failed integral gives NA with a warning (predtools: ENB_perfect = 0)
  local_mocked_bindings(mu_max_trunc_bvn = function(...) stop("boom"))
  expect_warning(f <- evpi_val(cs$val$day30, cs$pi, method = "asymptotic", zs = zs),
                 "could not be computed at thresholds 0.02, 0.1")
  expect_true(all(is.na(f$ENB_perfect)) && all(is.na(f$EVPIv)))
  expect_equal(f$ENB_current, a$ENB_current)
})

test_that("mu_max_trunc_bvn() equals E{max(Y1, Y2, 0)} by simulation", {
  set.seed(3)
  z1 <- rnorm(2e6)
  z2n <- rnorm(2e6)
  for (p in list(c(-2, 3, sqrt(2), 2, 0.7), c(0.01, 0.012, 0.003, 0.004, 0.9),
                 c(0.5, -0.2, 1, 1, -0.4), c(1, 1, 2, 1, 0.5))) {
    y1 <- p[1] + p[3] * z1
    y2 <- p[2] + p[4] * (p[5] * z1 + sqrt(1 - p[5]^2) * z2n)
    sim <- mean(pmax(y1, y2, 0))
    se <- sd(pmax(y1, y2, 0)) / sqrt(2e6)
    expect_lt(abs(mu_max_trunc_bvn(p[1], p[2], p[3], p[4], p[5]) - sim), 5 * se)
  }
})

test_that("calc_NB_moments() gives the net benefits and their bootstrap SDs", {
  cs <- voi_case()
  y <- cs$val$day30
  z <- 0.05
  m <- calc_NB_moments(y, cs$pi, z)
  expect_named(m, c("mu1", "mu2", "sigma1", "sigma2", "rho"))
  nb <- function(w, a) sum(w * a * (y - (1 - y) * z / (1 - z))) / sum(w * rep(1, length(y)))
  expect_equal(unname(m["mu1"]), nb(1, cs$pi > z))
  expect_equal(unname(m["mu2"]), nb(1, 1))
  set.seed(9)
  B <- t(replicate(4000, {
    w <- predtools_bootstrap(500)
    c(nb(w, cs$pi > z), nb(w, 1))
  }))
  expect_equal(unname(m["sigma1"]), sd(B[, 1]), tolerance = 0.1)
  expect_equal(unname(m["sigma2"]), sd(B[, 2]), tolerance = 0.1)
  expect_equal(unname(m["rho"]), cor(B[, 1], B[, 2]), tolerance = 0.1)
  # with weights: weighted means
  w <- rep(c(1, 3), 250)
  mw <- calc_NB_moments(y, cs$pi, z, weights = w)
  expect_equal(unname(mw["mu1"]), nb(w, cs$pi > z))
})
