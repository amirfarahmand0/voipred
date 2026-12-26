# riskRegression is an optional package: what happens without it.

without_rr <- function(env = parent.frame())
  testthat::local_mocked_bindings(rr_missing = function(...) "is not installed",
                                  .package = "voipred", .env = env)

test_that("a model that needs riskRegression says so", {
  skip_if_not_installed("ranger")
  s <- rott_split()
  rf <- ranger::ranger(survival::Surv(dtimey, death) ~ age + nodes, data = s$dev, num.trees = 10)
  without_rr()
  msg <- "ranger model, voipred needs the riskRegression package, which is not installed"
  expect_error(nb_val(s$val, rf, surv_outcome, horizon = 5, thresholds = 0.2), msg)
  expect_error(nb_val(s$val, rf, surv_outcome, horizon = 5, thresholds = 0.2),
               "install.packages\\(\"riskRegression\"\\)")
  s$val$p <- 0.3 + 0.001 * s$val$nodes
  expect_error(nb_val(s$val, list(P = "p", RF = rf), surv_outcome, horizon = 5, thresholds = 0.2),
               "\"RF\": To predict from this ranger model")
  # as a censoring model
  cens <- ranger::ranger(survival::Surv(dtimey, death == 0) ~ age, data = s$val, num.trees = 10)
  expect_error(suppressWarnings(nb_val(s$val, "p", surv_outcome, horizon = 5, thresholds = 0.2,
                                       cipcw = cipcw_control(model = cens))), msg)
  # a predict_function does without it
  expect_s3_class(nb_val(s$val, rf, surv_outcome, horizon = 5, thresholds = 0.2,
                         predict_function = function(model, newdata, ...) newdata$p),
                  "voipred_nb")
})

test_that("models with their own route do not need riskRegression", {
  s <- rott_split()
  f <- survival::Surv(dtimey, death) ~ age + nodes + grade
  models <- list(cox = survival::coxph(f, data = s$dev, x = TRUE),
                 weibull = survival::survreg(f, data = s$dev),
                 lognormal = survival::survreg(f, data = s$dev, dist = "lognormal"))
  run <- function(cipcw = NULL)
    nb_val(s$val, models, surv_outcome, horizon = 5, thresholds = c(0.2, 0.4), cipcw = cipcw)
  has <- is.null(rr_missing())
  if (has) { a <- run(); a2 <- run(~ age) }
  without_rr()
  b <- run(); b2 <- run(~ age)
  # from their definitions
  lp <- predict(models$weibull, newdata = s$val, type = "lp")
  expect_equal(unname(b$risk[, "weibull"]),
               unname(1 - exp(-exp((log(5) - lp) / models$weibull$scale))))
  if (has) {
    expect_equal(b$risk, a$risk, tolerance = 1e-8)
    expect_equal(b2$estimates, a2$estimates, tolerance = 1e-8)
  }
  g <- glm(day30 ~ age, family = binomial, data = gusto[1:1000, ])
  expect_equal(unname(nb_val(gusto[1001:1500, ], g, "day30", thresholds = 0.1)$risk[, 1]),
               unname(predict(g, gusto[1001:1500, ], type = "response")))
})

test_that("an unknown model gets the usual message, and an old version is named", {
  d <- data.frame(y = rep(0:1, 10), x = 1:20)
  unknown <- structure(list(), class = "my_model")
  without_rr()
  expect_error(nb_val(d, unknown, "y", thresholds = 0.1), "no built-in way to predict")
  testthat::local_mocked_bindings(
    rr_missing = function(...) "is too old here (2020.1.1; 2026.3.11 or later is needed)",
    .package = "voipred")
  expect_match(needs_rr_message("CSC"), "which is too old here")
})

test_that("rr_missing() checks the version", {
  skip_if_not_installed("riskRegression")
  expect_match(rr_missing(min = "9999.1.1"), "is too old here \\(.*9999.1.1 or later")
})
