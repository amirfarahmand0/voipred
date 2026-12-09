# Results combined with c(), evpi(r1, r2), evsi(r1, r2) or plot(r1, r2) must be
# on the same patients in the same rows: the value-of-information functions
# pair the risks of every model with one copy of the outcome.

combine_case <- function() {
  g <- gusto_split()
  v <- g$val[1:1500, ]
  v$p <- unname(predict(glm(gusto_formula, family = binomial, data = g$dev), v,
                        type = "response"))
  v$p2 <- unname(predict(glm(day30 ~ age, family = binomial, data = g$dev), v,
                         type = "response"))
  z <- c(0.02, 0.05, 0.08)
  list(v = v, z = z, r1 = nb_val(v, "p", "day30", thresholds = z))
}

test_that("results on the same data, in the same order, combine as before", {
  cs <- combine_case()
  r2 <- nb_val(cs$v, "p2", "day30", thresholds = cs$z)
  both <- nb_val(cs$v, list(p = "p", p2 = "p2"), "day30", thresholds = cs$z)
  x <- c(cs$r1, r2)
  expect_equal(x$estimates, both$estimates)
  expect_equal(x$risk, both$risk)
  # a column added between the two calls (e.g. the second model's risks) is fine
  v2 <- cs$v
  v2$new <- seq_len(nrow(v2))
  expect_s3_class(c(cs$r1, nb_val(v2, "p2", "day30", thresholds = cs$z)), "voipred_nb")
  # and risks given as vectors
  expect_s3_class(c(cs$r1, nb_val(cs$v, cs$v$p2, "day30", thresholds = cs$z, label = "B")),
                  "voipred_nb")
  set.seed(1)
  e1 <- evpi(cs$r1, r2, n_sim = 200)
  set.seed(1)
  e2 <- evpi(both, n_sim = 200)
  expect_equal(e1$estimates, e2$estimates)
})

test_that("the same patients in another order are refused", {
  cs <- combine_case()
  set.seed(5)
  shuffled <- cs$v[sample(nrow(cs$v)), ]
  r2 <- nb_val(shuffled, "p2", "day30", thresholds = cs$z)
  # each result is right on its own, and treat all is the same
  expect_equal(r2$estimates$NB_all, cs$r1$estimates$NB_all)
  msg <- "cannot be used together: different patients or their order"
  expect_error(c(cs$r1, r2), msg)
  expect_error(evpi(cs$r1, r2, n_sim = 20), msg)
  expect_error(evsi(cs$r1, r2, future_n = 100, n_sim = 20), msg)
  expect_error(plot(cs$r1, r2), msg)
})

test_that("a different outcome with the same number of events is refused", {
  cs <- combine_case()
  v2 <- cs$v
  v2$day30 <- rev(v2$day30)
  r2 <- nb_val(v2, "p2", "day30", thresholds = cs$z)
  expect_equal(r2$estimates$NB_all, cs$r1$estimates$NB_all)
  expect_error(c(cs$r1, r2), "different patients or their order")
})

test_that("data sorted by the outcome, in another order within it, are refused", {
  # the outcome vectors are identical (all 0s, then all 1s), so only the other
  # columns of `data` can tell that the patients are not in the same rows
  cs <- combine_case()
  a <- cs$v[order(cs$v$day30, cs$v$age), ]
  b <- cs$v[order(cs$v$day30, cs$v$sysbp), ]
  expect_identical(a$day30, b$day30)
  ra <- nb_val(a, "p", "day30", thresholds = cs$z)
  rb <- nb_val(b, "p2", "day30", thresholds = cs$z)
  expect_error(c(ra, rb), "different patients or their order")
  expect_error(evpi(ra, rb, n_sim = 20), "different patients or their order")
})

test_that("survival results on reordered data are refused (Kaplan-Meier)", {
  skip_if_not_installed("survival")
  d <- survival::rotterdam
  d$years <- d$dtime / 365.25
  d$p <- stats::plogis(as.vector(scale(d$age)) - 0.5)
  d$q <- stats::plogis(as.vector(scale(d$nodes)) - 0.5)
  z <- c(0.2, 0.4)
  r1 <- nb_val(d, "p", ~ survival::Surv(years, death), horizon = 5, thresholds = z)
  expect_s3_class(c(r1, nb_val(d, "q", ~ survival::Surv(years, death), horizon = 5,
                               thresholds = z)), "voipred_nb")
  set.seed(6)
  r2 <- nb_val(d[sample(nrow(d)), ], "q", ~ survival::Surv(years, death), horizon = 5,
               thresholds = z)
  expect_error(c(r1, r2), "different patients or their order")
})

test_that("the fingerprint of the data depends on the order of its rows only", {
  f <- voipred.dev:::data_fingerprint
  d <- data.frame(a = c(1.5, 2, 3, 4), b = c("x", "y", "x", "z"), c = c(TRUE, NA, FALSE, TRUE),
                  f = factor(c("u", "v", "v", "u")))
  expect_named(f(d), c("a", "b", "c", "f"))
  expect_equal(f(d), f(d))
  expect_false(isTRUE(all.equal(f(d)[["a"]], f(d[c(2, 1, 3, 4), ])[["a"]])))
  expect_false(isTRUE(all.equal(f(d)[["b"]], f(d[c(2, 1, 3, 4), ])[["b"]])))
  # rows that are equal in a column can be exchanged
  expect_equal(f(d)[["b"]], f(d[c(3, 2, 1, 4), ])[["b"]])
  # a Surv column and a list column do not stop it
  d$s <- survival::Surv(c(1, 2, 3, 4), c(1, 0, 1, 0))
  d$l <- I(list(1, "a", 2:3, NULL))
  expect_length(f(d), 6)
})
