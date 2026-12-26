# The warning that EVPI is 0 only because the sample is small.

# 20 patients with the event, all with high risks, and 80 without it
small <- function()
  data.frame(y = rep(1:0, c(20, 80)),
             p = c(seq(0.2, 0.6, length.out = 20), seq(0.001, 0.35, length.out = 80)))

test_that("EVPI of 0 without any event below the threshold gives a warning", {
  r <- nb_val(small(), "p", "y", thresholds = c(0, 0.02, 0.25))
  set.seed(1)
  expect_warning(e <- evpi(r, n_sim = 200),
                 "EVPI is 0 at threshold 0.02 only because no patient with the event has a risk below")
  expect_equal(e$false_zero, data.frame(threshold = 0.02, reason = "below"), ignore_attr = TRUE)
  expect_equal(e$estimates$EVPI[2], 0)
  expect_output(print(e), "# The 0 at 0.02 comes from too few patients")
  expect_match(summary(e)$lines[2], "The 0 at 0.02 comes from too few patients")
  expect_warning(o <- evsi(r, future_n = 100, n_sim = 100), "EVPI and EVSI are 0 at threshold 0.02")
  expect_match(summary(o)$lines[2], "too few patients")
  # a weak prior removes both the zero and the warning
  r1 <- nb_val(small(), "p", "y", thresholds = c(0, 0.02, 0.25), prior = nb_uniform())
  expect_no_warning(e1 <- evpi(r1, n_sim = 500))
  expect_gt(e1$estimates$EVPI[2], 0)
  expect_null(e1$false_zero)
})

test_that("the summary does not call a false zero certain", {
  r <- nb_val(small(), "p", "y", thresholds = 0.02)
  e <- suppressWarnings(evpi(r, n_sim = 100))
  expect_equal(summary(e)$lines[1], "EVPI is 0 at every threshold")
  o <- suppressWarnings(evsi(r, future_n = 10, n_sim = 100))
  expect_equal(summary(o)$lines[1], "EVPI is 0 at every threshold")
})

test_that("an EVPI of 0 that is right gives no warning", {
  # the same data 100 times: 2,000 events, none below the threshold
  d <- small()[rep(1:100, 100), ]
  r <- nb_val(d, "p", "y", thresholds = 0.02)
  expect_no_warning(e <- evpi(r, n_sim = 200))
  expect_equal(e$estimates$EVPI, 0)
  expect_match(summary(e)$lines, "the best strategy is certain")
  # nobody below the threshold: the model is Treat All
  d <- small(); d$p <- pmax(d$p, 0.1)
  expect_no_warning(evpi(nb_val(d, "p", "y", thresholds = 0.05), n_sim = 200))
})

test_that("nobody without the event above a high threshold", {
  d <- data.frame(y = rep(1:0, c(10, 40)), p = c(rep(0.9, 3), rep(0.1, 47)) + 0.001 * (1:50))
  r <- nb_val(d, "p", "y", thresholds = 0.8)
  expect_warning(e <- evpi(r, n_sim = 100), "no patient without the event has a risk above")
  expect_equal(e$false_zero$reason, "above")
})

test_that("a sample without events, or with events only", {
  d <- data.frame(y = 0, p = seq(0.01, 0.3, length.out = 30))
  r <- nb_val(d, "p", "y", thresholds = c(0.05, 0.5))
  expect_warning(e <- evpi(r, n_sim = 100), "at threshold 0.05 only because no patient has the event")
  expect_equal(e$false_zero$threshold, 0.05)      # 0 of 30 rules out a prevalence of 50%
  d$y <- 1
  expect_warning(e <- evpi(nb_val(d, "p", "y", thresholds = c(0.5, 0.95)), n_sim = 100),
                 "every patient has the event")
  expect_equal(e$false_zero$threshold, 0.95)
})

test_that("two models that no patient tells apart", {
  # B treats fewer patients than A, and none of those it leaves out has the event
  d <- small()
  d$b <- ifelse(d$y == 0 & d$p > 0.3, 0.01, d$p)
  r <- nb_val(d, list(A = "p", B = "b"), "y", thresholds = 0.15)
  expect_warning(e <- evpi(r, n_sim = 100), "for whom another model does better")
  expect_equal(e$false_zero$reason, "models")
  # with a prior, two models have some weight on every pattern
  r1 <- nb_val(d, list(A = "p", B = "b"), "y", thresholds = 0.15, prior = nb_uniform())
  expect_equal(nrow(false_zero(r1, 0)), 0)
})

test_that("the Bayesian bootstrap: case weights and survival outcomes", {
  d <- small()
  r <- nb_val(d, "p", "y", thresholds = 0.02, weights = rep(1, 100))
  expect_warning(evpi(r, n_sim = 50), "Treat it as unknown")
  # a patient with weight 0 does not count
  d2 <- rbind(d, data.frame(y = 1, p = 0.001))
  r2 <- nb_val(d2, "p", "y", thresholds = 0.02, weights = c(rep(1, 100), 0))
  expect_warning(evpi(r2, n_sim = 50), "no patient with the event has a risk below")
  s <- data.frame(p = d$p, time = ifelse(d$y == 1, 2, 10), status = d$y)
  rs <- nb_val(s, "p", ~ survival::Surv(time, status), horizon = 5, thresholds = 0.02)
  expect_warning(e <- evpi(rs, n_sim = 50), "no patient with the event has a risk below")
  expect_equal(e$false_zero$reason, "below")
})

test_that("subgroups are named in one warning", {
  d <- small()
  d$g <- rep(c("a", "b"), 50)
  r <- nb_val(d, "p", "y", thresholds = 0.02, subgroup = "g")
  w <- capture_warnings(e <- evpi(r, n_sim = 50))
  expect_length(w, 1)
  expect_match(w, "Subgroup \"a\": EVPI is 0")
  expect_match(w, "Subgroup \"b\": EVPI is 0")
  expect_match(w, "These zeros do not mean")
  expect_match(summary(e)$subgroups$lines[2], "too few patients")
})
