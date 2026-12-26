# nb_val(prevalence = ): case-control data with a known prevalence.

cc_data <- function(n1 = 300, n0 = 300) {
  g <- gusto[5001:20000, ]
  fit <- glm(day30 ~ age + Killip + sysbp + pulse, family = binomial, data = gusto[1:5000, ])
  g$p <- predict(fit, newdata = g, type = "response")
  g$p2 <- plogis(-6 + 0.06 * g$age)
  set.seed(5)
  list(all = g, cc = g[c(sample(which(g$day30 == 1), n1), sample(which(g$day30 == 0), n0)), ],
       prev = mean(g$day30))
}
z <- c(0.01, 0.02, 0.05, 0.1, 0.2)

test_that("a known prevalence gives the net benefit of its definition and of dcurves", {
  d <- cc_data()
  r <- nb_val(d$cc, list(A = "p", B = "p2"), "day30", thresholds = z, prevalence = 0.04)
  y <- d$cc$day30
  for (m in c(A = "p", B = "p2")) {
    p <- d$cc[[m]]
    nb <- vapply(z, function(t) 0.04 * mean(p[y == 1] >= t) -
                   0.96 * mean(p[y == 0] >= t) * t / (1 - t), numeric(1))
    lab <- if (m == "p") "A" else "B"
    expect_equal(r$estimates$NB_model[r$estimates$model == lab], nb)
  }
  expect_equal(nb_all(r), 0.04 - 0.96 * z / (1 - z))
  expect_equal(r$outcome$prevalence, 0.04)
  expect_true(all(is.na(r$prior_shapes$prev_a)))
  # the counts and the sensitivity and specificity are those of the sample
  r0 <- nb_val(d$cc, list(A = "p", B = "p2"), "day30", thresholds = z)
  expect_equal(r$counts, r0$counts)
  expect_equal(summary(r)$table[c("Se", "Sp")], summary(r0)$table[c("Se", "Sp")])
  # the prevalence of the sample itself changes nothing
  expect_equal(nb_val(d$cc, "p", "day30", thresholds = z, prevalence = 0.5)$estimates,
               nb_val(d$cc, "p", "day30", thresholds = z)$estimates)

  skip_if_not_installed("dcurves")
  ref <- as.data.frame(suppressMessages(
    dcurves::dca(day30 ~ p, data = d$cc, thresholds = z, prevalence = 0.04))$dca)
  expect_equal(r$estimates$NB_model[r$estimates$model == "A"],
               ref$net_benefit[ref$variable == "p"], tolerance = 1e-10)
  expect_equal(nb_all(r), ref$net_benefit[ref$variable == "all"], tolerance = 1e-10)
})

test_that("case-control samples recover the net benefit of the whole cohort", {
  d <- cc_data()
  whole <- nb_val(d$all, "p", "day30", thresholds = z)$estimates$NB_model
  set.seed(8)
  one <- function(prevalence) {
    i <- c(sample(which(d$all$day30 == 1), 200), sample(which(d$all$day30 == 0), 200))
    nb_val(d$all[i, ], "p", "day30", thresholds = z, prevalence = prevalence)$estimates$NB_model
  }
  sims <- replicate(200, one(d$prev))
  se <- apply(sims, 1, sd) / sqrt(ncol(sims))
  expect_true(all(abs(rowMeans(sims) - whole) < 4 * se + 1e-12))
  # without it they do not
  expect_true(all(abs(one(NULL) - whole)[1:3] > 0.05))
})

test_that("the draws keep the prevalence fixed and Se and Sp follow their posteriors", {
  d <- cc_data()
  r <- nb_val(d$cc, "p", "day30", thresholds = z, prevalence = 0.04, prior = nb_uniform())
  set.seed(1)
  dr <- nb_draws(r, 20000)
  # treat all does not vary
  expect_true(all(apply(dr$nb[, , 2], 2, function(v) diff(range(v))) < 1e-12))
  cn <- r$counts
  se <- (cn$TP + 1) / (cn$TP + cn$FN + 2)
  sp <- (cn$TN + 1) / (cn$TN + cn$FP + 2)
  odds <- z / (1 - z)
  expect_equal(r$estimates$NB_model, 0.04 * se - 0.96 * (1 - sp) * odds)
  v <- 0.04^2 * se * (1 - se) / (cn$TP + cn$FN + 3) +
    (0.96 * odds)^2 * sp * (1 - sp) / (cn$TN + cn$FP + 3)
  expect_equal(colMeans(dr$nb[, , 1]), r$estimates$NB_model, tolerance = 0.01)
  expect_equal(apply(dr$nb[, , 1], 2, sd), sqrt(v), tolerance = 0.03)
})

test_that("EVPI and EVSI agree with a direct simulation of case-control studies", {
  d <- cc_data(60, 60)
  pi <- 0.04; t <- 0.05; odds <- t / (1 - t); N <- 100
  r <- nb_val(d$cc, "p", "day30", thresholds = t, prevalence = pi, prior = nb_uniform())
  cn <- r$counts
  set.seed(3)
  B <- 2e5
  se <- rbeta(B, cn$TP + 1, cn$FN + 1)
  sp <- rbeta(B, cn$TN + 1, cn$FP + 1)
  nb <- function(se, sp) pi * se - (1 - pi) * (1 - sp) * odds
  truth <- nb(se, sp)
  def <- max(0, pi - (1 - pi) * odds)
  now <- max(mean(truth), def)
  evpi_ref <- mean(pmax(truth, def)) - now
  tp <- rbinom(B, N / 2, se); tn <- rbinom(B, N / 2, sp)
  after <- nb((cn$TP + 1 + tp) / (62 + N / 2), (cn$TN + 1 + tn) / (62 + N / 2))
  evsi_ref <- mean(ifelse(after > def, truth, def)) - now
  o <- evsi(r, future_n = N, n_sim = B)
  expect_gt(evsi_ref, 0)
  expect_equal(o$estimates$EVPI, evpi_ref, tolerance = 0.05)
  expect_equal(o$estimates$EVSI, evsi_ref, tolerance = 0.08)
  expect_equal(evpi(r, n_sim = B)$estimates$EVPI, evpi_ref, tolerance = 0.05)
})

test_that("several models: EVSI is between 0 and EVPI and grows with the study", {
  d <- cc_data(100, 100)
  r <- nb_val(d$cc, list(A = "p", B = "p2"), "day30", thresholds = c(0.05, 0.1),
              prevalence = d$prev, prior = nb_uniform())
  set.seed(4)
  e <- evsi(r, future_n = c(100, 20000), n_sim = 4000)$estimates
  small <- e[e$future_n == 100, ]; large <- e[e$future_n == 20000, ]
  expect_true(all(large$EVSI > small$EVSI))
  expect_true(all(large$EVSI <= large$EVPI + 1e-12))
  expect_equal(large$EVSI, large$EVPI, tolerance = 0.1)
})

test_that("subgroups: prevalence and shares follow from the known prevalence", {
  d <- cc_data()
  r <- nb_val(d$cc, "p", "day30", thresholds = z, prevalence = 0.04, subgroup = "sex")
  y <- d$cc$day30
  a1 <- prop.table(table(d$cc$sex[y == 1])); a0 <- prop.table(table(d$cc$sex[y == 0]))
  share <- 0.04 * a1 + 0.96 * a0
  prev <- 0.04 * a1 / share
  got <- vapply(r$subgroups$results, function(x) x$outcome$prevalence, numeric(1))
  expect_equal(got, c(prev))
  chk <- subgroup_check(r)
  expect_equal(chk$shares, c(share), ignore_attr = TRUE)
  # the subgroups add up to the population
  e <- r$subgroups$estimates
  nb <- tapply(e$NB_model, list(e$threshold, e$subgroup), sum)
  expect_equal(as.vector(nb %*% share[colnames(nb)]), r$estimates$NB_model)
  expect_equal(summary(r)$subgroups$table$diff_NB_population, r$estimates$delta_NB)
  # near the truth in the whole cohort
  r2 <- nb_val(d$cc, "p", "day30", thresholds = z, prevalence = d$prev, subgroup = "sex")
  truth <- tapply(d$all$day30, d$all$sex, mean)
  got <- vapply(r2$subgroups$results, function(x) x$outcome$prevalence, numeric(1))
  expect_equal(got, c(truth), tolerance = 0.2)
  # the draws vary its prevalence around the estimate
  sg <- r$subgroups$results$female
  set.seed(1)
  p <- prevalence_draws(bayes_setup(sg), 5000)
  expect_equal(mean(p), sg$outcome$prevalence, tolerance = 0.02)
  expect_gt(sd(p), 0)
  expect_output(print(sg), "prevalence [0-9.]+% \\(from the known 4% of the population\\)")
  set.seed(1)
  expect_s3_class(suppressWarnings(evsi(r, future_n = 200, n_sim = 100)), "voipred_evsi")
})

test_that("headers, plots, intervals and combined results know about the prevalence", {
  d <- cc_data()
  r <- nb_val(d$cc, "p", "day30", thresholds = z, prevalence = 0.04)
  expect_output(print(r), "300 events \\(50.0% of the sample\\), known prevalence 4%")
  set.seed(1)
  e <- suppressWarnings(evpi(r, n_sim = 100))
  expect_output(print(e), "known prevalence 4%")
  o <- suppressWarnings(evsi(r, future_n = 100, n_sim = 50))
  expect_output(print(o), "the prevalence is known")
  expect_output(print(o), "100 more patients \\(50.0% with the event")
  expect_s3_class(plot(r), "ggplot")
  expect_s3_class(plot(r, evpi = e, evsi = o), "patchwork")
  expect_warning(ri <- nb_val(d$cc, "p", "day30", thresholds = z, prevalence = 0.04,
                              interval = 0.95, n_sim = 200), "Credible intervals")
  expect_equal(ri$estimates$NB_all_lower, ri$estimates$NB_all_upper)
  r2 <- nb_val(d$cc, "p2", "day30", thresholds = z, prevalence = 0.05)
  expect_error(c(r, r2), "different known prevalence")
  expect_error(c(r, nb_val(d$cc, "p2", "day30", thresholds = z)), "different known prevalence")
  expect_equal(c(r, nb_val(d$cc, "p2", "day30", thresholds = z, prevalence = 0.04))$models,
               c("p", "p2"))
})

test_that("prevalence is refused where it cannot be used", {
  d <- cc_data(50, 50)$cc
  run <- function(...) nb_val(d, "p", "day30", thresholds = 0.1, ...)
  for (bad in list(0, 1, -1, NA_real_, c(0.1, 0.2), "0.1"))
    expect_error(run(prevalence = bad), "single number between 0 and 1")
  expect_error(run(prevalence = 0.1, weights = rep(1, 100)), "not both")
  expect_error(run(prevalence = 0.1, prior = nb_beta(prevalence = c(1, 9))), "it has no prior")
  expect_error(run(prevalence = 0.1, prior = nb_beta(sensitivity = c(9, 1))), NA)
  expect_error(nb_val(d[d$day30 == 1, ], "p", "day30", thresholds = 0.1, prevalence = 0.1),
               "with and without the event")
  s <- rott_split()$val
  s$p <- runif(nrow(s))
  expect_error(nb_val(s, "p", surv_outcome, horizon = 5, thresholds = 0.1, prevalence = 0.1),
               "give `weights` instead")
})
