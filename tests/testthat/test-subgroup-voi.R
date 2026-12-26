# Subgroups: the default comparator, a complete result for each subgroup,
# credible intervals, EVPI and EVSI within each subgroup; and the plot options
# smooth, the EVSI line legend and the units of the axes.

sg_case <- function() {
  g <- gusto_split()
  v <- g$val[1:1500, ]
  f <- glm(gusto_formula, family = binomial, data = g$dev)
  v$p <- unname(predict(f, v, type = "response"))
  v$age_group <- factor(v$age >= 65, labels = c("under 65", "65 and over"))
  z <- seq(0.01, 0.30, by = 0.01)
  res <- nb_val(v, "p", "day30", thresholds = z, label = "Full", subgroup = "age_group")
  list(v = v, z = z, res = res)
}

test_that("the default comparator: the best default strategy at each threshold", {
  cs <- sg_case()
  a <- voipred:::nb_all(cs$res)
  chk <- voipred:::subgroup_check(cs$res)
  expect_equal(chk$comparator, "best default")
  expect_equal(chk$comparator_at, ifelse(a > 0, "Treat All", "Treat None"))
  expect_true(all(c("Treat All", "Treat None") %in% chk$comparator_at))
  # the same as giving it explicitly
  t0 <- summary(cs$res)$subgroups$table
  expect_equal(t0, summary(cs$res, comparator = "best default")$subgroups$table)
  # against treat all where it is the best default, against treat none elsewhere
  ta <- summary(cs$res, comparator = "Treat All")$subgroups$table
  tn <- summary(cs$res, comparator = "Treat None")$subgroups$table
  expect_equal(t0[["diff_NB_under 65"]],
               ifelse(a > 0, ta[["diff_NB_under 65"]], tn[["diff_NB_under 65"]]))
  # summary() says which default is used where
  expect_match(paste(summary(cs$res)$subgroups$lines, collapse = " "),
               "against the best default strategy of the whole sample at each threshold \\(Treat All at 0\\.01-.*, Treat None at .*-0\\.30\\)")
  # it does not depend on the other thresholds of the result
  r2 <- nb_val(cs$v, "p", "day30", thresholds = c(0.03, 0.2, 0.25, 0.3), label = "Full",
               subgroup = "age_group")
  t2 <- summary(r2)$subgroups$table
  same <- function(t, z) t[abs(t$threshold - z) < 1e-9, ]
  expect_equal(same(t2, 0.03), same(t0, 0.03), ignore_attr = TRUE)
  expect_equal(same(t2, 0.2), same(t0, 0.2), ignore_attr = TRUE)
  # the subgroup plot is labelled with the comparator used
  expect_match(plot(r2, type = "subgroups")$labels$y,
               "^Difference in NB against the best default strategy")
  expect_match(plot(r2, type = "subgroups", comparator = "Treat None")$labels$y,
               "^Difference in NB against Treat None")
  # the region plot names the default used at its threshold
  expect_match(plot(r2, type = "region", threshold = 0.03)$labels$title,
               "against Treat All \\(the best default strategy at this threshold\\)")
  expect_match(plot(r2, type = "region", threshold = 0.2)$labels$title,
               "against Treat None \\(the best default strategy at this threshold\\)")
})

test_that("a default comparator that is dominated at some thresholds no longer hides conflicts", {
  # with one fixed comparator, treat none over a grid where treat all is the
  # best default at the low thresholds, every subgroup difference is positive
  # there; against the best default the signs can differ
  cs <- sg_case()
  tb <- summary(cs$res)$subgroups$table
  tn <- summary(cs$res, comparator = "Treat None")$subgroups$table
  a <- voipred:::nb_all(cs$res)
  low <- a > 0
  expect_true(all(tn$signs[low] == "same"))
  d1 <- tb[["diff_NB_under 65"]]
  d2 <- tb[["diff_NB_65 and over"]]
  expect_equal(tb$signs, ifelse((d1 > 1e-12 & d2 < -1e-12) | (d1 < -1e-12 & d2 > 1e-12),
                                "opposite", "same"))
})

test_that("as.data.frame() has the same subgroup differences (diff_NB) as summary()", {
  cs <- sg_case()
  for (comp in list(NULL, "Treat All", "Treat None", "best default")) {
    t <- summary(cs$res, comparator = comp)$subgroups$table
    d <- as.data.frame(cs$res, comparator = comp)
    expect_true(all(c("comparator", "diff_NB") %in% names(d)))
    expect_equal(d$diff_NB[d$subgroup == "under 65"], t[["diff_NB_under 65"]])
    expect_equal(d$diff_NB[d$subgroup == "65 and over"], t[["diff_NB_65 and over"]])
    expect_equal(d$diff_NB[d$subgroup == "All"], t$diff_NB_population)
    expect_equal(d$comparator[d$subgroup == "All"],
                 voipred:::subgroup_check(cs$res, comparator = comp)$comparator_at)
  }
  # delta_NB stays the difference against each group's own best default
  d <- as.data.frame(cs$res)
  expect_equal(d$delta_NB, d$NB_model - pmax(d$NB_all, 0))
  # the comparator at each threshold, by name
  expect_setequal(unique(d$comparator), c("Treat All", "Treat None"))
  expect_equal(unique(as.data.frame(cs$res, comparator = "Treat All")$comparator), "Treat All")
  # with shares, "All" is the population difference for those shares
  sh <- c("under 65" = 0.3, "65 and over" = 0.7)
  expect_equal(as.data.frame(cs$res, shares = sh)$diff_NB[d$subgroup == "All"],
               summary(cs$res, shares = sh)$subgroups$table$diff_NB_population)
  # per: the scaled column
  dp <- as.data.frame(cs$res, per = 1000)
  expect_equal(dp$diff_NB_per_1000, 1000 * dp$diff_NB)
  # another model as the comparator: its own rows have no difference
  v <- cs$v
  v$p2 <- pmin(0.99, v$p * 1.5)
  r2 <- nb_val(v, list(A = "p", B = "p2"), "day30", thresholds = c(0.05, 0.1),
               subgroup = "age_group")
  d2 <- as.data.frame(r2, comparator = "B")
  expect_true(all(is.na(d2$diff_NB[d2$model == "B"])))
  expect_equal(d2$diff_NB[d2$model == "A" & d2$subgroup == "under 65"],
               summary(r2, comparator = "B")$subgroups$table[["diff_NB_under 65"]])
  expect_equal(unique(d2$comparator), "B")
  # without subgroups there is no comparator
  expect_error(as.data.frame(nb_val(v, "p", "day30", thresholds = 0.1), comparator = "Treat All"),
               "are for subgroups")
})

test_that("subgroup credible intervals: summary(), as.data.frame() and the subgroup plot", {
  cs <- sg_case()
  v <- cs$v
  v$p2 <- pmin(0.99, v$p * 1.5)
  set.seed(4)
  r <- suppressWarnings(nb_val(v, list(A = "p", B = "p2"), "day30",
                               thresholds = c(0.02, 0.05, 0.1, 0.2), subgroup = "age_group",
                               interval = 0.9, n_sim = 300))
  for (comp in list(NULL, "Treat All", "Treat None", "B")) {
    s <- suppressWarnings(summary(r, comparator = comp))
    t <- s$subgroups$table
    for (g in c("under 65", "65 and over", "population")) {
      k <- paste0("diff_NB_", g)
      expect_true(all(paste0(k, c("_lower", "_upper")) %in% names(t)))
      expect_false(anyNA(t[[paste0(k, "_lower")]]))
      expect_true(all(t[[paste0(k, "_lower")]] <= t[[paste0(k, "_upper")]]))
      # the estimate is close to its interval (the draws are of the posterior)
      width <- t[[paste0(k, "_upper")]] - t[[paste0(k, "_lower")]]
      expect_true(all(t[[k]] >= t[[paste0(k, "_lower")]] - width - 1e-8 &
                        t[[k]] <= t[[paste0(k, "_upper")]] + width + 1e-8))
    }
    # the same bounds in as.data.frame()
    d <- suppressWarnings(as.data.frame(r, comparator = comp))
    ta <- t[t$model == "A", ]
    da <- d[d$model == "A", ]
    expect_equal(da$diff_NB_lower[da$subgroup == "under 65"], ta[["diff_NB_under 65_lower"]])
    expect_equal(da$diff_NB_upper[da$subgroup == "65 and over"], ta[["diff_NB_65 and over_upper"]])
    expect_equal(da$diff_NB_lower[da$subgroup == "All"], ta$diff_NB_population_lower)
  }
  # against treat none the interval is that of NB_model; against treat all,
  # that of net_FP_avoided times the odds
  d <- suppressWarnings(as.data.frame(r, comparator = "Treat None"))
  expect_equal(d$diff_NB_lower, d$NB_model_lower)
  expect_equal(d$diff_NB_upper, d$NB_model_upper)
  d <- suppressWarnings(as.data.frame(r, comparator = "Treat All"))
  odds <- d$threshold / (1 - d$threshold)
  expect_equal(d$diff_NB_lower, d$net_FP_avoided_lower * odds)
  # the population interval comes from the draws of the whole sample, so it is
  # given only for the sample's shares
  sh <- c("under 65" = 0.3, "65 and over" = 0.7)
  ts <- suppressWarnings(summary(r, shares = sh))$subgroups$table
  expect_false("diff_NB_population_lower" %in% names(ts))
  expect_true("diff_NB_under 65_lower" %in% names(ts))
  # printed as one column after each difference; the object keeps the numbers
  out <- paste(capture.output(suppressWarnings(print(summary(r)))), collapse = "\n")
  expect_match(out, "90% CrI \\(under 65\\)")
  expect_match(out, "90% CrI \\(65 and over\\)")
  expect_match(out, "90% CrI \\(population\\)")
  expect_type(suppressWarnings(summary(r))$subgroups$table[["diff_NB_under 65_lower"]], "double")
  # per scales the bounds too
  t1 <- suppressWarnings(summary(r))$subgroups$table
  t1000 <- suppressWarnings(summary(r, per = 1000))$subgroups$table
  expect_equal(t1000[["diff_NB_under 65_lower"]], 1000 * t1[["diff_NB_under 65_lower"]])
  # the subgroup plot: a band around each curve, with the warning
  expect_warning(p <- plot(r, type = "subgroups", bands = TRUE),
                 "not appropriate criteria for rejecting a model")
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], "")
  expect_true("GeomRibbon" %in% geoms)
  band <- p$layers[[which(geoms == "GeomRibbon")]]$data
  expect_setequal(as.character(unique(band$label)), levels(p$data$label))
  t <- t1[t1$model == "A", ]
  expect_equal(band$lower[band$label == "A: under 65"], t[["diff_NB_under 65_lower"]])
  # without bands, or without intervals: no band, and a clear error
  expect_false("GeomRibbon" %in% vapply(plot(r, type = "subgroups")$layers,
                                        function(l) class(l$geom)[1], ""))
  expect_error(plot(cs$res, type = "subgroups", bands = TRUE), "needs credible intervals")
  expect_error(suppressWarnings(plot(r, type = "region", threshold = 0.1, bands = TRUE)),
               "has no bands")
  # without intervals the table is as before
  expect_equal(names(summary(cs$res)$subgroups$table),
               c("threshold", "model", "diff_NB_under 65", "diff_NB_65 and over",
                 "diff_NB_population", "signs", "K"))
})

test_that("each subgroup has a complete result, equal to nb_val() on its patients", {
  cs <- sg_case()
  sr <- cs$res$subgroups$results
  expect_named(sr, c("under 65", "65 and over"))
  for (lev in names(sr)) {
    expect_s3_class(sr[[lev]], "voipred_nb")
    direct <- nb_val(cs$v[cs$v$age_group == lev, ], "p", "day30", thresholds = cs$z,
                     label = "Full")
    expect_equal(sr[[lev]]$estimates, direct$estimates)
    expect_equal(sr[[lev]]$counts, direct$counts)
  }
  # the subgroup estimates and as.data.frame() come from these results
  e <- cs$res$subgroups$estimates
  expect_equal(e$NB_model[e$subgroup == "under 65"], sr[["under 65"]]$estimates$NB_model)
  d <- as.data.frame(cs$res)
  expect_equal(levels(d$subgroup), c("All", "under 65", "65 and over"))
  expect_equal(d$delta_NB[d$subgroup == "65 and over"], sr[["65 and over"]]$estimates$delta_NB)
  expect_equal(d$n[d$subgroup == "under 65"][1], sum(cs$v$age_group == "under 65"))
  expect_s3_class(summary(sr[["under 65"]]), "summary.voipred_nb")
})

test_that("credible intervals with subgroups: the whole sample and each subgroup", {
  cs <- sg_case()
  set.seed(1)
  r <- suppressWarnings(nb_val(cs$v, "p", "day30", thresholds = c(0.05, 0.1), label = "Full",
                               subgroup = "age_group", interval = 0.95, n_sim = 200))
  d <- suppressWarnings(as.data.frame(r))
  expect_true(all(c("NB_model_lower", "NB_model_upper", "delta_NB_lower",
                    "net_FP_avoided_lower") %in% names(d)))
  expect_false(anyNA(d$NB_model_lower))
  expect_true(all(d$NB_model_lower <= d$NB_model & d$NB_model <= d$NB_model_upper))
  expect_equal(nrow(d), 2 * 3)
  # a subgroup's intervals are wider than the whole sample's (fewer patients)
  w <- function(s) mean(d$NB_model_upper[d$subgroup == s] - d$NB_model_lower[d$subgroup == s])
  expect_gt(w("65 and over"), w("All"))
  # each subgroup result carries its intervals
  expect_equal(r$subgroups$results[["under 65"]]$interval$level, 0.95)
  expect_warning(as.data.frame(r), "not appropriate criteria for rejecting a model")
})

test_that("EVPI within each subgroup equals evpi() of the subgroup's result", {
  cs <- sg_case()
  set.seed(2)
  expect_warning(e <- evpi(cs$res, n_sim = 300), "^Subgroup \"65 and over\": EVPI is 0")
  expect_named(e$subgroups$results, c("under 65", "65 and over"))
  set.seed(2)
  e_all <- suppressWarnings(evpi(cs$res, n_sim = 300))
  expect_equal(e_all$estimates, e$estimates)
  # binary: posterior draws; the subgroup's EVPI from its own result
  sub <- cs$res$subgroups$results[["65 and over"]]
  expect_s3_class(e$subgroups$results[["65 and over"]], "voipred_evpi")
  expect_true(all(e$subgroups$results[["65 and over"]]$estimates$EVPI >= 0))
  expect_equal(nrow(e$subgroups$results[["65 and over"]]$estimates), length(cs$z))
  # print(), summary() and as.data.frame()
  expect_output(print(e), "# Subgroups \\(age_group\\): under 65, 65 and over")
  s <- summary(e, thresholds = c(0.05, 0.1), per = 1000)
  expect_match(s$subgroups$lines[1], "^EVPI within each subgroup \\(age_group\\)")
  expect_equal(names(s$subgroups$table), c("threshold", "subgroup", "EVPI", "rEVPI"))
  expect_equal(nrow(s$subgroups$table), 4)
  st <- s$subgroups$table
  expect_equal(st$EVPI[st$subgroup == "under 65"],
               e$subgroups$results[["under 65"]]$estimates$EVPI[
                 abs(cs$z - 0.05) < 1e-9 | abs(cs$z - 0.1) < 1e-9] * 1000)
  d <- as.data.frame(e)
  # `subgroup` and `n` after the threshold, as in as.data.frame() of nb_val()
  expect_equal(names(d)[1:3], c("threshold", "subgroup", "n"))
  expect_equal(names(suppressWarnings(as.data.frame(cs$res)))[1:4],
               c("threshold", "subgroup", "n", "model"))
  expect_equal(unique(d$n[d$subgroup == "All"]), cs$res$outcome$n)
  expect_equal(unique(d$n[d$subgroup == "under 65"]),
               cs$res$subgroups$results[["under 65"]]$outcome$n)
  expect_equal(levels(d$subgroup), c("All", "under 65", "65 and over"))
  expect_equal(nrow(d), 3 * length(cs$z))
  # the other tables of evpi(), with the subgroups too
  expect_equal(names(as.data.frame(e, what = "ENB")),
               c("threshold", "subgroup", "n", "strategy", "ENB"))
  expect_equal(names(as.data.frame(e, what = "p_best")),
               c("threshold", "subgroup", "n", "strategy", "p_best"))
  expect_true("EVPI_FP_avoided" %in% names(as.data.frame(e, unit = "fp_avoided")))
  # P(useful) and P(best) of each subgroup
  expect_s3_class(e$subgroups$results[["under 65"]]$p_useful, "voipred_p_useful")
  # the plot of the whole sample and the subgroups
  p <- plot(e, subgroups = TRUE)
  expect_equal(levels(p$data$label), c("All", "under 65", "65 and over"))
  # or some of them, by name
  expect_equal(levels(plot(e, subgroups = c("All", "65 and over"))$data$label),
               c("All", "65 and over"))
  expect_equal(levels(plot(e, subgroups = "under 65")$data$label), "under 65")
  expect_error(plot(e, subgroups = "nope"), "`subgroups` must be TRUE")
  expect_error(plot(e, subgroups = TRUE, type = "p_best"), "is for type = \"evpi\"")
  expect_error(plot(evpi(nb_val(cs$v, "p", "day30", thresholds = 0.1), n_sim = 20),
                    subgroups = TRUE), "needs a result of evpi\\(\\) for a result of nb_val")
})

test_that("EVSI within each subgroup", {
  cs <- sg_case()
  set.seed(3)
  o <- suppressWarnings(evsi(cs$res, future_n = c(200, 800), n_sim = 100))
  expect_named(o$subgroups$results, c("under 65", "65 and over"))
  s <- summary(o)
  zs <- unique(s$table$threshold)
  expect_setequal(unique(s$subgroups$table$threshold), zs)       # the same thresholds
  expect_true(all(c("subgroup", "future_n", "EVSI", "EVPI") %in% names(s$subgroups$table)))
  d <- as.data.frame(o)
  expect_equal(levels(d$subgroup), c("All", "under 65", "65 and over"))
  expect_equal(nrow(d), 3 * 2 * length(cs$z))
  expect_output(print(o), "# Subgroups \\(age_group\\)")
  expect_equal(names(d)[1:4], c("threshold", "subgroup", "n", "future_n"))
  # the same `subgroups` argument as the plot of EVPI: one subgroup, several, or all
  p <- suppressMessages(plot(o, subgroups = "65 and over"))
  expect_match(levels(p$data$label)[1], "^65 and over, Threshold")
  pa <- suppressMessages(plot(o, subgroups = TRUE))
  expect_match(levels(pa$data$label), "^(All|under 65|65 and over), Threshold [0-9.]+%$")
  expect_length(levels(pa$data$label), 3)              # one threshold, three groups
  expect_length(levels(suppressMessages(plot(o, subgroups = TRUE,
                                             thresholds = c(0.05, 0.1)))$data$label), 6)
  expect_error(plot(o, subgroups = "nope"), "`subgroups` must be TRUE")
  # the old name of the argument still works, with a message
  expect_message(p_old <- plot(o, subgroup = "65 and over"), "`subgroup` is now `subgroups`")
  expect_equal(levels(p_old$data$label), levels(p$data$label))
})

test_that("cIPCW subgroups: draws refit the censoring model on the whole sample", {
  s <- rott_split()
  v <- s$val
  v$p <- pmin(0.9, 0.1 + v$nodes / 40)
  res <- suppressWarnings(nb_val(v, "p", surv_outcome, horizon = 5, thresholds = c(0.2, 0.3),
                                 subgroup = "meno", cipcw = ~ age + nodes))
  sub <- res$subgroups$results[["1"]]
  expect_false(is.null(sub$cipcw$parent))
  expect_equal(sub$cipcw$parent$rows, which(v$meno == 1))
  # the subgroup estimate uses the whole sample's censoring weights
  expect_equal(sub$cipcw$weight_event, res$cipcw$weight_event[v$meno == 1])
  set.seed(4)
  e <- suppressWarnings(evpi(res, n_sim = 30))
  expect_true(all(is.finite(e$subgroups$results[["1"]]$estimates$EVPI)))
  set.seed(5)
  r <- suppressWarnings(nb_val(v, "p", surv_outcome, horizon = 5, thresholds = c(0.2, 0.3),
                               subgroup = "meno", cipcw = ~ age + nodes, interval = 0.9,
                               n_sim = 30))
  d <- suppressWarnings(as.data.frame(r))
  expect_false(anyNA(d$NB_model_lower))
  set.seed(6)
  o <- suppressWarnings(evsi(res, future_n = 300, n_sim = 20))
  expect_true(all(is.finite(as.data.frame(o)$EVSI)))
})

test_that("smooth: optional LOESS smoothing of the curves", {
  cs <- sg_case()
  r <- nb_val(cs$v, list(Full = "p", Age = cs$v$age / 100), "day30", thresholds = cs$z)
  raw <- plot(r, type = "delta")$data
  sm <- plot(r, type = "delta", smooth = TRUE)$data
  expect_equal(dim(sm), dim(raw))
  expect_false(isTRUE(all.equal(sm$value, raw$value)))
  # within the range of each curve's own values
  for (l in unique(raw$label)) {
    rr <- range(raw$value[raw$label == l], na.rm = TRUE)
    expect_true(all(sm$value[sm$label == l] >= rr[1] - 1e-12 &
                      sm$value[sm$label == l] <= rr[2] + 1e-12, na.rm = TRUE))
  }
  # treat all and treat none are not smoothed
  dc <- plot(r)$data
  dcs <- plot(r, smooth = TRUE)$data
  expect_equal(dcs$value[dcs$label %in% c("Treat All", "Treat None")],
               dc$value[dc$label %in% c("Treat All", "Treat None")])
  # a span, and the default is the raw curves
  expect_false(isTRUE(all.equal(plot(r, type = "delta", smooth = 0.6)$data$value, sm$value)))
  expect_equal(plot(r, type = "delta", smooth = FALSE)$data, raw)
  set.seed(7)
  e <- evpi(r, n_sim = 300)
  es <- plot(e, smooth = TRUE)$data$value
  expect_true(all(es >= 0))
  expect_true(all(plot(e, type = "p_useful", smooth = TRUE)$data$value <= 1))
  expect_s3_class(plot(e, type = "p_best", smooth = 0.5), "ggplot")
  expect_error(plot(r, smooth = 2), "`smooth` must be TRUE, FALSE, or the span")
  expect_error(plot(e, smooth = "yes"), "`smooth` must be TRUE, FALSE, or the span")
})

test_that("the EVSI plot has a legend for its solid (EVSI) and dashed (EVPI) lines", {
  cs <- sg_case()
  r <- nb_val(cs$v, "p", "day30", thresholds = cs$z, label = "Full")
  set.seed(8)
  o <- evsi(r, future_n = c(200, 800), n_sim = 50)
  p <- plot(o)
  b <- ggplot2::ggplot_build(p)
  lt <- b$plot$scales$get_scales("linetype")
  expect_false(is.null(lt))
  expect_equal(lt$get_labels(), c("EVSI", "EVPI"))
  skip_if_not_installed("plotly")
  w <- plotly::plotly_build(plot(o, interactive = TRUE))$x$data
  nm <- vapply(w, function(t) if (is.null(t$name)) "" else t$name, "")
  expect_true(all(c("EVSI", "EVPI") %in% nm))
})

test_that("the axes give the unit and the scale", {
  cs <- sg_case()
  r <- nb_val(cs$v, "p", "day30", thresholds = cs$z, label = "Full")
  expect_equal(plot(r)$labels$y, "Net benefit (net true positives per patient)")
  expect_equal(plot(r, type = "delta", per = 100)$labels$y,
               "ΔNB (net true positives per 100 patients)")
  expect_equal(plot(r, type = "fp_avoided")$labels$y,
               "Net false positives avoided vs Treat All (per patient)")
  expect_match(plot(cs$res, type = "subgroups", per = 1000)$labels$y,
               "\\(net true positives per 1,000 patients\\)$")
})

test_that("the EVPI and EVSI headers list every strategy", {
  cs <- sg_case()
  r <- nb_val(cs$v, list(Full = "p", Age = cs$v$age / 100), "day30", thresholds = c(0.05, 0.1))
  set.seed(9)
  expect_output(print(evpi(r, n_sim = 20)), "^EVPI: Full, Age, Treat All, Treat None;")
})

test_that("per scales diff_utility like the diff_NB columns", {
  cs <- sg_case()
  k <- c(`under 65` = 0.3, `65 and over` = 0.2)
  a <- summary(cs$res, thresholds = c(0.05, 0.1), comparator = "best default", k = k)$subgroups$table
  b <- summary(cs$res, thresholds = c(0.05, 0.1), comparator = "best default", k = k,
               per = 100)$subgroups$table
  expect_equal(b$diff_utility, a$diff_utility * 100)
  expect_equal(b$`diff_NB_under 65`, a$`diff_NB_under 65` * 100)
  kr <- list(`under 65` = c(0.2, 0.4), `65 and over` = c(0.1, 0.3))
  a2 <- summary(cs$res, thresholds = 0.05, k = kr)$subgroups$table
  b2 <- summary(cs$res, thresholds = 0.05, k = kr, per = 100)$subgroups$table
  expect_equal(b2$diff_utility_lower, a2$diff_utility_lower * 100)
  expect_equal(b2$diff_utility_upper, a2$diff_utility_upper * 100)
  expect_equal(b2$consistent, a2$consistent)
})

test_that("the K-value rule: different strategies exactly when K lies between 1 and k1/k2", {
  # K < 1 (the population favours the model): different only if k1/k2 < K
  d <- c(A = 0.03144, B = -0.001914)
  s <- c(A = 0.61, B = 0.39)
  kv <- k_value(d, shares = s, k = c(A = 0.3, B = 0.2))
  expect_lt(kv$K, 1)
  expect_true(kv$consistent)
  expect_output(print(kv), "different strategies if k_A / k_B is below 0.03892")
  expect_false(k_value(d, shares = s, k = c(A = 0.01, B = 1))$consistent)
  # K > 1 (SCORE2): different if k1/k2 > K
  expect_output(print(k_value(c(Men = -0.0016, Women = 0.00345))),
                "different strategies if k_Men / k_Women is above 2.156")
  # the rule agrees with the direct comparison of the two weighted sums
  set.seed(1)
  for (b in 1:300) {
    dd <- c(A = runif(1, -0.05, 0.05), B = 0)
    dd["B"] <- -sign(dd["A"]) * runif(1, 0.001, 0.05)
    sh <- c(A = runif(1, 0.1, 0.9), B = 0)
    sh["B"] <- 1 - sh["A"]
    kk <- c(A = runif(1, 0.05, 1), B = runif(1, 0.05, 1))
    x <- k_value(dd, shares = sh, k = kk)
    r <- unname(kk["A"] / kk["B"])
    between <- (x$K - 1) * (x$K - r) < 0          # K strictly between 1 and r
    expect_equal(!x$consistent, between)
    expect_equal(x$consistent,
                 sign(sum(sh * dd)) == sign(sum(sh * kk * dd)))
  }
})

test_that("a subgroup's own warnings are given, with its name", {
  set.seed(3)
  n <- 400
  d <- data.frame(g = rep(c("A", "B"), each = n / 2), p = runif(n, 0.05, 0.6))
  d$time <- rexp(n, 0.15)
  d$status <- rbinom(n, 1, 0.7)
  # in subgroup B, every patient with a risk of 0.35 or more is censored early
  hi_b <- d$g == "B" & d$p >= 0.35
  d$time[hi_b] <- runif(sum(hi_b), 0.1, 1)
  d$status[hi_b] <- 0
  w <- NULL
  res <- withCallingHandlers(
    nb_val(d, "p", ~ survival::Surv(time, status), horizon = 3, thresholds = c(0.2, 0.4, 0.5),
           subgroup = "g"),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("^Subgroup \"B\": ", w)))
  expect_false(any(grepl("^Subgroup \"A\": ", w)))
  e <- res$subgroups$estimates
  expect_true(all(is.na(e$NB_model[e$subgroup == "B" & e$threshold >= 0.4])))
  lines <- summary(res, comparator = "Treat None")$subgroups$lines
  expect_match(paste(lines, collapse = " "), "cannot be estimated at 0.4-0.5")
  expect_false(any(grepl("same sign at every threshold", lines)))
})
