# Subgroup analysis of net benefit under subgroup utility heterogeneity, as in
# Wang, Wang, Van Calster, van Geloven, Steyerberg and Wynants (Population-level
# decision curve analysis may mislead the evaluation of prediction model
# usefulness under subgroup utility heterogeneity): decision curve analysis
# within subgroups (Step 1), whether the subgroup-specific differences in net
# benefit against a comparator (diff_NB; the Delta NB_i of the paper) have the same
# sign (Step 2), and the inconsistency conditions (Step 3): the inconsistency
# region and the K-value for two subgroups, and the utility-weighted sum for
# any number of subgroups.

# ---- the subgroups (nb_val(subgroup = )) -------------------------------------

# The subgroup of each patient: a factor (length n) and the name of the
# variable. `subgroup` is a column name of `data`, several column names (their
# combinations), or a factor or vector with one value per row of `data`.
parse_subgroup <- function(subgroup, data, expr) {
  n <- nrow(data)
  if (is.character(subgroup) && length(subgroup) >= 1 && length(subgroup) < n &&
      all(subgroup %in% names(data))) {
    name <- paste(subgroup, collapse = ", ")
    vals <- lapply(subgroup, function(v) check_subgroup_values(data[[v]], v))
    g <- if (length(vals) == 1) vals[[1]]
         else interaction(vals, sep = ", ", lex.order = TRUE)
  } else if (is.character(subgroup) && length(subgroup) != n &&
             (length(subgroup) <= 5 || any(subgroup %in% names(data)))) {
    stop("`subgroup` names columns that are not in `data`: ",
         paste0("\"", setdiff(subgroup, names(data)), "\"", collapse = ", "), ".",
         call. = FALSE)
  } else {
    if (length(subgroup) != n)
      stop("`subgroup` has ", length(subgroup), " values but `data` has ", n, " rows: ",
           "give one subgroup per patient, or the name of a column of `data`.",
           call. = FALSE)
    name <- if (is.name(expr)) as.character(expr)
            else if (is.call(expr) && identical(expr[[1]], as.name("$")))
              as.character(expr[[3]]) else "subgroup"
    g <- check_subgroup_values(subgroup, name)
  }
  used <- levels(droplevels(g))
  if (length(used) < length(levels(g)))
    message("Subgroups with no patients are left out: ",
            paste(setdiff(levels(g), used), collapse = ", "), ".")
  g <- droplevels(g)
  if (nlevels(g) < 2)
    stop("`subgroup` has only one subgroup (", levels(g), "): it needs at least two.",
         call. = FALSE)
  list(group = g, variable = name)
}

check_subgroup_values <- function(x, name) {
  if (anyNA(x))
    stop("`subgroup` (", name, ") is missing for ", sum(is.na(x)), " patients: every ",
         "patient needs a subgroup.", call. = FALSE)
  if (is.factor(x)) return(x)
  if (is.logical(x)) return(factor(x, levels = c(FALSE, TRUE)))
  if (is.numeric(x) && length(unique(x)) > 10)
    stop("`subgroup` (", name, ") is numeric with ", length(unique(x)), " different ",
         "values: give categories instead, e.g. with cut().", call. = FALSE)
  if (!is.numeric(x) && !is.character(x))
    stop("`subgroup` (", name, ") must be a factor, character, logical or a few ",
         "numeric values.", call. = FALSE)
  factor(x, levels = sort(unique(x)))
}

# The outcome as an object that can be subset by patient: a vector (binary)
# or a Surv object.
outcome_object <- function(outcome, data) {
  if (inherits(outcome, "formula")) return(eval(outcome[[2]], data, environment(outcome)))
  if (is.character(outcome) && length(outcome) == 1) return(data[[outcome]])
  outcome
}

# A complete result of nb_val() for each subgroup, from the same predicted
# risks, outcome, thresholds, prior and case weights (with cIPCW, the censoring
# weights of the whole sample, given as weights, so not refitted within a
# subgroup). Returns list(results, estimates), `estimates` with one row per
# threshold, model and subgroup.
subgroup_results <- function(g, data, y, P, labels, thresholds, horizon, cause, censoring,
                             cws, w, prior, interval, n_sim, parent, known = NULL) {
  # the warnings of each subgroup's own estimate (e.g. no treated patient
  # followed up to the horizon at some thresholds, or credible intervals that
  # could not be computed), given once with the subgroup's name; those about
  # the whole sample (credible intervals in general, the censoring weights)
  # are given once by nb_val() itself
  seen <- character()
  whole_sample <- "^Credible intervals show|cIPCW weight|censoring probabilit"
  # a known prevalence: that of the population, with the cases and controls it
  # is divided over
  prev <- if (!is.null(known))
    list(population = known$population, cases = sum(parent$observed$y == 1),
         controls = sum(parent$observed$y == 0))
  results <- lapply(levels(g), function(lev) {
    i <- which(g == lev)
    risks <- stats::setNames(lapply(seq_along(labels), function(m) unname(P[i, m])), labels)
    cip <- if (censoring == "cipcw")
      cipcw_control(weight_event = cws$weight_event[i], weight_horizon = cws$weight_horizon[i],
                    min_prob = NULL)
    quiet <- function(expr) withCallingHandlers(expr, warning = function(cnd) {
      msg <- conditionMessage(cnd)
      if (!grepl(whole_sample, msg))
        seen <<- unique(c(seen, paste0("Subgroup \"", lev, "\": ", msg)))
      invokeRestart("muffleWarning")
    })
    r <- quiet(nb_val(data = data[i, , drop = FALSE], predicted_risk = risks, outcome = y[i],
                      thresholds = thresholds, horizon = horizon, cause = cause, cipcw = cip,
                      weights = if (!is.null(w)) w[i], prevalence = prev, prior = prior))
    # cIPCW: in the draws (credible intervals, value of information), the
    # censoring model is refitted on the whole sample, as for these weights
    if (censoring == "cipcw")
      r$cipcw$parent <- list(v = voi_info(parent), rows = i)
    if (!is.null(interval)) r <- quiet(add_intervals(r, interval, n_sim))
    r$call <- NULL
    r$subgroup <- lev
    r
  })
  names(results) <- levels(g)
  for (msg in seen) warning(msg, call. = FALSE)
  est <- do.call(rbind, lapply(levels(g), function(lev) {
    e <- results[[lev]]$estimates
    i <- which(g == lev)
    data.frame(threshold = e$threshold, model = e$model, subgroup = lev,
               n = if (is.null(w)) length(i) else sum(w[i]),
               NB_model = e$NB_model, NB_all = e$NB_all, NB_none = e$NB_none)
  }))
  est$subgroup <- factor(est$subgroup, levels = levels(g))
  rownames(est) <- NULL
  list(results = results, estimates = est)
}

# ---- the checks of the framework (summary(), plot()) -------------------------

# The comparator of the subgroup analysis, the same strategy in every
# subgroup at a threshold. NULL (default) is "best default": treat all or
# treat none, whichever is better in the whole sample at each threshold, i.e.
# what would be done without a model. Otherwise "Treat All", "Treat None",
# "best default" or the label of another model.
check_comparator <- function(comparator, models) {
  if (is.null(comparator)) return("best default")
  ok <- c("Treat All", "Treat None", "best default", models)
  if (!is.character(comparator) || length(comparator) != 1 || !comparator %in% ok)
    stop("`comparator` must be one of ", paste0("\"", ok, "\"", collapse = ", "), ".",
         call. = FALSE)
  comparator
}

# The comparator at each threshold, by name: for "best default", "Treat All"
# where treating all has a positive net benefit in the whole sample, "Treat
# None" elsewhere.
comparator_at <- function(x, comparator) {
  a <- nb_all(x)
  if (comparator == "best default") return(ifelse(!is.na(a) & a > 0, "Treat All", "Treat None"))
  rep(comparator, length(a))
}

# The comparator in words, for axis labels and (long) the lines of summary().
comparator_text <- function(x, comparator, long = FALSE) {
  if (comparator != "best default") return(comparator)
  if (!long) return("the best default strategy")
  z <- nb_thresholds(x)
  o <- order(z)
  at <- comparator_at(x, comparator)[o]
  parts <- c(if (any(at == "Treat All")) paste("Treat All at", segments_of(z[o], at == "Treat All")),
             if (any(at == "Treat None")) paste("Treat None at", segments_of(z[o], at == "Treat None")))
  paste0("the best default strategy of the whole sample at each threshold (",
         paste(parts, collapse = ", "), ")")
}

# The credible interval of the difference in net benefit between model `m` and
# the comparator `comp` (one name per threshold) in the result `r` (the whole
# sample or a subgroup): list(lower, upper), NA where it is not available (no
# intervals, or two models that were not drawn jointly).
diff_interval <- function(r, m, comp) {
  lo <- hi <- rep(NA_real_, length(comp))
  if (is.null(r$interval)) return(list(lower = lo, upper = hi))
  e <- r$estimates[r$estimates$model == m, ]
  none <- comp == "Treat None"
  lo[none] <- e$NB_model_lower[none]
  hi[none] <- e$NB_model_upper[none]
  d <- r$interval$diff
  for (cc in setdiff(unique(comp), "Treat None")) {
    i <- comp == cc
    dd <- d[d$model == m & d$comparator == cc, , drop = FALSE]
    if (nrow(dd) == length(comp)) {
      lo[i] <- dd$lower[i]
      hi[i] <- dd$upper[i]
    }
  }
  list(lower = lo, upper = hi)
}

# The subgroup shares: from the sample (default; with a known prevalence, those
# of the population it implies), or given, named by subgroup.
subgroup_shares <- function(sg, shares) {
  lev <- levels(sg$estimates$subgroup)
  n <- tapply(sg$estimates$n, sg$estimates$subgroup, `[`, 1)[lev]
  if (is.null(shares)) return(if (is.null(sg$shares)) n / sum(n) else sg$shares[lev])
  if (!is.numeric(shares) || is.null(names(shares)) || anyNA(shares) || any(shares < 0) ||
      !setequal(names(shares), lev) || sum(shares) <= 0)
    stop("`shares` must be non-negative numbers named by the subgroups (",
         paste(lev, collapse = ", "), ").", call. = FALSE)
  s <- shares[lev]
  s / sum(s)
}

# `k`, the incremental utility of a true positive relative to a false negative
# (a - c) in each subgroup, e.g. the relative risk reduction of the treatment:
# values (a named vector) or ranges (a named list of c(lower, upper)).
check_k <- function(k, lev) {
  if (is.null(k)) return(NULL)
  bad <- function()
    stop("`k` must be positive values named by the subgroups (", paste(lev, collapse = ", "),
         "), e.g. k = c(", lev[1], " = 0.28, ", lev[2], " = 0.15), or ranges, e.g. ",
         "k = list(", lev[1], " = c(0.2, 0.3), ...).", call. = FALSE)
  if (is.null(names(k)) || !setequal(names(k), lev)) bad()
  if (is.list(k)) {
    if (!all(vapply(k, function(v) is.numeric(v) && length(v) == 2 && !anyNA(v) &&
                                   all(v > 0) && v[1] <= v[2], logical(1)))) bad()
    r <- do.call(rbind, k[lev])
    return(list(lower = r[, 1], upper = r[, 2], range = TRUE))
  }
  if (!is.numeric(k) || anyNA(k) || any(k <= 0)) bad()
  list(lower = k[lev], upper = k[lev], range = FALSE)
}

# The checks of the framework at each threshold and for each model: the
# subgroup-specific differences in net benefit against the comparator (diff_NB),
# the population difference (their share-weighted sum), whether they have the same sign (Step 2), the
# K-value (two subgroups with opposite signs) and, with k, whether population
# NB and population utility favour different strategies (Step 3).
subgroup_check <- function(x, comparator = NULL, k = NULL, shares = NULL) {
  sg <- x$subgroups
  comparator <- check_comparator(comparator, x$models)
  lev <- levels(sg$estimates$subgroup)
  G <- length(lev)
  s <- subgroup_shares(sg, shares)
  kk <- check_k(k, lev)
  e <- sg$estimates
  z <- nb_thresholds(x)
  models <- setdiff(x$models, if (comparator %in% x$models) comparator)
  comp_at <- comparator_at(x, comparator)       # the comparator at each threshold
  has_ci <- !is.null(x$interval)
  rows <- list()
  for (m in models) {
    d <- ci_lo <- ci_hi <- matrix(NA_real_, length(z), G, dimnames = list(NULL, lev))
    for (j in seq_len(G)) {
      ej <- e[e$model == m & e$subgroup == lev[j], ]
      comp <- if (comparator %in% x$models) e$NB_model[e$model == comparator & e$subgroup == lev[j]]
              else ifelse(comp_at == "Treat All", ej$NB_all, 0)
      d[, j] <- ej$NB_model - comp
      if (has_ci) {
        ci <- diff_interval(sg$results[[lev[j]]], m, comp_at)
        ci_lo[, j] <- ci$lower
        ci_hi[, j] <- ci$upper
      }
    }
    pop <- as.vector(d %*% s)
    conflict <- apply(d, 1, function(v) any(v > 1e-12, na.rm = TRUE) &&
                                          any(v < -1e-12, na.rm = TRUE))
    out <- data.frame(threshold = z, model = m, check.names = FALSE)
    # with credible intervals (nb_val(interval = )): the bounds after each
    # difference; for the population, from the draws of the whole sample (so
    # only with the sample's shares)
    for (j in seq_len(G)) {
      out[[paste0("diff_NB_", lev[j])]] <- d[, j]
      if (has_ci) {
        out[[paste0("diff_NB_", lev[j], "_lower")]] <- ci_lo[, j]
        out[[paste0("diff_NB_", lev[j], "_upper")]] <- ci_hi[, j]
      }
    }
    out$diff_NB_population <- pop
    if (has_ci && is.null(shares)) {
      ci <- diff_interval(x, m, comp_at)
      out$diff_NB_population_lower <- ci$lower
      out$diff_NB_population_upper <- ci$upper
    }
    out$signs <- ifelse(apply(d, 1, anyNA), NA, ifelse(conflict, "opposite", "same"))
    if (G == 2) {
      K <- -(s[2] * d[, 2]) / (s[1] * d[, 1])
      out$K <- ifelse(conflict, K, NA_real_)
    }
    if (!is.null(kk)) {
      if (!kk$range) {
        u <- as.vector(d %*% (s * kk$lower))
        out$diff_utility <- u
        out$consistent <- ifelse(is.na(u) | is.na(pop), NA,
                                 !(sign(u) * sign(pop) < 0))
      } else {
        lo <- as.vector(pmin(d * rep(kk$lower, each = nrow(d)),
                             d * rep(kk$upper, each = nrow(d))) %*% s)
        hi <- as.vector(pmax(d * rep(kk$lower, each = nrow(d)),
                             d * rep(kk$upper, each = nrow(d))) %*% s)
        out$diff_utility_lower <- lo
        out$diff_utility_upper <- hi
        out$consistent <- ifelse(is.na(pop), NA,
                                 !((pop > 0 & lo < 0) | (pop < 0 & hi > 0)))
      }
    }
    rows[[m]] <- out
  }
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL
  list(table = tab, comparator = comparator, comparator_at = comp_at,
       comparator_text = comparator_text(x, comparator, long = TRUE), shares = s, k = kk,
       levels = lev, variable = sg$variable)
}

# The lines of summary() about the subgroups.
subgroup_lines <- function(chk) {
  s <- chk$shares
  lev <- chk$levels
  lines <- paste0("Subgroups (", chk$variable, "): ",
                  paste0(lev, " (", round(100 * s), "%)", collapse = ", "),
                  "; difference in net benefit (diff_NB) against ", chk$comparator_text)
  tab <- chk$table
  for (m in unique(tab$model)) {
    t <- tab[tab$model == m, ]
    o <- order(t$threshold)
    opp <- !is.na(t$signs) & t$signs == "opposite"
    who <- if (length(unique(tab$model)) > 1) paste0(m, ": ") else ""
    miss <- is.na(t$signs)
    if (any(miss))
      lines <- c(lines, paste0(who, "the subgroup differences cannot be estimated at ",
                               segments_of(t$threshold[o], miss[o]), " (a subgroup's net ",
                               "benefit is NA there)"))
    if (!any(opp)) {
      lines <- c(lines, paste0(who, "the subgroup differences in net benefit have the same sign at ",
                               if (any(miss)) "every other threshold" else "every threshold",
                               ", so differences in a - c between subgroups ",
                               "cannot change the population conclusion",
                               if (any(miss)) " there"))
      next
    }
    lines <- c(lines, paste0(who, "opposite signs at ", segments_of(t$threshold[o], opp[o])))
    if (length(lev) == 2) {
      K <- t$K[opp]
      lines <- c(lines, paste0(who, "K-value (k_", lev[1], " / k_", lev[2], "): ",
                               if (length(K) == 1) fmt_num(K)
                               else paste(fmt_num(min(K)), "to", fmt_num(max(K)))))
    }
    if (!is.null(chk$k)) {
      inc <- !is.na(t$consistent) & !t$consistent
      lines <- c(lines, paste0(who, if (!any(inc))
        "with k, population NB and population utility favour the same strategy at every threshold"
        else paste0("with k, population NB and population utility ",
                    if (chk$k$range) "may favour" else "favour",
                    " different strategies at ", segments_of(t$threshold[o], inc[o]))))
    }
  }
  lines
}

#' The K-value from subgroup-specific net benefits
#'
#' The K-value of Wang et al. for two subgroups, from their differences in net
#' benefit (e.g. published values), without patient data: the critical ratio
#' \eqn{k_1/k_2} of the incremental utility of a true positive relative to a
#' false negative (\eqn{a - c}) at which population-level net benefit and
#' population utility start to favour different strategies,
#' \deqn{K = -\frac{n_2 \Delta NB_2}{n_1 \Delta NB_1}.}
#' It is defined when the two \eqn{\Delta NB} have opposite signs. The
#' population difference in net benefit has the sign of
#' \eqn{\Delta NB_1 (1 - K)} and the population difference in utility that of
#' \eqn{\Delta NB_1 (k_1/k_2 - K)}, so population net benefit and population
#' utility favour different strategies exactly when \eqn{K} lies between 1 and
#' \eqn{k_1/k_2}: if \eqn{K > 1}, when \eqn{k_1/k_2 > K}; if \eqn{K < 1}, when
#' \eqn{k_1/k_2 < K}.
#' With patient data, `summary()` of a result of [nb_val()] with `subgroup`
#' gives the same check at every threshold.
#'
#' @param diff_nb The difference in net benefit between the model and the
#'   comparator (the same strategy in both subgroups) in each of the two subgroups, named by subgroup, e.g.
#'   `c(Men = -0.0016, Women = 0.00345)`.
#' @param shares Optional relative sizes of the two subgroups, named like `diff_nb`.
#'   Default: equal.
#' @param k Optional \eqn{a - c} of each subgroup (e.g. the relative risk
#'   reductions of the treatment), named like `diff_nb`.
#' @return An object of class `voipred_k_value`, a list with `diff_nb`, `shares`,
#'   `K` (NA when the signs are the same), `k` and `consistent` (with `k`:
#'   whether population net benefit and population utility favour the same
#'   strategy), printed as a short report.
#' @references Wang J, Wang KZ, Van Calster B, van Geloven N, Steyerberg E,
#'   Wynants L. Population-level decision curve analysis may mislead the
#'   evaluation of prediction model usefulness under subgroup utility
#'   heterogeneity.
#' @examples
#' # SCORE2 at a 3% threshold (the case study of Wang et al.)
#' k_value(c(Men = -0.0016, Women = 0.00345))
#' k_value(c(Men = -0.0016, Women = 0.00345), k = c(Men = 0.28, Women = 0.15))
#' k_value(c(Men = -0.0016, Women = 0.00345), k = c(Men = 0.28, Women = 0.12))
#' @export
k_value <- function(diff_nb, shares = NULL, k = NULL) {
  if (!is.numeric(diff_nb) || length(diff_nb) != 2 || anyNA(diff_nb) || is.null(names(diff_nb)) ||
      any(!nzchar(names(diff_nb))))
    stop("`diff_nb` must be the differences in net benefit of two subgroups, named by subgroup, e.g. ",
         "c(Men = -0.0016, Women = 0.00345).", call. = FALSE)
  lev <- names(diff_nb)
  s <- if (is.null(shares)) c(0.5, 0.5) else {
    if (!is.numeric(shares) || !setequal(names(shares), lev) || any(shares <= 0))
      stop("`shares` must be two positive numbers named like `diff_nb`.", call. = FALSE)
    shares[lev] / sum(shares)
  }
  names(s) <- lev
  opposite <- sign(diff_nb[1]) * sign(diff_nb[2]) < 0
  K <- if (opposite) unname(-(s[2] * diff_nb[2]) / (s[1] * diff_nb[1])) else NA_real_
  kk <- NULL
  consistent <- NA
  if (!is.null(k)) {
    if (!is.numeric(k) || !setequal(names(k), lev) || any(k <= 0))
      stop("`k` must be two positive numbers named like `diff_nb`.", call. = FALSE)
    kk <- k[lev]
    pop <- sum(s * diff_nb)
    u <- sum(s * kk * diff_nb)
    consistent <- !(sign(u) * sign(pop) < 0)
  }
  structure(list(diff_nb = diff_nb, shares = s, K = K, k = kk, consistent = consistent),
            class = "voipred_k_value")
}

#' @export
print.voipred_k_value <- function(x, ...) {
  lev <- names(x$diff_nb)
  cat("Subgroup difference in net benefit (diff_NB): ", paste(lev, fmt_num(x$diff_nb), collapse = ", "),
      if (is.na(x$K)) " (same sign)" else " (opposite signs)", "\n", sep = "")
  cat("Shares: ", paste0(lev, " ", round(100 * x$shares), "%", collapse = ", "), "\n", sep = "")
  if (is.na(x$K)) {
    cat("The signs are the same: differences in a - c between the subgroups cannot\n",
        "change the population conclusion; there is no K-value.\n", sep = "")
    return(invisible(x))
  }
  cat("K-value (k_", lev[1], " / k_", lev[2], "): ", fmt_num(x$K), "\n", sep = "")
  # population delta NB has the sign of diff_nb[1] (1 - K), population delta
  # utility that of diff_nb[1] (k_1/k_2 - K): they disagree exactly when K lies
  # between 1 and k_1/k_2
  ratio <- paste0("k_", lev[1], " / k_", lev[2])
  if (abs(x$K - 1) < 1e-12) {
    cat("The population difference in net benefit is 0 (K = 1): population NB is ",
        "indifferent, and population utility decides.\n", sep = "")
  } else {
    cat("Population NB and population utility favour different strategies if ", ratio,
        " is ", if (x$K > 1) "above " else "below ", fmt_num(x$K), " (i.e. when the ",
        "K-value lies between 1 and ", ratio, ").\n", sep = "")
  }
  if (!is.null(x$k)) {
    r <- unname(x$k[1] / x$k[2])
    cat("With k: k_", lev[1], " / k_", lev[2], " = ", fmt_num(r), ", so population NB and ",
        "population utility ", if (x$consistent) "favour the same strategy"
        else "favour different strategies", ".\n", sep = "")
  }
  invisible(x)
}

# ---- plots -------------------------------------------------------------------

# The subgroup-specific differences in net benefit against the comparator
# (diff_NB) across thresholds, one curve per subgroup (and model), with the
# population difference.
subgroup_curve_spec <- function(x, comparator, shares, bands = FALSE) {
  chk <- subgroup_check(x, comparator = comparator, shares = shares)
  tab <- chk$table
  models <- unique(tab$model)
  several <- length(models) > 1
  curves <- band <- list()
  cols <- character()
  for (m in models) {
    t <- tab[tab$model == m, ]
    # the model's own colour, in shades: the population darkest, then the subgroups
    cols <- c(cols, model_shades(match(m, x$models), length(x$models),
                                 length(chk$levels) + 1)[c(seq_along(chk$levels) + 1, 1)])
    for (lev in c(chk$levels, "population")) {
      col <- paste0("diff_NB_", lev)
      lab <- if (lev == "population") "Population" else lev
      if (several) lab <- paste0(m, ": ", lab)
      curves[[length(curves) + 1]] <- curve_data(t$threshold, lab, t[[col]])
      # credible intervals (if computed): a band around each curve
      if (bands && !is.null(t[[paste0(col, "_lower")]]))
        band[[length(band) + 1]] <- data.frame(x = t$threshold, label = lab,
                                               lower = t[[paste0(col, "_lower")]],
                                               upper = t[[paste0(col, "_upper")]])
    }
  }
  d <- do.call(rbind, curves)
  d$label <- factor(d$label, levels = unique(d$label))
  lev <- levels(d$label)
  ctext <- comparator_text(x, chk$comparator)
  sp <- new_spec(d, stats::setNames(cols, lev), "Threshold probability",
                 paste0("Difference in NB against ", ctext), hline = 0,
                 band = if (length(band)) do.call(rbind, band))
  sp$comparator <- chk$comparator
  sp$comparator_text <- ctext
  sp
}

# The inconsistency region at one threshold (two subgroups), as in Figures 2
# and 5 of Wang et al.: the boundary lines y = -(n1/n2) x and, with k,
# y = -(n1 k1)/(n2 k2) x, the region between them shaded, the observed point
# (diff_NB_1, diff_NB_2), and the line through it, whose slope gives the
# K-value.
subgroup_region_plot <- function(x, threshold, model, comparator, k, shares) {
  chk <- subgroup_check(x, comparator = comparator, k = k, shares = shares)
  lev <- chk$levels
  if (length(lev) != 2)
    stop("The inconsistency region is for two subgroups; with ", length(lev),
         " subgroups use summary(res, k = ) (Wang et al., multiple subgroups).",
         call. = FALSE)
  if (!is.null(chk$k) && chk$k$range)
    stop("The region plot needs values of `k`, not ranges.", call. = FALSE)
  tab <- chk$table
  if (is.null(model)) model <- tab$model[1]
  if (!model %in% tab$model)
    stop("`model` must be one of ", paste0("\"", unique(tab$model), "\"", collapse = ", "),
         ".", call. = FALSE)
  if (missing(threshold) || is.null(threshold) || !is.numeric(threshold) ||
      length(threshold) != 1)
    stop("`threshold` must be one of the thresholds of the result, e.g. threshold = 0.05.",
         call. = FALSE)
  t <- tab[tab$model == model, ]
  j <- which(abs(t$threshold - threshold) < 1e-9)
  if (!length(j))
    stop("`threshold` (", threshold, ") is not one of the thresholds of the result.",
         call. = FALSE)
  px <- t[[paste0("diff_NB_", lev[1])]][j]
  py <- t[[paste0("diff_NB_", lev[2])]][j]
  s <- chk$shares
  s1 <- -s[1] / s[2]
  lim <- 1.6 * max(abs(c(px, py)), 1e-6)
  xs <- c(-lim, lim)
  lines <- data.frame(x = xs, y = s1 * xs, line = "y = -(n1/n2) x")
  shade <- NULL
  if (!is.null(chk$k)) {
    s2 <- -(s[1] * chk$k$lower[1]) / (s[2] * chk$k$lower[2])
    lines <- rbind(lines, data.frame(x = xs, y = s2 * xs, line = "y = -(n1 k1)/(n2 k2) x"))
    shade <- rbind(data.frame(x = c(0, lim, lim), y = c(0, s1 * lim, s2 * lim), part = 1),
                   data.frame(x = c(0, -lim, -lim), y = c(0, -s1 * lim, -s2 * lim), part = 2))
  }
  K <- t$K[j]
  if (!is.na(K))
    lines <- rbind(lines, data.frame(x = xs, y = (py / px) * xs,
                                     line = paste0("observed (K = ", fmt_num(K), ")")))
  lines$line <- factor(lines$line, levels = unique(lines$line))
  cols <- c("black", "steelblue", "firebrick")[seq_along(levels(lines$line))]
  p <- ggplot(lines, aes(x = .data$x, y = .data$y))
  if (!is.null(shade))
    p <- p + ggplot2::geom_polygon(data = shade, aes(group = .data$part), fill = "grey80",
                                   alpha = 0.6, inherit.aes = TRUE)
  p + geom_hline(yintercept = 0, colour = "grey70") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey70") +
    geom_line(aes(colour = .data$line), linetype = "dashed", linewidth = 0.7) +
    ggplot2::geom_point(data = data.frame(x = px, y = py), size = 3) +
    scale_color_manual(values = cols, name = NULL) +
    coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    labs(x = paste0("Difference in NB in ", lev[1]), y = paste0("Difference in NB in ", lev[2]),
         title = paste0(model, " at threshold ", threshold, ", against ", chk$comparator_at[j],
                        if (chk$comparator == "best default")
                          " (the best default strategy at this threshold)"),
         subtitle = if (!is.null(chk$k))
           paste0("Grey: inconsistency region (k_", lev[1], " / k_", lev[2], " = ",
                  fmt_num(chk$k$lower[1] / chk$k$lower[2]), "); the point is ",
                  if (isTRUE(t$consistent[j])) "outside it" else "inside it")
           else if (!is.na(K)) "Opposite signs; give k to draw the inconsistency region"
           else "Same signs: no inconsistency is possible") +
    theme_minimal() + theme(legend.position = "right")
}
