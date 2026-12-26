# print(), summary() and as.data.frame() methods of the results of nb_val(),
# evpi() (with its P(useful) and P(best)) and evsi(). (The plot() methods are in plot.R
# and plot_voi.R.)

# ---- nb_val() --------------------------------------------------------------------

#' Summarise the net benefit of a model
#'
#' `print()` shows the net benefit at the first thresholds; `summary()` adds
#' the best strategy at each threshold, the largest gain of each model, and
#' the models' sensitivity and specificity; `as.data.frame()` returns the
#' estimates at every threshold.
#'
#' All three have the same layout, for one model or several: one row per
#' threshold and model, the model's label in the column `model`, and the
#' columns `NB_model`, `NB_all`, `NB_none`, `delta_NB` and `net_FP_avoided`
#' (net false positives avoided against treat all; see [nb_val()]);
#' `summary()` and `as.data.frame()` add the sensitivity and specificity (`Se`,
#' `Sp`), and `as.data.frame()`, for a binary outcome, the counts `TP`, `FP`,
#' `FN` and `TN` (also in `$counts`). `print()` and `summary()` sort the rows
#' by threshold, so that the models are side by side; `as.data.frame()` keeps
#' the order of the estimates (by model, then threshold). The methods of the
#' value-of-information results work in the same way (see "One layout" in
#' [summary.voipred_voi]).
#'
#' With credible intervals (`nb_val(interval = )`), `print()` and `summary()`
#' show the interval of `NB_model` and of `delta_NB` in a column after each of
#' them, named by the level and the quantity, e.g. `95% CrI (NB_model)`, with
#' values like `(0.0208, 0.0596)`; the header says how they were computed.
#' The intervals of `NB_all` and `net_FP_avoided` are not printed (the table
#' would not fit; the line under it says so). The table of `summary()`
#' (`summary(res)$table`) and `as.data.frame()` have every bound as a number
#' (`NB_model_lower`, `NB_model_upper`, `NB_all_lower`, ...,
#' `net_FP_avoided_upper`); `plot(bands = TRUE)` draws them as bands. With
#' subgroups, the subgroup
#' differences in net benefit get their intervals too: `summary()` shows them
#' after each difference, e.g. `95% CrI (male)`, `as.data.frame()` has
#' `diff_NB_lower` and `diff_NB_upper`, and
#' `plot(type = "subgroups", bands = TRUE)` draws them.
#'
#' @param object,x A result of [nb_val()].
#' @param comparator,k,shares For a result with subgroups (`nb_val(subgroup =
#'   )`, see "Subgroups" in [nb_val()]): the comparator of the subgroup
#'   differences in net benefit, the same strategy in every subgroup at a
#'   threshold. Default (`NULL`): `"best default"`, treat all or treat none,
#'   whichever has the larger net benefit in the whole sample at each threshold
#'   (treat none on a tie), so the comparator can change from one threshold to
#'   the next; `summary()` says at which thresholds it is treat all and at which
#'   treat none, and `as.data.frame()` names it in the column `comparator`. Or
#'   `"Treat All"`, `"Treat None"` (the same at every threshold) or another
#'   model of the result. `k`, the incremental utility of a
#'   true positive relative to a false negative (\eqn{a - c}) in each subgroup,
#'   e.g. the relative risk reduction of the treatment: values named by
#'   subgroup, e.g. `c(male = 0.28, female = 0.15)`, or (any number of
#'   subgroups) ranges, e.g. `list(male = c(0.2, 0.3), ...)`; `shares`, the
#'   relative sizes of the subgroups in the target population (default: in the
#'   sample, or with a known `prevalence` those it implies, see [nb_val()]). `summary()` then adds the checks of Wang et al.: the subgroup
#'   differences in net benefit against the comparator (`diff_NB_<subgroup>`;
#'   distinct from `delta_NB`, which is against the best default strategy of
#'   each group), their share-weighted sum (`diff_NB_population`), whether
#'   they have the same sign, the K-value (two subgroups) and, with `k`, the
#'   utility-weighted difference (`diff_utility`) and whether population net benefit
#'   and population utility favour the same strategy (`consistent`).
#'   `as.data.frame()` uses `comparator` and `shares` in the same way for its
#'   columns `comparator` and `diff_NB` (see Value); they are an error for a
#'   result without subgroups.
#' @param thresholds Optional thresholds to show in the table (among those of
#'   the result); default: all, of which the first 10 are printed.
#' @param n Number of thresholds printed. Default 10.
#' @param per Scale of the net benefit: the number of patients it is
#'   expressed per. Default 1 (per patient, the usual scale); e.g.
#'   `per = 100000` gives the net number of true positives per 100,000
#'   patients. `print()` and `summary()` show `NB_model`, `NB_all`, `NB_none`
#'   and `delta_NB` on that scale (the header says so); `as.data.frame()`
#'   keeps the per-patient columns and adds the scaled ones, named
#'   `<column>_per_<per>` (e.g. `NB_model_per_100000`). The result itself is
#'   always per patient. The
#'   default can be set once with `options(voipred.per = 100000)`.
#' @param row.names,optional Not used (as in [as.data.frame()]).
#' @param ... Not used: an argument that the method does not have is an error
#'   (e.g. `unit`, which is for EVPI and EVSI: here the net false positives
#'   avoided are the column `net_FP_avoided`).
#' @return `summary()`: an object of class `summary.voipred_nb`, printed as
#'   shown, a list with the same elements as every summary of voipred:
#'   `header`; `lines` (the best strategy at each threshold, and the largest
#'   `delta_NB` of each model); `table` (columns `threshold`, `model`, `Se`,
#'   `Sp`, `NB_model`, `NB_all`, `NB_none`, `delta_NB`, `net_FP_avoided`, and
#'   with credible intervals the bounds, as numbers); `subgroups` (`NULL`
#'   without subgroups); and `all_rows`. With
#'   subgroups, its `subgroups` element has the lines of the report, the table
#'   of the checks (`table`: `diff_NB_<subgroup>`, `diff_NB_population`,
#'   `signs` (`"same"` or `"opposite"`), `K`, with `k` also `diff_utility` and `consistent`, and with
#'   credible intervals `diff_NB_<subgroup>_lower` and `_upper`;
#'   `diff_NB_population_lower` and `_upper` are from the draws of the whole
#'   sample, so they are given only when `shares` is not set) and the
#'   comparator used. `as.data.frame()`: the complete table, the
#'   `estimates` (columns `threshold`, `model`, `NB_model`,
#'   `NB_all`, `NB_none`, `delta_NB`, `net_FP_avoided`, with credible intervals
#'   also the bounds) with `Se` and `Sp` after `model` and, for a binary
#'   outcome, `TP`, `FP`, `FN` and `TN` at the end. With subgroups, one row per
#'   threshold, subgroup and model, with the columns `subgroup` (`"All"` for
#'   the whole sample) and `n` after `threshold` (as in the tables of [evpi()]
#'   and [evsi()]), and the same differences as `summary()`: `comparator` (the comparator's
#'   name at that threshold) and `diff_NB`, the difference in net benefit
#'   against it in that subgroup (in the rows of `"All"`, the share-weighted
#'   population difference; `NA` in the rows of a model that is itself the
#'   comparator), with credible intervals also `diff_NB_lower` and
#'   `diff_NB_upper`. `delta_NB` remains the difference against each group's
#'   own best default strategy, so it can differ from `diff_NB`.
#' @details The best strategy at a threshold is the model with the largest
#'   `delta_NB` if it is positive, otherwise `"Treat All"` if its net benefit is
#'   positive, otherwise `"Treat None"`.
#'
#'   `"All"` and "population": in the tables, `"All"` is the whole validation
#'   sample. The population difference of the subgroup checks
#'   (`diff_NB_population`, "Population" in `plot(type = "subgroups")`) is the
#'   sum of the subgroup differences weighted by `shares`: the whole sample's
#'   when `shares` is not set, a target population with other subgroup sizes
#'   otherwise. For a binary outcome, sensitivity and
#'   specificity are posterior means (the observed proportions with the default
#'   improper prior). For survival and competing-risks outcomes they are those
#'   of the event by the horizon, from the same estimates as the net benefit:
#'   with Kaplan-Meier, from the Kaplan-Meier (Aalen-Johansen) risk by
#'   the horizon \eqn{F}, the share treated \eqn{q} and the risk among the
#'   treated \eqn{F_+}, \eqn{Se = q F_+ / F} and
#'   \eqn{Sp = 1 - q (1 - F_+) / (1 - F)}; with cIPCW (`cipcw`), the
#'   IPCW-weighted proportions of the cIPCW estimator.
#' @seealso [nb_val()], [plot.voipred_nb()]
#' @examples
#' df_dev_binary <- gusto[1:5000, ]
#' df_val_binary <- gusto[5001:5500, ]
#' fit <- glm(day30 ~ age + Killip + sysbp + pulse,
#'            family = binomial, data = df_dev_binary)
#' df_val_binary$p <- predict(fit, newdata = df_val_binary, type = "response")
#' res <- nb_val(data = df_val_binary,
#'               predicted_risk = df_val_binary$p,
#'               outcome = "day30",
#'               thresholds = seq(0.01, 0.3, by = 0.01))
#' res
#' summary(res)
#' summary(res, thresholds = c(0.05, 0.1, 0.2))
#' head(as.data.frame(res))
#' @name summary.voipred_nb
NULL

#' @rdname summary.voipred_nb
#' @export
print.voipred_nb <- function(x, n = 10, per = getOption("voipred.per", 1), ...) {
  check_no_dots(list(...), "print()", "`n` and `per`", hints = nb_hints)
  per <- check_per(per)
  if (!is.null(x$interval)) interval_warning()
  cat(with_per(nb_header(x), per), "\n\n", sep = "")
  e <- scale_cols(by_threshold(x$estimates, "model", x$models), nb_cols, per)
  print_rows(ci_columns(e, x$interval$level), n, "use summary() or as.data.frame()",
             per_threshold = TRUE)
  ci_note(x$interval)
  if (!is.null(x$subgroups))
    cat("# Subgroups (", x$subgroups$variable, "): ",
        paste(levels(x$subgroups$group), collapse = ", "),
        "; summary() checks them\n", sep = "")
  invisible(x)
}

# A table as printed: the credible interval of NB_model and of delta_NB (their
# bounds are the numeric columns <column>_lower and <column>_upper of the
# table) as one text column after each of them, e.g. "(0.0208, 0.0596)", named
# by the level and the column, e.g. "95% CrI (NB_model)". The other bounds
# (NB_all, net_FP_avoided) are not printed: they stay in the table of
# summary() and in as.data.frame() (ci_note() says so).
ci_columns <- function(tab, level, show = c("NB_model", "delta_NB")) {
  bounds <- grepl("_(lower|upper)$", names(tab))
  if (is.null(level) || !any(bounds)) return(tab[, !bounds, drop = FALSE])
  for (k in show) {
    lo <- paste0(k, "_lower")
    hi <- paste0(k, "_upper")
    if (!all(c(k, lo, hi) %in% names(tab))) next
    i <- match(k, names(tab))
    name <- paste0(format(100 * level, trim = TRUE), "% CrI (", k, ")")
    txt <- ci_text(tab[[lo]], tab[[hi]], tab[[k]])
    tab <- cbind(tab[seq_len(i)], stats::setNames(data.frame(txt), name),
                 tab[-seq_len(i)])
  }
  tab[, !grepl("_(lower|upper)$", names(tab)), drop = FALSE]
}

# The line under a printed table with intervals: where the other bounds are.
ci_note <- function(interval) {
  if (!is.null(interval))
    cat("# Intervals of NB_all and net_FP_avoided (and all the bounds as numbers): ",
        "as.data.frame()\n", sep = "")
}

ci_text <- function(lo, hi, ref) {
  lo[!is.na(lo) & abs(lo) < 1e-12] <- 0            # no "-0.0000"
  hi[!is.na(hi) & abs(hi) < 1e-12] <- 0
  m <- suppressWarnings(max(abs(c(ref, lo, hi)[is.finite(c(ref, lo, hi))])))
  dec <- if (!is.finite(m) || m == 0) 4 else min(10, max(0, 4 - floor(log10(m)) - 1))
  out <- paste0("(", formatC(lo, format = "f", digits = dec), ", ",
                formatC(hi, format = "f", digits = dec), ")")
  out[is.na(lo) | is.na(hi)] <- "NA"
  out
}

#' @rdname summary.voipred_nb
#' @export
summary.voipred_nb <- function(object, thresholds = NULL,
                               per = getOption("voipred.per", 1),
                               comparator = NULL, k = NULL, shares = NULL, ...) {
  check_no_dots(list(...), "summary()",
                "`thresholds`, `per`, `comparator`, `k` and `shares`", hints = nb_hints)
  per <- check_per(per)
  if (is.null(object$subgroups) && (!missing(comparator) || !is.null(k) || !is.null(shares)))
    stop("`comparator`, `k` and `shares` are for subgroups: compute the result with ",
         "nb_val(subgroup = ).", call. = FALSE)
  if (!is.null(object$interval)) interval_warning()
  e <- object$estimates
  M <- length(object$models)
  z <- nb_thresholds(object)
  Z <- length(z)
  ss <- sens_spec_of(object)
  # the estimates (with the bounds of the credible intervals, as numbers) and
  # the sensitivity and specificity
  tab <- cbind(e[, 1:2], Se = ss$Se, Sp = ss$Sp, e[, -(1:2), drop = FALSE])
  best <- best_strategy(object)
  o <- order(z)
  largest <- vapply(object$models, function(m) {
    d <- e$delta_NB[e$model == m]
    ok <- is.finite(d) & d > 1e-12
    if (!any(ok)) return(NA_character_)
    j <- which(ok)[which.max(d[ok])]
    sprintf("%s at %s", fmt_num(d[j] * per), fmt_zs(z)[j])
  }, character(1))
  largest <- paste0("Largest delta_NB: ", paste0(object$models, " ",
                    ifelse(is.na(largest), "none (never better than both default strategies)",
                           largest), collapse = "; "))
  # by threshold, then model (the estimates are by model, then threshold)
  zrows <- select_rows(z, thresholds)
  rows <- as.vector(t(outer(zrows, (seq_len(M) - 1) * Z, `+`)))
  sub <- NULL
  if (!is.null(object$subgroups)) {
    chk <- subgroup_check(object, comparator = comparator, k = k, shares = shares)
    st <- chk$table
    st <- scale_cols(st, grep("^diff_NB_|^diff_utility", names(st), value = TRUE), per)
    zs <- unique(st$threshold)[select_rows(unique(st$threshold), thresholds)]
    st <- st[vapply(st$threshold, function(t) any(abs(t - zs) < 1e-9), logical(1)), ,
             drop = FALSE]
    # by threshold, then model, as the table above
    st <- st[order(st$threshold, match(st$model, object$models)), , drop = FALSE]
    rownames(st) <- NULL
    sub <- list(lines = subgroup_lines(chk), table = st, check = chk,
                level = object$interval$level)
  }
  tab <- scale_cols(tab[rows, , drop = FALSE], nb_cols, per)
  rownames(tab) <- NULL
  structure(list(header = with_per(nb_header(object), per),
                 lines = c(paste("Best strategy:", segments_text(z[o], best[o])), largest),
                 table = tab, subgroups = sub, all_rows = is.null(thresholds)),
            level = object$interval$level, class = "summary.voipred_nb")
}

#' @export
print.summary.voipred_nb <- function(x, n = 10, ...) {
  check_no_dots(list(...), "print()", "`n`")
  cat(x$header, "\n", paste(x$lines, collapse = "\n"), "\n\n", sep = "")
  print_rows(ci_columns(x$table, attr(x, "level")), if (x$all_rows) n else Inf,
             "summary(x, thresholds = ) to choose", per_threshold = TRUE)
  if (!is.null(attr(x, "level"))) ci_note(TRUE)
  if (!is.null(x$subgroups)) {
    cat("\n", paste(x$subgroups$lines, collapse = "\n"), "\n\n", sep = "")
    print_rows(subgroup_ci_text(x$subgroups$table, x$subgroups$level),
               if (x$all_rows) n else Inf,
               "summary(x, thresholds = ) to choose", per_threshold = TRUE)
  }
  invisible(x)
}

# The subgroup table of summary() as printed: the bounds of each difference
# (columns diff_NB_<subgroup>_lower and _upper, kept as numbers in the summary)
# as one text column after it, e.g. "95% CrI (male)".
subgroup_ci_text <- function(tab, level) {
  lower <- grep("^diff_NB_.*_lower$", names(tab), value = TRUE)
  if (!length(lower) || is.null(level)) return(tab)
  for (lo in lower) {
    k <- sub("_lower$", "", lo)
    hi <- paste0(k, "_upper")
    name <- paste0(format(100 * level, trim = TRUE), "% CrI (", sub("^diff_NB_", "", k), ")")
    i <- match(k, names(tab))
    txt <- ci_text(tab[[lo]], tab[[hi]], tab[[k]])
    tab <- cbind(tab[seq_len(i)], stats::setNames(data.frame(txt), name),
                 tab[setdiff(names(tab)[-seq_len(i)], c(lo, hi))])
  }
  tab
}

#' @rdname summary.voipred_nb
#' @export
as.data.frame.voipred_nb <- function(x, row.names = NULL, optional = FALSE,
                                     per = getOption("voipred.per", 1),
                                     comparator = NULL, shares = NULL, ...) {
  check_no_dots(list(...), "as.data.frame()", "`per`, `comparator` and `shares`",
                allow = "stringsAsFactors", hints = nb_hints)
  per <- check_per(per)
  if (is.null(x$subgroups) && (!missing(comparator) || !is.null(shares)))
    stop("`comparator` and `shares` are for subgroups: compute the result with ",
         "nb_val(subgroup = ).", call. = FALSE)
  if (!is.null(x$interval)) interval_warning()
  e <- nb_export(x)
  cols <- nb_cols
  if (!is.null(x$subgroups)) {
    # the whole sample ("All") and each subgroup (its own complete result, with
    # its delta NB and, with `interval`, its credible intervals)
    sg <- x$subgroups
    n_of <- function(r) if (is.null(r$weights)) r$outcome$n else sum(r$weights)
    parts <- c(list(All = x), sg$results)
    # `subgroup` and `n` after the threshold, as in the tables of evpi() and evsi()
    e <- do.call(rbind, lapply(names(parts), function(nm) {
      d <- nb_export(parts[[nm]])
      cbind(d[, 1, drop = FALSE], subgroup = nm, n = n_of(parts[[nm]]),
            d[, -1, drop = FALSE])
    }))
    e$subgroup <- factor(e$subgroup, levels = c("All", levels(sg$group)))
    rownames(e) <- NULL
    # the difference against the comparator of the subgroup analysis (the same
    # strategy in every subgroup), as in summary(): diff_NB, with the
    # comparator at each threshold; "All" is the population difference
    chk <- subgroup_check(x, comparator = comparator, shares = shares)
    t <- chk$table
    z <- nb_thresholds(x)
    e$comparator <- chk$comparator_at[match(e$threshold, z)]
    e$diff_NB <- NA_real_
    if (!is.null(x$interval)) e$diff_NB_lower <- e$diff_NB_upper <- NA_real_
    e <- e[, c(setdiff(names(e), c("diff_NB_upper", "diff_NB_lower")),
               intersect(c("diff_NB_lower", "diff_NB_upper"), names(e)))]
    for (m in unique(t$model)) for (g in levels(e$subgroup)) {
      i <- which(e$model == m & e$subgroup == g)
      tm <- t[t$model == m, ]
      j <- match(e$threshold[i], tm$threshold)
      k <- paste0("diff_NB_", if (g == "All") "population" else g)
      e$diff_NB[i] <- tm[[k]][j]
      if (!is.null(tm[[paste0(k, "_lower")]])) {
        e$diff_NB_lower[i] <- tm[[paste0(k, "_lower")]][j]
        e$diff_NB_upper[i] <- tm[[paste0(k, "_upper")]][j]
      }
    }
    # the counts (binary outcome) stay at the end
    cn <- intersect(c("TP", "FP", "FN", "TN"), names(e))
    e <- e[, c(setdiff(names(e), cn), cn)]
    cols <- c(cols, "diff_NB", "diff_NB_lower", "diff_NB_upper")
  }
  add_per_cols(e, cols, per)
}

# The complete table of a result of nb_val(): its estimates, with the
# sensitivity and specificity after the model and, for a binary outcome, the
# counts of true and false positives and negatives at the end.
nb_export <- function(r) {
  e <- r$estimates
  ss <- sens_spec_of(r)
  out <- cbind(e[, 1:2], Se = ss$Se, Sp = ss$Sp, e[, -(1:2), drop = FALSE])
  if (!is.null(r$counts)) {
    i <- match(paste(e$threshold, e$model), paste(r$counts$threshold, r$counts$model))
    out <- cbind(out, r$counts[i, c("TP", "FP", "FN", "TN"), drop = FALSE])
  }
  rownames(out) <- NULL
  out
}

sens_spec_of <- function(x) {
  if (x$outcome$type == "binary") sens_spec(x)
  else if (identical(x$outcome$censoring, "cipcw")) sens_spec_cipcw(x)
  else sens_spec_km(x)
}

# What to say when an argument of the value-of-information methods is given
# to a method of nb_val().
nb_hints <- c(unit = paste("For a result of nb_val(), the net false positives avoided are the",
                           "column `net_FP_avoided`, and plot(type = \"fp_avoided\") draws them."))

# ---- value of information ----------------------------------------------------

#' Summarise value-of-information results
#'
#' `print()` shows the results at the first thresholds; `summary()` gives the
#' main findings in words, and a table:
#' * EVPI ([evpi()], `e`): where EVPI is positive and where it is largest, and
#'   EVPI and relative EVPI at each threshold;
#' * P(useful) (`e$p_useful`, from [evpi()]): for each model, the thresholds
#'   where P(useful) is above 0.95, between 0.5 and 0.95, and below 0.5, and
#'   P(useful) at each threshold;
#' * P(best) (`e$p_best`, from [evpi()]): the most likely best strategy along
#'   the thresholds, and at each threshold that strategy and its P(best)
#'   (`print()` and `as.data.frame()` have P(best) of every strategy);
#' * EVSI ([evsi()]): the share of EVPI that a future study of each size
#'   recovers at the threshold with the largest EVPI, and at each threshold
#'   EVSI, EVPI and that share (`EVSI_share`, EVSI / EVPI, printed in percent;
#'   `NA`, printed "-", where EVPI is 0).
#'
#' `as.data.frame()` returns the full results (the `estimates`).
#'
#' **One layout.** The methods of every result of voipred work in the same
#' way (also those of [nb_val()], see [summary.voipred_nb()]):
#' * the tables have one row per threshold, or per threshold and model
#'   (P(useful)), strategy (P(best), `ENB`) or future sample size ([evsi()]),
#'   in a column of that name, with the values in columns of fixed names
#'   (`EVPI`, `rEVPI`, `p_useful`, `p_best`, `EVSI`, `ENB`). With subgroups,
#'   `as.data.frame()` has the columns `subgroup` (`"All"` for the whole
#'   sample) and `n` (its number of patients) after `threshold`;
#' * `print()` and `summary()` sort the rows by threshold and print the first
#'   `n` thresholds; the line under the table says how many more there are;
#' * `summary()` returns a list with the same elements for every result:
#'   `header` (what was computed), `lines` (the findings in words), `table`
#'   (a data frame of numbers, never text), `subgroups` (`NULL` without
#'   subgroups; otherwise a list with the same `lines` and `table` for the
#'   subgroups) and `all_rows` (whether the table has every threshold);
#' * the strategies are named `"Treat All"` and `"Treat None"` everywhere, and
#'   listed after the models;
#' * an argument that a method does not have is an error (e.g. `per` for
#'   P(useful), a probability), not silently ignored.
#'
#' @param object,x A result of [evpi()] or [evsi()], or the P(useful) or P(best)
#'   of a result `e` of [evpi()] (`e$p_useful`, `e$p_best`).
#' @param thresholds Optional thresholds to show in the table (among those of
#'   the result). Default: all, of which the first 10 are printed.
#' @param n Number of thresholds printed. Default 10.
#' @param unit The unit of EVPI and EVSI: `"tp"` (default), net true
#'   positives, the unit of net benefit; or `"fp_avoided"`, net false positives
#'   avoided, i.e. divided by the threshold odds \eqn{t/(1-t)} (as the gain of a
#'   model over treat all is converted into net false positives avoided; not
#'   defined at a threshold of 0). The header (and the y axis) says so;
#'   `as.data.frame(unit = "fp_avoided")` adds the converted columns
#'   (`EVPI_FP_avoided`, `EVSI_FP_avoided`, named like `net_FP_avoided` of
#'   [nb_val()]) to the per-patient ones.
#' @param per Scale of EVPI and EVSI: the number of patients they are
#'   expressed per. Default 1 (per patient); e.g. `per = 100000` gives the
#'   expected gain in net true positives per 100,000 patients. `print()` and
#'   `summary()` show `EVPI` (and `EVSI`) on that scale, and the header says
#'   so; `as.data.frame()` keeps the per-patient columns and adds the scaled
#'   ones, named `<column>_per_<per>` (e.g. `EVPI_per_100000`). Relative EVPI
#'   and the probabilities (P(useful), P(best), `EVSI_share`) have no unit and
#'   are never scaled. The result itself is always per patient. The default
#'   can be set once with `options(voipred.per = 100000)`.
#' @param what For `as.data.frame()` of a result of [evpi()], which table:
#'   `"EVPI"` (default: `ENB_current`, `ENB_perfect`, `EVPI`, `rEVPI` at each
#'   threshold), `"ENB"` (the expected net benefit of every strategy, columns
#'   `threshold`, `strategy`, `ENB`; also `e$ENB`), `"p_useful"` or `"p_best"`
#'   (the same as `as.data.frame(e$p_useful)` and `as.data.frame(e$p_best)`).
#'   With subgroups, every table has the whole sample and each subgroup.
#' @param row.names,optional Not used (as in [as.data.frame()]).
#' @param ... Not used: an argument that the method does not have is an error.
#' @return `summary()`: an object of class `summary.<class>`, a list with
#'   `header`, `lines`, `table`, `subgroups` and `all_rows` (see "One
#'   layout"), printed as shown.
#'   `as.data.frame()`: the `estimates` data frame (see `what` for the other
#'   tables of [evpi()]).
#' @seealso [evpi()], [evsi()]
#' @examples
#' df_dev_binary <- gusto[1:5000, ]
#' df_val_binary <- gusto[5001:5500, ]
#' fit1 <- glm(day30 ~ age + Killip + sysbp + pulse,
#'             family = binomial, data = df_dev_binary)
#' df_val_binary$p1 <- predict(fit1, newdata = df_val_binary, type = "response")
#' fit2 <- glm(day30 ~ age, family = binomial, data = df_dev_binary)
#' df_val_binary$p2 <- predict(fit2, newdata = df_val_binary, type = "response")
#' z <- seq(0.01, 0.3, by = 0.01)
#' res1 <- nb_val(data = df_val_binary,
#'                predicted_risk = df_val_binary$p1,
#'                outcome = "day30",
#'                thresholds = z,
#'                label = "Full")
#' res2 <- nb_val(data = df_val_binary,
#'                predicted_risk = df_val_binary$p2,
#'                outcome = "day30",
#'                thresholds = z,
#'                label = "Age only")
#' set.seed(1)
#' e <- evpi(res1, res2)
#' e
#' summary(e)
#' summary(e$p_useful)
#' summary(e$p_best)
#' set.seed(1)
#' summary(evsi(res1, res2, future_n = c(500, 1000, 2000)))
#' @name summary.voipred_voi
NULL

#' @rdname summary.voipred_voi
#' @export
print.voipred_evpi <- function(x, n = 10, per = getOption("voipred.per", 1),
                               unit = c("tp", "fp_avoided"), ...) {
  check_no_dots(list(...), "print()", "`n`, `per` and `unit`")
  per <- check_per(per)
  unit <- check_unit(unit)
  cat(voi_header("EVPI", x, per, unit), "\n\n", sep = "")
  e <- fp_units(x$estimates[, c("threshold", "EVPI", "rEVPI")], "EVPI", unit)
  print_rows(scale_cols(e, "EVPI", per), n,
             "use summary() or as.data.frame()", per_threshold = TRUE)
  if (!is.null(x$p_best))
    cat("# From the same draws: P(useful) in $p_useful, P(best) in $p_best\n")
  false_zero_note(x)
  voi_subgroup_note(x, "EVPI")
  invisible(x)
}

#' @rdname summary.voipred_voi
#' @export
summary.voipred_evpi <- function(object, thresholds = NULL,
                                 per = getOption("voipred.per", 1), unit = c("tp", "fp_avoided"),
                                 ...) {
  check_no_dots(list(...), "summary()", "`thresholds`, `per` and `unit`")
  per <- check_per(per)
  unit <- check_unit(unit)
  e <- fp_units(object$estimates, "EVPI", unit)
  pos <- is.finite(e$EVPI) & e$EVPI > 1e-12
  line <- if (any(pos)) {
    j <- which(pos)[which.max(e$EVPI[pos])]
    o <- order(e$threshold)
    sprintf("EVPI > 0 at %s; largest %s at %s",
            segments_of(e$threshold[o], pos[o]), fmt_num(e$EVPI[j] * per),
            fmt_zs(e$threshold)[j])
  } else if (is.null(object$false_zero))
    "EVPI is 0 at every threshold: the best strategy is certain"
  else "EVPI is 0 at every threshold"
  line <- c(line, false_zero_line(object))
  # EVPI only (as as.data.frame()); P(useful) and P(best) have their own summary()
  tab <- data.frame(threshold = e$threshold, EVPI = e$EVPI * per, rEVPI = e$rEVPI)
  rows <- select_rows(e$threshold, thresholds)
  voi_summary("summary.voipred_evpi", voi_header("EVPI", object, per, unit), line,
              tab[rows, , drop = FALSE],
              voi_subgroup_summary(object, function(r)
                summary.voipred_evpi(r, thresholds = thresholds, per = per, unit = unit),
                "EVPI"),
              is.null(thresholds))
}

# Every summary() of voipred has the same elements, in the same order:
# `header` (one or more lines saying what was computed), `lines` (the findings
# in words), `table` (one row per threshold, or per threshold and model,
# strategy or future sample size), `subgroups` (NULL without subgroups: the
# same `lines` and `table` for the subgroups) and `all_rows` (whether the
# table has every threshold, so that print() shows only the first ones).
voi_summary <- function(cls, header, lines, table, subgroups, all_rows) {
  rownames(table) <- NULL
  structure(list(header = header, lines = lines, table = table, subgroups = subgroups,
                 all_rows = all_rows), class = cls)
}

#' @rdname summary.voipred_voi
#' @export
print.voipred_evsi <- function(x, n = 10, per = getOption("voipred.per", 1),
                               unit = c("tp", "fp_avoided"), ...) {
  check_no_dots(list(...), "print()", "`n`, `per` and `unit`")
  per <- check_per(per)
  unit <- check_unit(unit)
  cat(voi_header("EVSI", x, per, unit), "\n\n", sep = "")
  e <- fp_units(by_threshold(x$estimates, "future_n", x$future_n), c("EVSI", "EVPI"), unit)
  print_rows(scale_cols(e, c("EVSI", "EVPI"), per), n,
             "use summary() or as.data.frame()", per_threshold = TRUE)
  false_zero_note(x)
  voi_subgroup_note(x, "EVSI")
  invisible(x)
}

#' @rdname summary.voipred_voi
#' @export
summary.voipred_evsi <- function(object, thresholds = NULL,
                                 per = getOption("voipred.per", 1), unit = c("tp", "fp_avoided"),
                                 ...) {
  check_no_dots(list(...), "summary()", "`thresholds`, `per` and `unit`")
  per <- check_per(per)
  unit <- check_unit(unit)
  e <- by_threshold(object$estimates, "future_n", object$future_n)
  # EVSI as a share of EVPI (NA where EVPI is 0: nothing to gain)
  e$EVSI_share <- ifelse(is.finite(e$EVPI) & e$EVPI > 1e-12, e$EVSI / e$EVPI, NA_real_)
  # in words: at the threshold with the largest EVPI
  pos <- is.finite(e$EVPI) & e$EVPI > 1e-12
  line <- if (any(pos)) {
    zt <- e$threshold[pos][which.max(e$EVPI[pos])]
    at <- e[near(e$threshold, zt), , drop = FALSE]
    sprintf("EVPI is largest at threshold %s: EVSI is %s of it with %s more patients",
            fmt_zs(e$threshold)[match(TRUE, near(e$threshold, zt))],
            paste(fmt_share(at$EVSI_share), collapse = ", "),
            paste(format(at$future_n, big.mark = ",", trim = TRUE, scientific = FALSE),
                  collapse = ", "))
  } else if (is.null(object$false_zero))
    "EVPI is 0 at every threshold: a future study cannot change the best strategy"
  else "EVPI is 0 at every threshold"
  line <- c(line, false_zero_line(object))
  zs <- unique(e$threshold)[select_rows(unique(e$threshold), thresholds)]
  tab <- e[vapply(e$threshold, function(t) any(near(zs, t)), logical(1)), , drop = FALSE]
  tab <- scale_cols(fp_units(tab, c("EVSI", "EVPI"), unit), c("EVSI", "EVPI"), per)
  voi_summary("summary.voipred_evsi", voi_header("EVSI", object, per, unit), line, tab,
              voi_subgroup_summary(object, function(r)
                summary.voipred_evsi(r, thresholds = thresholds, per = per, unit = unit),
                "EVSI"),
              is.null(thresholds))
}

#' @rdname summary.voipred_voi
#' @export
print.voipred_p_useful <- function(x, n = 10, ...) {
  check_no_dots(list(...), "print()", "`n`", hints = prob_hints)
  cat(voi_header("P(useful)", x), "\n\n", sep = "")
  print_rows(by_threshold(x$estimates, "model", x$models), n,
             "use summary() or as.data.frame()", per_threshold = TRUE)
  invisible(x)
}

#' @rdname summary.voipred_voi
#' @export
summary.voipred_p_useful <- function(object, thresholds = NULL, ...) {
  check_no_dots(list(...), "summary()", "`thresholds`", hints = prob_hints)
  e <- object$estimates
  # in words: for each model, the thresholds where it is probably useful,
  # uncertain, and probably not useful
  bands <- vapply(object$models, function(m) {
    d <- e[e$model == m, ]
    d <- d[order(d$threshold), ]
    p <- d$p_useful
    paste0("  ", m, ": above 0.95 at ", segments_of(d$threshold, p > 0.95),
           "; 0.5 to 0.95 at ", segments_of(d$threshold, p >= 0.5 & p <= 0.95),
           "; below 0.5 at ", segments_of(d$threshold, p < 0.5))
  }, character(1))
  e2 <- by_threshold(e, "model", object$models)
  zs <- unique(e2$threshold)[select_rows(unique(e2$threshold), thresholds)]
  voi_summary("summary.voipred_p_useful", voi_header("P(useful)", object),
              c("Thresholds where the probability that the model is useful is:",
                unname(bands)),
              e2[e2$threshold %in% zs, , drop = FALSE], NULL, is.null(thresholds))
}

#' @rdname summary.voipred_voi
#' @export
print.voipred_p_best <- function(x, n = 10, ...) {
  check_no_dots(list(...), "print()", "`n`", hints = prob_hints)
  cat(voi_header("P(best)", x), "\n\n", sep = "")
  print_rows(by_threshold(x$estimates, "strategy", x$strategies), n,
             "use summary() or as.data.frame()", per_threshold = TRUE)
  invisible(x)
}

#' @rdname summary.voipred_voi
#' @export
summary.voipred_p_best <- function(object, thresholds = NULL, ...) {
  check_no_dots(list(...), "summary()", "`thresholds`", hints = prob_hints)
  w <- wide(object$estimates, "strategy", "p_best", object$strategies)
  pm <- as.matrix(w[, -1, drop = FALSE])
  top <- apply(pm, 1, which.max)
  o <- order(w$threshold)
  # the strategy most likely to be the best at each threshold, with its probability
  tab <- data.frame(threshold = w$threshold, strategy = colnames(pm)[top],
                    p_best = pm[cbind(seq_len(nrow(pm)), top)])[o, , drop = FALSE]
  rows <- select_rows(tab$threshold, thresholds)
  voi_summary("summary.voipred_p_best", voi_header("P(best)", object),
              paste("Most likely best:", segments_text(tab$threshold, tab$strategy)),
              tab[rows, , drop = FALSE], NULL, is.null(thresholds))
}

#' @export
print.summary.voipred_evpi <- function(x, n = 10, ...) print_voi_summary(x, n, ...)

#' @export
print.summary.voipred_evsi <- function(x, n = 10, ...) print_voi_summary(x, n, ...)

#' @export
print.summary.voipred_p_useful <- function(x, n = 10, ...) print_voi_summary(x, n, ...)

#' @export
print.summary.voipred_p_best <- function(x, n = 10, ...) print_voi_summary(x, n, ...)

#' @rdname summary.voipred_voi
#' @export
as.data.frame.voipred_evpi <- function(x, row.names = NULL, optional = FALSE,
                                       per = getOption("voipred.per", 1),
                                       unit = c("tp", "fp_avoided"),
                                       what = c("EVPI", "ENB", "p_useful", "p_best"), ...) {
  check_no_dots(list(...), "as.data.frame()", "`per`, `unit` and `what`",
                allow = "stringsAsFactors")
  unit <- check_unit(unit)
  per <- check_per(per)
  if (!is.character(what) || !length(what) || !all(what %in% c("EVPI", "ENB", "p_useful", "p_best")))
    stop("`what` must be \"EVPI\" (default), \"ENB\" (the expected net benefit of each ",
         "strategy), \"p_useful\" or \"p_best\".", call. = FALSE)
  what <- what[1]
  one <- switch(what,
    EVPI = function(r) {
      e <- r$estimates
      if (unit == "fp_avoided") e$EVPI_FP_avoided <- fp_units(e, "EVPI", "fp_avoided")$EVPI
      add_per_cols(e, c("ENB_current", "ENB_perfect", "EVPI", "EVPI_FP_avoided"), per)
    },
    ENB = function(r) add_per_cols(r$ENB, "ENB", per),
    function(r) r[[what]]$estimates)
  with_subgroups(x, one)
}

# as.data.frame() of EVPI or EVSI: with subgroups, the whole sample ("All")
# and each subgroup, with the columns `subgroup` and `n` (its number of
# patients) after the threshold, as in as.data.frame() of nb_val().
with_subgroups <- function(x, one) {
  if (is.null(x$subgroups)) return(one(x))
  parts <- c(list(All = x), x$subgroups$results)
  e <- do.call(rbind, lapply(names(parts), function(nm) {
    d <- one(parts[[nm]])
    cbind(d[, 1, drop = FALSE], subgroup = nm, n = voi_n(parts[[nm]]),
          d[, -1, drop = FALSE])
  }))
  e$subgroup <- factor(e$subgroup, levels = names(parts))
  rownames(e) <- NULL
  e
}

#' @rdname summary.voipred_voi
#' @export
as.data.frame.voipred_evsi <- function(x, row.names = NULL, optional = FALSE,
                                       per = getOption("voipred.per", 1),
                                       unit = c("tp", "fp_avoided"), ...) {
  check_no_dots(list(...), "as.data.frame()", "`per` and `unit`",
                allow = "stringsAsFactors")
  unit <- check_unit(unit)
  per <- check_per(per)
  one <- function(r) {
    e <- r$estimates
    if (unit == "fp_avoided") {
      f <- fp_units(e, c("EVSI", "EVPI"), "fp_avoided")
      e$EVSI_FP_avoided <- f$EVSI
      e$EVPI_FP_avoided <- f$EVPI
    }
    add_per_cols(e, c("EVSI", "EVPI", "EVSI_FP_avoided", "EVPI_FP_avoided"), per)
  }
  with_subgroups(x, one)
}

#' @rdname summary.voipred_voi
#' @export
as.data.frame.voipred_p_useful <- function(x, row.names = NULL, optional = FALSE, ...) {
  check_no_dots(list(...), "as.data.frame()", NULL,
                allow = "stringsAsFactors", hints = prob_hints)
  x$estimates
}

#' @rdname summary.voipred_voi
#' @export
as.data.frame.voipred_p_best <- function(x, row.names = NULL, optional = FALSE, ...) {
  check_no_dots(list(...), "as.data.frame()", NULL,
                allow = "stringsAsFactors", hints = prob_hints)
  x$estimates
}

# The number of patients of a value-of-information result (the sum of the
# case weights, when there are any), as in as.data.frame() of nb_val().
voi_n <- function(r) if (!is.null(r$n)) r$n else r$outcome$n

# What to say when `per` or `unit` is given to a method of P(useful) or P(best).
prob_hints <- c(per = "P(useful) and P(best) are probabilities: they have no scale (`per`).",
                unit = "P(useful) and P(best) are probabilities: they have no unit.")

# ---- internal ----------------------------------------------------------------

# The scale of the net benefit, EVPI and EVSI in print(), summary(), plot()
# and as.data.frame(): `per` patients (1: per patient). The default is the
# option voipred.per, or 1.
check_per <- function(per) {
  if (!is.numeric(per) || length(per) != 1 || is.na(per) || !is.finite(per) || per <= 0)
    stop("`per` must be a single positive number, e.g. 100000 for the net benefit ",
         "per 100,000 patients.", call. = FALSE)
  as.numeric(per)
}

nb_cols <- c("NB_model", "NB_model_lower", "NB_model_upper", "NB_all", "NB_all_lower",
             "NB_all_upper", "NB_none", "delta_NB", "delta_NB_lower", "delta_NB_upper",
             "net_FP_avoided", "net_FP_avoided_lower", "net_FP_avoided_upper")

per_text <- function(per)
  if (per == 1) "per patient" else
    paste0("per ", format(per, big.mark = ",", scientific = FALSE, trim = TRUE), " patients")

# The unit of EVPI and EVSI in labels.
unit_text <- function(unit)
  if (identical(unit, "fp_avoided")) "net false positives avoided" else "net true positives"

check_unit <- function(unit) {
  if (identical(unit, c("tp", "fp_avoided"))) return("tp")
  if (!is.character(unit) || length(unit) != 1 || !unit %in% c("tp", "fp_avoided"))
    stop("`unit` must be \"tp\" (net true positives, the default) or \"fp_avoided\" (net false ",
         "positives avoided).", call. = FALSE)
  unit
}

# EVPI and EVSI in net false positives avoided (unit = "fp_avoided"): divided by the
# threshold odds t / (1 - t), as the gain over treat all is converted into net
# false positives avoided; NA at t = 0.
fp_units <- function(d, cols, unit) {
  if (unit != "fp_avoided") return(d)
  odds <- d$threshold / (1 - d$threshold)
  for (k in intersect(cols, names(d))) d[[k]] <- ifelse(odds > 0, d[[k]] / odds, NA_real_)
  d
}

# A header line, with the scale when it is not per patient.
with_per <- function(header, per) if (per == 1) header else paste0(header, ", ", per_text(per))

# The columns `cols` of d multiplied by per (for printing).
scale_cols <- function(d, cols, per) {
  if (per != 1) for (k in intersect(cols, names(d))) d[[k]] <- d[[k]] * per
  d
}

# d with the columns `cols` multiplied by per added after them, named
# <col>_per_<per> (for as.data.frame()); unchanged for per = 1.
add_per_cols <- function(d, cols, per) {
  if (per == 1) return(d)
  tag <- format(per, scientific = FALSE, trim = TRUE)
  for (k in intersect(cols, names(d))) d[[paste0(k, "_per_", tag)]] <- d[[k]] * per
  d
}

# The first line of print() and summary() of nb_val().
nb_header <- function(x) {
  o <- x$outcome
  paste0("Net benefit of ", paste(x$models, collapse = ", "), ": ",
         outcome_text(o, x$weights), prevalence_text(o, !is.null(x$weights)),
         if (o$type != "binary") paste0(", censoring ", censoring_text(x)),
         ", prior ", prior_text(x$prior),
         if (!is.null(x$interval))
           paste0("; ", format(100 * x$interval$level, trim = TRUE), "% credible intervals ",
                  "from ", x$interval$n_sim, " ", x$interval$draws, " draws"))
}

outcome_text <- function(o, weights = NULL) {
  w <- if (!is.null(weights)) " (case weights)" else ""
  switch(o$type,
    binary = paste0("binary", if (!is.null(o$event_level)) paste0(" (event = \"", o$event_level, "\")"),
                    ", n = ", o$n, w),
    survival = paste0("survival, horizon ", format(o$horizon), ", n = ", o$n, w),
    competing = paste0("competing risks (cause ", o$cause, "), horizon ",
                       format(o$horizon), ", n = ", o$n, w))
}

# The events and the prevalence (binary), or the risk by the horizon, as in
# every header: ", 35 events (7.0%)".
prevalence_text <- function(o, weighted = FALSE) {
  if (is.null(o$prevalence)) return("")
  if (!is.null(o$known_prevalence)) {
    # a case-control study: the events of the sample, and the prevalence that
    # the net benefit uses
    k <- o$known_prevalence
    sprintf(", %s events (%s of the sample), %s", fmt_count(o$events), fmt_pct(o$events / o$n),
            if (is.null(k$cases)) paste("known prevalence", fmt_prev(k$population))
            else paste0("prevalence ", fmt_prev(k$value), " (from the known ",
                        fmt_prev(k$population), " of the population)"))
  } else if (o$type == "binary") {
    if (!weighted && !is.null(o$events))
      sprintf(", %s events (%s)", fmt_count(o$events), fmt_pct(o$prevalence))
    else sprintf(", weighted prevalence %s", fmt_pct(o$prevalence))
  } else sprintf(", risk by horizon %s", fmt_pct(o$prevalence))
}

censoring_text <- function(x) {
  if (!identical(x$outcome$censoring, "cipcw")) return("KM")
  m <- x$cipcw$control$model
  if (is.null(m)) "cIPCW (given weights)" else paste0("cIPCW (", class(m)[1], ")")
}

# The first line of print() and summary() of the value-of-information results.
voi_header <- function(what, x, per = 1, unit = "tp") {
  evsi <- what == "EVSI"
  # the strategies compared: the models, Treat All and Treat None (P(useful)
  # is about the models only)
  first <- paste0(what, ": ",
                  paste(c(x$models, if (what != "P(useful)") c("Treat All", "Treat None")),
                        collapse = ", "),
                  "; ",
                  outcome_text(x$outcome, if (isTRUE(x$case_weights)) TRUE),
                  prevalence_text(x$outcome, isTRUE(x$case_weights)),
                  if (!is.null(x$censoring)) paste0(", censoring ", x$censoring),
                  if (!evsi) paste0(", prior ", prior_text(x$prior)), ", ",
                  x$n_sim, if (x$draws == "posterior") " posterior draws" else
                    " Bayesian bootstrap draws")
  first <- with_per(first, per)
  if (unit == "fp_avoided") first <- paste0(first, ", in net false positives avoided")
  if (!evsi) return(first)
  # EVSI: the information before the future study (the same as for EVPI) and
  # what is known after it, each with its prior
  n <- x$outcome$n
  sizes <- format(x$future_n, big.mark = ",", scientific = FALSE, trim = TRUE)
  sizes <- if (length(sizes) == 1) sizes
           else paste(paste(sizes[-length(sizes)], collapse = ", "), "or", sizes[length(sizes)])
  if (x$draws == "posterior") {
    before <- paste0("prior ", prior_text(x$prior), ", updated with the validation data (n = ",
                     n, ")")
    after <- paste0("drawn from that distribution; then the prior is updated with the ",
                    "validation data and the future study together")
    # a known prevalence: the future study is a case-control study too
    if (!is.null(x$outcome$known_prevalence)) {
      before <- paste0(before, "; the prevalence is known")
      sizes <- paste0(sizes, " more patients (", fmt_pct(x$outcome$events / n),
                      " with the event, as in the validation data)")
    }
  } else {
    before <- paste0("the validation data (n = ", n, "), Bayesian bootstrap (prior ",
                     prior_text(x$prior), ": the data only)")
    after <- paste0("resampled from each draw; then the validation data and the future ",
                    "study together")
  }
  paste0(first, "\n",
         "Before the future study (as for EVPI): ", before, "\n",
         "Future study: ", sizes, if (is.null(x$outcome$known_prevalence)) " more patients",
         ", ", after)
}

print_voi_summary <- function(x, n = 10, ...) {
  check_no_dots(list(...), "print()", "`n`")
  cat(x$header, "\n", sep = "")
  if (length(x$lines)) cat(x$lines, sep = "\n")
  cat("\n")
  print_rows(x$table, if (x$all_rows) n else Inf, "summary(x, thresholds = ) to choose",
             per_threshold = TRUE)
  if (!is.null(x$subgroups)) {
    cat("\n", paste(x$subgroups$lines, collapse = "\n"), "\n\n", sep = "")
    print_rows(x$subgroups$table, if (x$all_rows) n else Inf,
               "summary(x, thresholds = ) to choose", per_threshold = TRUE)
  }
  invisible(x)
}

# The part of summary() of EVPI or EVSI about the subgroups: a line for each
# subgroup and one table, with a `subgroup` column (NULL without subgroups).
voi_subgroup_summary <- function(object, summarise, what) {
  sg <- object$subgroups
  if (is.null(sg)) return(NULL)
  sums <- lapply(sg$results, summarise)
  lines <- c(paste0(what, " within each subgroup (", sg$variable, "), each from its own ",
                    "data and draws:"),
             paste0("  ", names(sums), ": ", vapply(sums, function(s) paste(s$lines, collapse = ". "), "")))
  tab <- do.call(rbind, lapply(names(sums), function(nm) {
    t <- sums[[nm]]$table
    cbind(t[, 1, drop = FALSE], subgroup = nm, t[, -1, drop = FALSE])
  }))
  tab <- tab[order(tab$threshold, match(tab$subgroup, names(sums))), , drop = FALSE]
  rownames(tab) <- NULL
  list(lines = lines, table = tab)
}

# The subgroups line of print() of EVPI and EVSI.
voi_subgroup_note <- function(x, what) {
  if (!is.null(x$subgroups))
    cat("# Subgroups (", x$subgroups$variable, "): ",
        paste(names(x$subgroups$results), collapse = ", "), "; summary() shows ", what,
        " in each, as.data.frame() has them, and each subgroup's result is in ",
        "$subgroups$results\n", sep = "")
}

# Print the first n rows of a table (per_threshold: the rows of the first n
# thresholds), and how many more there are. Probabilities (Se, Sp, p_useful,
# p_best, P(best)) with 3 decimals; other numbers with 4 significant digits
# for the largest value of their column, never in scientific notation;
# thresholds with a common number of decimals.
print_rows <- function(tab, n, hint, per_threshold = FALSE) {
  rownames(tab) <- NULL
  if (per_threshold) {
    zs <- unique(tab$threshold)
    m <- length(zs)
    shown <- if (is.finite(n) && m > n) tab[tab$threshold %in% zs[seq_len(n)], , drop = FALSE]
             else tab
    left <- m - length(unique(shown$threshold))
    unit <- if (left == 1) "threshold" else "thresholds"
  } else {
    m <- nrow(tab)
    shown <- if (is.finite(n) && m > n) tab[seq_len(n), , drop = FALSE] else tab
    left <- m - nrow(shown)
    unit <- if (left == 1) "row" else "rows"
  }
  probs <- c("Se", "Sp", "p_useful", "p_best", "P(best)")
  for (k in names(shown)) {
    v <- shown[[k]]
    if (!is.numeric(v)) next
    shown[[k]] <- if (k == "threshold") fmt_zs(v)
                  else if (k == "future_n") format(v, big.mark = ",", trim = TRUE, scientific = FALSE)
                  else if (k == "EVSI_share") fmt_share(v)
                  else if (k %in% probs) fmt_values(v, 3, TRUE)
                  else fmt_values(v, 4)
  }
  print(shown, row.names = FALSE, right = TRUE)
  if (left > 0) cat("# ", left, " more ", unit, "; ", hint, "\n", sep = "")
}

# A long table sorted by threshold, then by `key` in the order `keys` (the
# models, strategies or future sample sizes), so that they are side by side.
by_threshold <- function(e, key, keys) {
  out <- e[order(e$threshold, match(e[[key]], keys)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# A long table (threshold, key, value) as one row per threshold and one column
# per key.
wide <- function(e, key, value, keys) {
  z <- unique(e$threshold)
  out <- data.frame(threshold = z)
  for (k in keys) out[[k]] <- e[[value]][e[[key]] == k][match(z, e$threshold[e[[key]] == k])]
  out
}

# Rows of the thresholds asked for (all if NULL).
select_rows <- function(z, thresholds) {
  if (is.null(thresholds)) return(seq_along(z))
  if (!is.numeric(thresholds) || !length(thresholds) || anyNA(thresholds))
    stop("`thresholds` must be one or more of the thresholds of the result.",
         call. = FALSE)
  rows <- vapply(thresholds, function(t) {
    i <- which(near(z, t))
    if (!length(i))
      stop("Threshold ", format(t), " is not among the thresholds of the result.",
           call. = FALSE)
    i[1]
  }, integer(1))
  rows
}

# Best strategy at each threshold of a result of nb_val(): the model with the
# largest delta_NB if it is positive, otherwise treat all if its net benefit is
# positive, otherwise treat none (NA where a net benefit is NA).
best_strategy <- function(x) {
  z <- nb_thresholds(x)
  d <- matrix(x$estimates$delta_NB, nrow = length(z))     # threshold x model
  all <- nb_all(x)
  vapply(seq_along(z), function(j) {
    dj <- d[j, ]
    if (anyNA(dj)) return(NA_character_)
    if (max(dj) > 1e-12) x$models[which.max(dj)]
    else if (all[j] > 1e-12) "Treat All" else "Treat None"
  }, character(1))
}

# Posterior mean sensitivity and specificity at each threshold (binary).
# KM (dcurves): sensitivity and specificity implied by the Kaplan-Meier net
# benefit, the share treated q and the risk by the horizon F:
# with F+ the risk among the treated, NB = q F+ - q (1 - F+) z/(1-z), so
# q F+ = (NB + q z/(1-z)) / (1 + z/(1-z)); Se = q F+ / F and
# Sp = 1 - q (1 - F+) / (1 - F). Then F Se - (1 - F)(1 - Sp) z/(1-z) = NB.
sens_spec_km <- function(x) {
  e <- x$estimates
  F <- x$outcome$prevalence
  w <- if (is.null(x$weights)) rep(1, nrow(x$risk)) else x$weights
  m <- match(e$model, x$models)
  q <- vapply(seq_len(nrow(e)), function(i)
    sum(w * treated_at(x$risk[, m[i]], e$threshold[i])) / sum(w),
    numeric(1))                                            # share treated
  odds <- e$threshold / (1 - e$threshold)
  qf <- (e$NB_model + q * odds) / (1 + odds)              # q F+
  se <- if (F > 0) qf / F else rep(NA_real_, length(q))
  sp <- if (F < 1) 1 - (q - qf) / (1 - F) else rep(NA_real_, length(q))
  clamp <- function(v) ifelse(is.finite(v), pmin(pmax(v, 0), 1), NA)
  list(Se = clamp(se), Sp = clamp(sp))
}

# cIPCW: the estimator's own Se and Sp, IPCW-weighted proportions (the net
# benefit is prevalence * Se - (1 - prevalence) * (1 - Sp) * z/(1-z)).
sens_spec_cipcw <- function(x) {
  v <- voi_info(x)
  r <- lapply(seq_along(x$models), function(m)
    nb_core_cipcw(v$time, v$status, v$k, v$risk[, m], v$thresholds, v$horizon,
                  v$weight_event, v$weight_horizon, v$weights))
  list(Se = unlist(lapply(r, function(a) a$Se)), Sp = unlist(lapply(r, function(a) a$Sp)))
}

sens_spec <- function(x) {
  cn <- x$counts
  # the prior at each threshold (nb_informative() changes with it)
  p <- x$prior_shapes[match(cn$threshold, x$prior_shapes$threshold), ]
  se <- (p$se_a + cn$TP) / (p$se_a + p$se_b + cn$TP + cn$FN)
  sp <- (p$sp_a + cn$TN) / (p$sp_a + p$sp_b + cn$TN + cn$FP)
  list(Se = ifelse(is.finite(se), se, NA), Sp = ifelse(is.finite(sp), sp, NA))
}

# "a 0.01-0.26, b 0.27-0.30": runs of the same value over sorted thresholds.
segments_text <- function(z, value) {
  zl <- fmt_zs(z)
  r <- rle(ifelse(is.na(value), "NA", value))
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  paste(vapply(seq_along(r$values), function(i)
    paste(r$values[i], range_text(zl[starts[i]], zl[ends[i]])), ""), collapse = ", ")
}

# The thresholds (sorted) where `flag` is TRUE, as ranges: "0.02-0.10, 0.15".
segments_of <- function(z, flag, none = "none") {
  flag[is.na(flag)] <- FALSE
  if (!any(flag)) return(none)
  zl <- fmt_zs(z)
  r <- rle(flag)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  keep <- which(r$values)
  paste(vapply(keep, function(i) range_text(zl[starts[i]], zl[ends[i]]), ""), collapse = ", ")
}

range_text <- function(a, b) if (a == b) a else paste0(a, "-", b)

# Thresholds written with the same number of decimals ("0.30", not "0.3").
fmt_zs <- function(z) format(signif(z, 4), trim = TRUE, scientific = FALSE)

# One number of decimals per column: `digits` significant digits for its
# largest value (`fixed`: `digits` decimals).
fmt_values <- function(v, digits, fixed = FALSE) {
  if (length(v) && all(!is.na(v) & v == 0)) return(rep("0", length(v)))
  dec <- digits
  if (!fixed) {
    m <- suppressWarnings(max(abs(v[is.finite(v)])))
    dec <- if (!is.finite(m) || m == 0) digits else
      min(10, max(0, digits - floor(log10(m)) - 1))
  }
  out <- formatC(v, format = "f", digits = dec)
  out[is.na(v)] <- "NA"
  out[is.infinite(v)] <- ifelse(v[is.infinite(v)] > 0, "Inf", "-Inf")
  trimws(out)
}

fmt_num <- function(v) format(signif(v, 4), trim = TRUE, scientific = FALSE, big.mark = ",")
fmt_pct <- function(p) paste0(format(round(100 * p, 1), nsmall = 1, trim = TRUE), "%")
# A known prevalence as given: "7%", "0.35%".
fmt_prev <- function(p) paste0(format(signif(100 * p, 3), trim = TRUE, scientific = FALSE), "%")
fmt_count <- function(k) format(round(k), trim = TRUE)
# EVSI as a share of EVPI: "18%" ("-" where EVPI is 0).
fmt_share <- function(v) ifelse(is.finite(v), paste0(round(100 * v), "%"), "-")
