#' Plot the expected value of perfect information
#'
#' The plot of results of [evpi()]: EVPI (or relative EVPI) against the
#' threshold, for one or more results, e.g. for different validation samples
#' or sets of models; or, for one result, P(useful) or P(best) from the same
#' draws (as [plot.voipred_p_useful()] and [plot.voipred_p_best()] draw
#' them). To draw EVPI under the decision curve, use
#' `plot(<nb_val result>, evpi = )` ([plot.voipred_nb()]).
#'
#' @param x A result of [evpi()].
#' @param ... More results of [evpi()] to draw on the same plot. A result given
#'   here with a name is labelled with its name.
#' @param type `"evpi"` (default), `"relative"` (relative EVPI, with a dashed
#'   line at 1; it is not drawn where it is not defined or infinite, but the
#'   threshold axis covers every threshold of the result, as in the plot of
#'   EVPI, so the two plots can be compared), `"p_useful"` (P(useful) of each
#'   model) or `"p_best"` (P(best) of each strategy); the last two for one
#'   result.
#' @param labels Optional names of the curves, one per result, in order
#'   (`type = "p_useful"` and `"p_best"`: one per model).
#'   Default: `"EVPI"` for one result, the argument names (or `"EVPI 1"`,
#'   `"EVPI 2"`, ...) for several.
#' @param colors Optional colours of the curves, instead of the defaults:
#'   named by curve label, or unnamed, one per curve in order (with
#'   `type = "p_useful"` or `"p_best"`, as in [plot.voipred_p_useful()] and
#'   [plot.voipred_p_best()]).
#' @param unit The unit of EVPI and EVSI: `"tp"` (default), net true
#'   positives, the unit of net benefit; or `"fp_avoided"`, net false positives
#'   avoided, i.e. divided by the threshold odds \eqn{t/(1-t)} (as the gain of a
#'   model over treat all is converted into net false positives avoided; not
#'   defined at a threshold of 0). The header (and the y axis) says so;
#'   For the plot of EVPI (`type = "evpi"`) and of EVSI.
#' @param per Scale of EVPI (`type = "evpi"`): the number of patients it is
#'   expressed per. Default 1 (per patient); e.g. `per = 100000`, and the y
#'   axis says "(per 100,000 patients)". Relative EVPI, P(useful) and P(best)
#'   have no unit. The default can be set with `options(voipred.per = )`.
#' @param smooth `FALSE` (default): the curves as estimated. `TRUE`: curves
#'   smoothed over the thresholds with LOESS (span 0.25), as recommended by
#'   Vickers et al. to smooth out statistical noise; or a number between 0 and
#'   1, the LOESS span. Each curve stays within the range of its values (EVPI
#'   non-negative, probabilities within 0 and 1); treat all and treat none are
#'   not smoothed. The jagged curves can also be informative, so the default is
#'   not to smooth.
#' @param subgroups For a result of [evpi()] of a result of [nb_val()] with
#'   `subgroup`: `TRUE` draws the EVPI (or relative EVPI) of the whole sample
#'   (`"All"`) and of each subgroup together; or the names of the ones to
#'   draw, among `"All"` and the subgroups, e.g. `c("All", "female")`. Default
#'   `FALSE`: the whole sample. The same argument as in [plot.voipred_evsi()].
#' @param interactive `TRUE` for an interactive plot. It needs the plotly
#'   package, which is optional: `install.packages("plotly")`. Default `FALSE`.
#' @return A ggplot object, which can be changed with the usual ggplot2 code
#'   (see [plot.voipred_nb()]), or a plotly widget with `interactive = TRUE`.
#' @seealso [evpi()], [plot.voipred_nb()]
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
#' set.seed(1)
#' e <- evpi(res, n_sim = 500)
#' plot(e)
#' plot(e, type = "relative")
#' plot(e, type = "p_useful")
#' plot(e, type = "p_best")
#' @export
plot.voipred_evpi <- function(x, ..., type = c("evpi", "relative", "p_useful", "p_best"),
                              labels = NULL, colors = NULL,
                              per = getOption("voipred.per", 1), unit = c("tp", "fp_avoided"),
                              subgroups = FALSE, smooth = FALSE, interactive = FALSE) {
  span <- check_smooth(smooth)
  type <- match.arg(type)
  check_interactive(interactive)
  per <- check_per(per)
  unit <- check_unit(unit)
  groups <- subgroup_choice(subgroups, x, "evpi()")
  if (!is.null(groups)) {
    # EVPI (or relative EVPI) of the whole sample ("All") and of the subgroups
    if (length(list(...)) || !is.null(labels))
      stop("With `subgroups`, give one result of evpi(), without `labels`.",
           call. = FALSE)
    if (type %in% c("p_useful", "p_best"))
      stop("`subgroups` is for type = \"evpi\" or \"relative\". For a subgroup's ",
           type, ", plot its result: plot(e$subgroups$results[[\"<subgroup>\"]], type = \"",
           type, "\").", call. = FALSE)
    parts <- unname(c(list(All = x), x$subgroups$results)[groups])
    return(do.call(plot.voipred_evpi,
                   c(parts, list(type = type, labels = groups,
                                 colors = colors, per = per, unit = unit,
                                 smooth = smooth, interactive = interactive))))
  }
  if (type %in% c("p_useful", "p_best")) {
    # P(useful) or P(best) from the draws of evpi()
    if (length(list(...)))
      stop("plot(type = \"", type, "\") draws one result of evpi().", call. = FALSE)
    obj <- x[[type]]
    if (is.null(obj))
      stop("This result of evpi() has no ", type, ": it was made by an older version of ",
           "voipred; run evpi() again.", call. = FALSE)
    return(plot(obj, labels = labels, colors = colors, smooth = smooth,
                interactive = interactive))
  }
  res <- collect_results(x, list(...), labels, "voipred_evpi", "evpi()", "plot()",
                         "`type`, `labels`, `colors`, `per`, `unit`, `subgroups`, `smooth` and `interactive`",
                         "EVPI")
  col <- if (type == "evpi") "EVPI" else "rEVPI"
  d <- do.call(rbind, Map(function(r, l) {
                            e <- if (type == "evpi") fp_units(r$estimates, "EVPI", unit)
                                 else r$estimates
                            curve_data(e$threshold, l, e[[col]])
                          },
                          res, names(res)))
  d$label <- factor(d$label, levels = names(res))
  # the x axis covers every threshold of the results, also where the relative
  # EVPI is not defined (and so not drawn), as in the plot of EVPI
  sp <- new_spec(d, stats::setNames(series_colors(length(res)), names(res)),
                 "Threshold probability",
                 if (type == "evpi") "EVPI" else "Relative EVPI",
                 hline = if (type == "relative") 1, fmt = if (type == "evpi") ".5f" else ".3f",
                 xlim = range(d$x))
  # EVPI per `per` patients; relative EVPI has no unit
  if (type == "evpi")
    sp <- scale_spec(sp, per, "EVPI", units = unit_text(unit))
  render_plot(recolor(list(smooth_spec(sp, span)), colors, names(res), "result"), interactive)
}

# `subgroups` of the plots of EVPI and EVSI: FALSE (the whole sample; NULL is
# returned), TRUE (the whole sample, "All", and every subgroup) or the names
# of the ones to draw, among "All" and the subgroups.
subgroup_choice <- function(subgroups, x, made_by) {
  if (is.null(subgroups) || identical(subgroups, FALSE)) return(NULL)
  lev <- c("All", names(x$subgroups$results))
  if (is.null(x$subgroups))
    stop("`subgroups` needs a result of ", made_by, " for a result of nb_val() with ",
         "`subgroup`.", call. = FALSE)
  if (identical(subgroups, TRUE)) return(lev)
  if (!is.character(subgroups) || !length(subgroups) || anyNA(subgroups) ||
      !all(subgroups %in% lev) || anyDuplicated(subgroups))
    stop("`subgroups` must be TRUE (the whole sample and every subgroup), FALSE, or ",
         "one or more of ", paste0("\"", lev, "\"", collapse = ", "), ".", call. = FALSE)
  subgroups
}

#' Plot the expected value of sample information
#'
#' The plot of a result of [evsi()]: EVSI against the future sample size, one
#' curve per threshold, starting at 0 for no new data, with that threshold's
#' EVPI as a dashed line (the limit as the future sample grows), as in
#' Sadatsafavi et al. (2025). To draw EVSI under the decision curve, use
#' `plot(<nb_val result>, evsi = )` ([plot.voipred_nb()]).
#'
#' @param x A result of [evsi()].
#' @param ... Not used: the plot draws one result of [evsi()] (its curves are
#'   the thresholds), and an unknown argument is an error.
#' @param thresholds The thresholds to draw, among those of `x`. Default: the
#'   thresholds where EVPI is above 0 (where it is 0, EVSI is 0 too, a flat
#'   line; a message names the thresholds left out), all of them if there are
#'   at most 5, otherwise the 4 with the largest EVPI; with several groups
#'   (`subgroups`), the one with the largest EVPI.
#' @param labels Optional names of the curves, one per curve, in order.
#'   Default: `"Threshold 10%"`, and with `subgroups`,
#'   `"<subgroup>, Threshold 10%"`.
#' @param colors Optional colours of the curves, instead
#'   of the defaults: named by curve label (e.g. `"Threshold 10%"`), or
#'   unnamed, one per curve in order. The default colours are not those of the
#'   models, Treat All and Treat None, so that a threshold is not mistaken for
#'   a strategy.
#' @param smooth As in [plot.voipred_evpi()]: `TRUE` or a LOESS span smooths
#'   each curve over the future sample sizes (curves with fewer than 6 sizes
#'   are left as they are). Default `FALSE`.
#' @param unit The unit of EVPI and EVSI: `"tp"` (default), net true
#'   positives, the unit of net benefit; or `"fp_avoided"`, net false positives
#'   avoided, i.e. divided by the threshold odds \eqn{t/(1-t)} (as the gain of a
#'   model over treat all is converted into net false positives avoided; not
#'   defined at a threshold of 0). The header (and the y axis) says so;
#'   For the plot of EVPI (`type = "evpi"`) and of EVSI.
#' @param per Scale of EVSI and EVPI: the number of patients they are
#'   expressed per. Default 1 (per patient); e.g. `per = 100000`, and the y
#'   axis says "(per 100,000 patients)". The default can be set with
#'   `options(voipred.per = )`.
#' @param subgroups For a result of [evsi()] of a result of [nb_val()] with
#'   `subgroup`, as in [plot.voipred_evpi()]: the name of a subgroup, to draw
#'   its EVSI (a future study of patients of that subgroup); several names
#'   among `"All"` (the whole sample) and the subgroups; or `TRUE`, all of
#'   them, at one threshold unless `thresholds` is given. Default `FALSE`: the
#'   whole sample. (This argument was called `subgroup`: the old name still
#'   works, with a message.)
#' @param interactive `TRUE` for an interactive plot. It needs the plotly
#'   package, which is optional: `install.packages("plotly")`. Default `FALSE`.
#' @return A ggplot object, which can be changed with the usual ggplot2 code
#'   (see [plot.voipred_nb()]), or a plotly widget with `interactive = TRUE`.
#' @seealso [evsi()], [plot.voipred_nb()]
#' @examples
#' df_dev_binary <- gusto[1:5000, ]
#' df_val_binary <- gusto[5001:5500, ]
#' fit <- glm(day30 ~ age + Killip + sysbp + pulse,
#'            family = binomial, data = df_dev_binary)
#' df_val_binary$p <- predict(fit, newdata = df_val_binary, type = "response")
#' res <- nb_val(data = df_val_binary,
#'               predicted_risk = df_val_binary$p,
#'               outcome = "day30",
#'               thresholds = c(0.02, 0.05, 0.1))
#' set.seed(1)
#' o <- evsi(res, future_n = c(250, 500, 1000, 2000), n_sim = 500)
#' plot(o)
#' plot(o, thresholds = 0.05)
#' @export
plot.voipred_evsi <- function(x, ..., thresholds = NULL, labels = NULL, colors = NULL,
                              per = getOption("voipred.per", 1), unit = c("tp", "fp_avoided"),
                              subgroups = FALSE, smooth = FALSE, interactive = FALSE) {
  span <- check_smooth(smooth)
  check_interactive(interactive)
  per <- check_per(per)
  unit <- check_unit(unit)
  dots <- list(...)
  if ("subgroup" %in% names(dots)) {
    # the name this argument had before
    message("`subgroup` is now `subgroups`, as in the plot of EVPI: use subgroups = \"",
            dots$subgroup, "\".")
    if (identical(subgroups, FALSE)) subgroups <- dots$subgroup
    dots$subgroup <- NULL
  }
  if (length(dots) && all(vapply(dots, inherits, logical(1), "voipred_evsi")))
    stop("plot() draws one result of evsi() (its curves are the thresholds). To compare ",
         "results, plot each of them, or use as.data.frame().", call. = FALSE)
  check_no_dots(dots, "plot()", paste("`thresholds`, `labels`, `colors`, `per`, `unit`,",
                                      "`subgroups`, `smooth` and `interactive`"))
  groups <- subgroup_choice(subgroups, x, "evsi()")
  # the results to draw: the whole sample, or the chosen ones among it ("All")
  # and the subgroups (a future study of patients of that subgroup)
  parts <- if (is.null(groups)) list(x) else c(list(All = x), x$subgroups$results)[groups]
  # the thresholds: those asked for; otherwise those where EVPI is above 0
  # (elsewhere EVSI is 0, a flat line), at most 4 (one with several groups)
  zs <- pick_thresholds(if (length(parts) == 1) parts[[1]] else x, thresholds,
                        n_default = if (length(parts) > 1) 1 else 4,
                        max_all = if (length(parts) > 1) 1 else 5)
  curves <- refs <- list()
  lev <- character()
  ns <- sort(unique(x$estimates$future_n))
  for (g in seq_along(parts)) {
    o <- fp_units(parts[[g]]$estimates, c("EVSI", "EVPI"), unit)
    for (z in zs) {
      l <- paste0(if (!is.null(groups)) paste0(groups[g], ", "), "Threshold ",
                  format(100 * z, trim = TRUE), "%")
      e <- o[near(o$threshold, z), ]
      e <- e[order(e$future_n), ]
      lev <- c(lev, l)
      curves[[length(curves) + 1]] <- curve_data(c(0, e$future_n), l, c(0, e$EVSI))
      refs[[length(refs) + 1]] <- curve_data(c(0, max(ns)), l, rep(e$EVPI[1], 2))
    }
  }
  if (!is.null(labels)) {
    if (!is.character(labels) || length(labels) != length(lev) || anyNA(labels))
      labels_error(length(lev), "curve")
    if (anyDuplicated(labels))
      stop("Two curves have the same label (\"", labels[anyDuplicated(labels)], "\"); give ",
           "each a different one with `labels`.", call. = FALSE)
    for (i in seq_along(lev)) curves[[i]]$label <- refs[[i]]$label <- labels[i]
    lev <- labels
  }
  d <- do.call(rbind, curves)
  ref <- do.call(rbind, refs)
  d$label <- factor(d$label, levels = lev)
  ref$label <- factor(ref$label, levels = lev)
  sp <- new_spec(d, stats::setNames(series_colors(length(lev)), lev),
                 "Future sample size", "EVSI", ref = ref, percent = FALSE, fmt = ".5f")
  sp <- scale_spec(smooth_spec(sp, span), per, "EVSI", units = unit_text(unit))
  sp$line_legend <- c("EVSI", "EVPI")                 # solid and dashed
  render_plot(recolor(list(sp), colors, lev, "curve"), interactive)
}

#' Plot the probability that a model is useful
#'
#' The plot of P(useful), `e$p_useful` for a result `e` of [evpi()] (also
#' drawn by `plot(e, type = "p_useful")`): P(useful) against the threshold, one
#' curve per model, in the colours of [plot.voipred_nb()].
#'
#' @param x The P(useful) of a result of [evpi()], `e$p_useful`.
#' @param ... More P(useful) results to draw on the same plot, e.g. from other
#'   validation samples (`plot(e1$p_useful, e2$p_useful)`). A result with one
#'   model given here with a name is labelled with its name.
#' @param labels Optional names of the curves, one per model, in order.
#'   Default: the models' labels (or the argument names).
#' @param colors Optional colours of the curves, instead of the defaults:
#'   named by label, e.g. `c(Full = "darkred")`, or unnamed, one per curve in
#'   order.
#' @param smooth `FALSE` (default): the curves as estimated. `TRUE`: curves
#'   smoothed over the thresholds with LOESS (span 0.25), as recommended by
#'   Vickers et al. to smooth out statistical noise; or a number between 0 and
#'   1, the LOESS span. Each curve stays within the range of its values (EVPI
#'   non-negative, probabilities within 0 and 1); treat all and treat none are
#'   not smoothed. The jagged curves can also be informative, so the default is
#'   not to smooth.
#' @param interactive `TRUE` for an interactive plot. It needs the plotly
#'   package, which is optional: `install.packages("plotly")`. Default `FALSE`.
#' @return A ggplot object, which can be changed with the usual ggplot2 code
#'   (see [plot.voipred_nb()]), or a plotly widget with `interactive = TRUE`.
#' @seealso [evpi()], [plot.voipred_p_best()]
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
#' set.seed(1)
#' e <- evpi(res, n_sim = 500)
#' plot(e$p_useful)                # the same as plot(e, type = "p_useful")
#'
#' # two models
#' fit_age <- glm(day30 ~ age, family = binomial, data = df_dev_binary)
#' df_val_binary$p_age <- predict(fit_age, newdata = df_val_binary, type = "response")
#' both <- nb_val(data = df_val_binary,
#'                predicted_risk = list(Full = df_val_binary$p, `Age only` = df_val_binary$p_age),
#'                outcome = "day30",
#'                thresholds = seq(0.01, 0.3, by = 0.01))
#' set.seed(1)
#' plot(evpi(both, n_sim = 500)$p_useful)
#' @export
plot.voipred_p_useful <- function(x, ..., labels = NULL, colors = NULL, smooth = FALSE,
                                  interactive = FALSE) {
  span <- check_smooth(smooth)
  check_interactive(interactive)
  dots <- list(...)
  collect_results(x, dots, NULL, "voipred_p_useful", "P(useful) (e$p_useful, from evpi())", "plot()",
                  "`labels`, `colors`, `smooth` and `interactive`", "P(useful)")
  items <- c(list(x), dots)
  nms <- c("", if (is.null(names(dots))) rep("", length(dots)) else names(dots))
  # one curve per model of each result, labelled by the model, or by the
  # argument name for a result with one model
  curves <- list()
  lev <- character()
  for (i in seq_along(items)) {
    r <- items[[i]]
    if (nzchar(nms[i]) && length(r$models) > 1)
      stop("A name relabels a result with one model, but the result named \"", nms[i],
           "\" has ", length(r$models), "; use `labels`.", call. = FALSE)
    for (m in r$models) {
      curves[[length(curves) + 1]] <- r$estimates[r$estimates$model == m, ]
      lev <- c(lev, if (nzchar(nms[i])) nms[i] else m)
    }
  }
  if (!is.null(labels)) {
    if (!is.character(labels) || length(labels) != length(lev) || anyNA(labels))
      labels_error(length(lev), "curve")
    lev <- labels
  }
  if (anyDuplicated(lev))
    stop("Two curves have the same label (\"", lev[anyDuplicated(lev)], "\"); give ",
         "each a different one with `labels`.", call. = FALSE)
  d <- do.call(rbind, Map(function(e, l) curve_data(e$threshold, l, e$p_useful),
                          curves, lev))
  d$label <- factor(d$label, levels = lev)
  # the models keep the colours they have in the decision curve
  cols <- default_hues(length(lev) + 2)[-(1:2)]
  sp <- new_spec(d, stats::setNames(cols, lev), "Threshold probability", "P(useful)",
                 ylim = c(0, 1), fmt = ".3f")
  render_plot(recolor(list(smooth_spec(sp, span)), colors, lev, "curve"), interactive)
}

#' Plot the probability that each strategy is the best
#'
#' The plot of P(best), `e$p_best` for a result `e` of [evpi()] (also drawn by
#' `plot(e, type = "p_best")`): P(best) against the threshold, one curve per
#' strategy (each model, then Treat All and Treat None), in the colours of
#' [plot.voipred_nb()].
#'
#' @param x The P(best) of a result of [evpi()], `e$p_best`.
#' @param ... Not used: the plot draws one result (its curves are the
#'   strategies), and an unknown argument is an error.
#' @param labels Optional names of the models, one per model, in order.
#'   Default: the models' labels. Treat All and Treat None keep their names.
#' @param colors Optional colours of the curves, instead of the defaults:
#'   named by strategy, e.g. `c(Full = "darkred", "Treat All" = "grey50")`, or
#'   unnamed, one per model in order (Treat All and Treat None keep theirs).
#' @param smooth `FALSE` (default): the curves as estimated. `TRUE`: curves
#'   smoothed over the thresholds with LOESS (span 0.25), as recommended by
#'   Vickers et al. to smooth out statistical noise; or a number between 0 and
#'   1, the LOESS span. Each curve stays within the range of its values (EVPI
#'   non-negative, probabilities within 0 and 1); treat all and treat none are
#'   not smoothed. The jagged curves can also be informative, so the default is
#'   not to smooth.
#' @param interactive `TRUE` for an interactive plot. It needs the plotly
#'   package, which is optional: `install.packages("plotly")`. Default `FALSE`.
#' @return A ggplot object, which can be changed with the usual ggplot2 code
#'   (see [plot.voipred_nb()]), or a plotly widget with `interactive = TRUE`.
#' @seealso [evpi()], [plot.voipred_p_useful()]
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
#' set.seed(1)
#' e <- evpi(res, n_sim = 500)
#' plot(e$p_best)                  # the same as plot(e, type = "p_best")
#' @export
plot.voipred_p_best <- function(x, ..., labels = NULL, colors = NULL, smooth = FALSE,
                                interactive = FALSE) {
  span <- check_smooth(smooth)
  check_interactive(interactive)
  dots <- list(...)
  if (length(dots) && all(vapply(dots, inherits, logical(1), "voipred_p_best")))
    stop("plot() draws one P(best) result (its curves are the strategies). To compare ",
         "results, plot each of them, or use as.data.frame().", call. = FALSE)
  check_no_dots(dots, "plot()", "`labels`, `colors`, `smooth` and `interactive`")
  e <- x$estimates
  models <- x$models
  if (!is.null(labels)) {
    if (!is.character(labels) || length(labels) != length(models) || anyNA(labels))
      labels_error(length(models), "model")
    if (anyDuplicated(labels) || any(labels %in% c("Treat All", "Treat None")))
      stop("`labels` must be different names, and not \"Treat All\" or \"Treat None\".",
           call. = FALSE)
    i <- match(e$strategy, models)
    e$strategy[!is.na(i)] <- labels[i[!is.na(i)]]
    models <- labels
  }
  # the models first, then the default strategies, in their colours of the
  # decision curve
  lev <- c(models, "Treat All", "Treat None")
  d <- curve_data(e$threshold, e$strategy, e$p_best)
  d$label <- factor(d$label, levels = lev)
  sp <- new_spec(d, stats::setNames(default_hues(length(lev)), c("Treat All", "Treat None", models)),
                 "Threshold probability", "P(best)", ylim = c(0, 1), fmt = ".3f")
  render_plot(recolor(list(smooth_spec(sp, span)), colors, models, "model"), interactive)
}

# ---- internal ----------------------------------------------------------------

near <- function(a, b) abs(a - b) < 1e-9

# Stop when a method is given arguments it does not have (`allow`: names that
# other functions pass and that are ignored, e.g. `stringsAsFactors` from
# data.frame(); `hints`: what to say about some names, named by argument).
check_no_dots <- function(dots, fun, args, allow = character(), hints = NULL) {
  nms <- names(dots)
  if (is.null(nms)) nms <- rep("", length(dots))
  keep <- !nms %in% allow | !nzchar(nms)
  dots <- dots[keep]
  nms <- nms[keep]
  if (!length(dots)) return(invisible())
  named <- nms[nzchar(nms)]
  stop("Unknown argument", if (length(named)) paste0(" `", named[1], "`"), " to ", fun,
       if (is.null(args)) ": it has no other arguments."
       else paste0(". Its arguments are ", args, "."),
       if (length(named) && named[1] %in% names(hints)) paste0(" ", hints[[named[1]]]),
       call. = FALSE)
}

labels_error <- function(n, what = "result")
  stop("`labels` must be ", if (n == 1) "one string" else paste(n, "strings"),
       ", one per ", what, ".", call. = FALSE)

# The thresholds of an evsi() result to draw: the ones asked for; by default
# those where EVPI is above 0 (where it is 0, EVSI is 0 too: a flat line),
# all of them (at most `max_all`) or the `n_default` with the largest EVPI. A
# message names the thresholds left out because their EVPI is 0.
pick_thresholds <- function(x, thresholds, n_default, max_all) {
  o <- x$estimates
  zs <- unique(o$threshold)
  if (!is.null(thresholds)) {
    if (!is.numeric(thresholds) || !length(thresholds) || anyNA(thresholds))
      stop("`thresholds` must be one or more of the thresholds of the result.",
           call. = FALSE)
    ok <- vapply(thresholds, function(t) any(near(zs, t)), logical(1))
    if (!all(ok))
      stop("Threshold ", format(thresholds[!ok][1]), " is not among the thresholds ",
           "of the result.", call. = FALSE)
    return(zs[vapply(thresholds, function(t) which(near(zs, t))[1], integer(1))])
  }
  evpi <- o$EVPI[match(zs, o$threshold)]
  pos <- is.finite(evpi) & evpi > 1e-12
  if (!any(pos)) {
    message("EVPI is 0 at every threshold, so EVSI is 0 too: the curves are flat.")
  } else if (!all(pos)) {
    if (length(zs) <= max_all)
      message("Not drawn: threshold", if (sum(!pos) > 1) "s", " ",
              paste0(format(100 * zs[!pos], trim = TRUE), "%", collapse = ", "),
              ", where EVPI is 0 (so EVSI is 0 too); `thresholds` draws them.")
    zs <- zs[pos]
    evpi <- evpi[pos]
  }
  if (length(zs) <= max_all) return(zs)
  top <- order(-ifelse(is.na(evpi), -Inf, evpi))[seq_len(min(n_default, length(zs)))]
  sort(zs[top])
}

# One or more results of class `cls`, named by `labels`, the argument names,
# or `single` / "<single> 1", "<single> 2", ...
collect_results <- function(x, more, labels, cls, made_by, fun, args, single) {
  nms <- names(more)
  if (is.null(nms)) nms <- rep("", length(more))
  bad <- !vapply(more, inherits, logical(1), cls)
  if (any(bad & nzchar(nms)))
    stop("Unknown argument `", nms[bad & nzchar(nms)][1], "`. The arguments of ",
         fun, " are ", args, "; other arguments must be results of ", made_by, ".",
         call. = FALSE)
  if (!inherits(x, cls) || any(bad))
    stop(fun, " needs results of ", made_by, ".", call. = FALSE)
  res <- c(list(x), more)
  lab <- if (length(res) == 1) single else paste(single, seq_along(res))
  lab[-1][nzchar(nms)] <- nms[nzchar(nms)]
  if (!is.null(labels)) {
    if (!is.character(labels) || length(labels) != length(res) || anyNA(labels))
      labels_error(length(res))
    lab <- labels
  }
  if (anyDuplicated(lab))
    stop("Two results have the same label (\"", lab[anyDuplicated(lab)], "\"); give ",
         "each a different one with `labels`.", call. = FALSE)
  names(res) <- lab
  res
}
