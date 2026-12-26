# An EVPI of exactly 0 that comes from too few patients.
#
# EVPI is 0 when the same strategy is the best in every draw. That is right
# when the data are clear, but it also happens when a kind of patient that
# could change the decision was simply not seen. At a low threshold, for
# example, a model does better than treating everyone unless it leaves
# patients with the event untreated. If the sample has none of them, and the
# prior has no information (Beta(0, 0), or the Bayesian bootstrap), every draw
# has a sensitivity of exactly 1, and the model wins every time.
#
# false_zero() finds these thresholds. The best strategy b is compared with
# each other strategy r. Two kinds of patient speak for r: those with the event
# whom r treats and b does not, and those without the event whom b treats and r
# does not. A kind with no patient and no prior weight has probability 0 in
# every draw. By chance alone its share can still be up to 1 - 0.01^(1/m) (99%
# upper limit of a proportion with 0 of m; about 4.6/m). The 0 is false when
# shares of that size would be enough to make r as good as b.

# `res`: a result of nb_val(); `evpi`: its EVPI at each threshold. A data frame
# with the thresholds where EVPI is falsely 0 and the `reason`: no patient
# with the event is untreated ("below"), no patient without the event is
# treated ("above"), no patient for whom another model does better ("models"), or the
# sample has no patient with ("no_event") or without ("all_event") the event.
false_zero <- function(res, evpi) {
  z <- nb_thresholds(res)
  none <- data.frame(threshold = numeric(0), reason = character(0))
  at <- which(!is.na(evpi) & abs(evpi) < 1e-12 & z > 0)
  if (!length(at)) return(none)
  v <- voi_info(res)
  seen <- event_seen(v)
  keep <- if (is.null(v$weights)) rep(TRUE, nrow(v$risk)) else v$weights > 0
  ev <- which(seen == 1 & keep)
  ne <- which(seen == 0 & keep)
  M <- length(res$models)
  prev <- res$outcome$prevalence
  nb <- cbind(matrix(res$estimates$NB_model, nrow = length(z)), nb_all(res), 0)
  limit <- function(m) 1 - 0.01^(1 / m)
  sh <- if (is_conjugate(res)) threshold_shapes(v$prior, z)
  reason <- vapply(at, function(j) {
    if (anyNA(nb[j, ])) return(NA_character_)
    # nobody with, or nobody without, the event in the sample: is the
    # prevalence surely on this side of the threshold?
    side <- one_sided(v, length(ev), length(ne), z[j], limit)
    if (!is.null(side)) return(side)
    odds <- z[j] / (1 - z[j])
    treat <- cbind(matrix(treated_at(v$risk, z[j]), ncol = M), TRUE, FALSE)
    b <- which.max(nb[j, ])
    for (r in setdiff(c(M + 1, M + 2, seq_len(M)), b)) {
      e_r <- treat[ev, r] & !treat[ev, b]        # with the event, treated by r only
      n_b <- treat[ne, b] & !treat[ne, r]        # without it, treated by b only
      if (identical(treat[c(ev, ne), r], treat[c(ev, ne), b])) next
      # Treat All leaves nobody untreated and Treat None treats nobody
      no_e <- !any(e_r) && b != M + 1 && r != M + 2 &&
        !prior_weight(sh$se[j, 1], sh$se[j, 2], r, b, M)
      no_n <- !any(n_b) && b != M + 2 && r != M + 1 &&
        !prior_weight(sh$sp[j, 2], sh$sp[j, 1], b, r, M)
      if (!no_e && !no_n) next
      room <- (if (no_e) prev * limit(length(ev)) else 0) +
        (if (no_n) (1 - prev) * odds * limit(length(ne)) else 0)
      if (nb[j, b] - nb[j, r] < room)
        return(if (r == M + 1) "below" else if (r == M + 2) "above" else "models")
    }
    NA_character_
  }, character(1))
  if (all(is.na(reason))) return(none)
  data.frame(threshold = z[at], reason = reason)[!is.na(reason), , drop = FALSE]
}

# false_zero(), or NULL when there is none (so that the result has no such part).
found_false_zero <- function(res, evpi) {
  f <- if (!is.null(res)) false_zero(res, evpi)
  if (NROW(f)) f
}

# The event status of each patient as far as it was seen: 1 (the event, by the
# horizon), 0 (none by the horizon, or a competing event) or NA (censored
# before the horizon).
event_seen <- function(v) {
  if (v$type == "binary") return(v$y)
  ifelse(v$status == v$k & v$time <= v$horizon, 1,
         ifelse(v$time > v$horizon | v$status != 0, 0, NA))
}

# The reason when the sample has nobody with, or nobody without, the event, so
# that its prevalence is exactly 0 or 1 in every draw although it could, by
# chance, be on the other side of the threshold `z`; NULL otherwise.
one_sided <- function(v, events, others, z, limit) {
  if ((events > 0 && others > 0) || !is.null(v$prior) && sum(v$prior$prevalence) > 0 &&
      is.null(v$known)) return(NULL)
  k <- v$known
  # the furthest prevalence that is still likely
  far <- if (is.null(k)) limit(events + others)
         else if (events == 0) subgroup_prevalence(k$population, limit(k$cases),
                                                   others / k$controls)
         else 1 - subgroup_prevalence(k$population, events / k$cases, limit(k$controls))
  if (events == 0 && far > z) "no_event"
  else if (others == 0 && 1 - far < z) "all_event"
}

# Whether the prior gives any weight to patients whom strategy `x` treats and
# strategy `y` does not. `a` and `b` are the shapes of the Beta prior for being
# treated and for not being treated by a model.
prior_weight <- function(a, b, x, y, M) {
  if (is.null(a) || a + b == 0) return(FALSE)
  p <- c(rep(a / (a + b), M), 1, 0)               # the models, Treat All, Treat None
  p[x] * (1 - p[y]) > 0
}

# The false zeros of a value-of-information result and of its subgroups, in
# words, for the warning (`what`: "EVPI", or "EVPI and EVSI").
false_zero_warning <- function(out, what) {
  parts <- c(list(out), out$subgroups$results)
  who <- c("", sprintf("Subgroup \"%s\": ", names(out$subgroups$results)))
  is_false <- !vapply(parts, function(r) is.null(r$false_zero), logical(1))
  if (!any(is_false)) return(invisible())
  found <- parts[is_false]
  text <- paste0(who[is_false], vapply(found, function(r) why_false_zero(r$false_zero, what),
                             character(1)))
  one <- sum(vapply(found, function(r) nrow(r$false_zero), 1L)) == 1
  warning(paste(text, collapse = " "), if (one) " This 0 does" else " These zeros do",
          " not mean that no more data are needed, and P(useful) and P(best) are too ",
          "certain there. ",
          if (out$draws == "posterior")
            "A weak prior avoids this, e.g. `prior = nb_uniform()` in nb_val()."
          else paste("Treat", if (one) "it" else "them", "as unknown."), call. = FALSE)
}

# "EVPI is 0 at 0.01-0.02 only because no patient with the event has a risk
# below the threshold."
why_false_zero <- function(f, what) {
  reasons <- c(
    below = "no patient with the event has a risk below the threshold",
    above = "no patient without the event has a risk above the threshold",
    models = "the sample has none of the patients for whom another model does better",
    no_event = "no patient has the event",
    all_event = "every patient has the event")
  one <- vapply(intersect(names(reasons), f$reason), function(k)
    paste0("at ", zeros_at(f$threshold[f$reason == k]), " only because ", reasons[[k]]),
    character(1))
  paste0(what, if (grepl(" and ", what)) " are 0 " else " is 0 ",
         paste(one, collapse = ", and "), ".")
}

zeros_at <- function(z) {
  z <- sort(z)
  if (length(z) == 1) paste("threshold", signif(z, 3)) else
    paste("thresholds", format_thresholds(z))
}

# The line about them in print() and summary().
false_zero_line <- function(x) {
  if (is.null(x$false_zero)) return(NULL)
  z <- voi_thresholds(x)
  paste0("The 0 at ", segments_of(z, z %in% x$false_zero$threshold),
         " comes from too few patients, not from certainty (see ?evpi)")
}

false_zero_note <- function(x)
  if (!is.null(x$false_zero)) cat("# ", false_zero_line(x), "\n", sep = "")

voi_thresholds <- function(x) sort(unique(x$estimates$threshold))
