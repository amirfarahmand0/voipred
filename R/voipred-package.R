#' voipred: value of information analysis for clinical prediction models
#'
#' Net benefit, decision curves and value of information (VoI) for clinical
#' prediction models with a binary, survival or competing-risks outcome.
#'
#' @section Functions:
#' * [nb_val()]: net benefit of one or several models, treat all and treat
#'   none in validation data, with optional credible intervals (`interval`),
#'   subgroups (`subgroup`) and, for a survival outcome, covariate-dependent
#'   censoring (`cipcw`, [cipcw_control()]). [c()][c.voipred_nb] combines
#'   results computed separately on the same data.
#' * [evpi()]: expected value of perfect information, the probability that
#'   each model is useful (`$p_useful`) and that each strategy is the best
#'   (`$p_best`).
#' * [evsi()]: expected value of sample information of a future validation
#'   study of a given size.
#' * [evpi_val()]: EVPI with the interface of the predtools package (moved
#'   from there), including the asymptotic method ([mu_max_trunc_bvn()],
#'   [calc_NB_moments()]).
#' * [k_value()]: the subgroup check from published differences in net
#'   benefit, without patient data.
#' * Priors for a binary outcome: [nb_improper()], [nb_uniform()],
#'   [nb_jeffreys()], [nb_beta()] and [nb_informative()].
#' * [gusto]: the example data.
#'
#' @section Methods:
#' Every result has `print()`, `summary()`, `as.data.frame()` and `plot()`:
#' see [summary.voipred_nb] and [plot.voipred_nb] for a result of `nb_val()`,
#' and [summary.voipred_voi], [plot.voipred_evpi], [plot.voipred_evsi],
#' [plot.voipred_p_useful] and [plot.voipred_p_best] for the VoI results.
#'
#' @keywords internal
"_PACKAGE"

#' @useDynLib voipred, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

#' @importFrom ggplot2 ggplot aes geom_line geom_hline geom_ribbon scale_fill_manual coord_cartesian labs
#'   scale_x_continuous scale_y_continuous scale_color_manual theme_minimal .data
#'   theme element_blank element_line element_text element_rect
NULL

