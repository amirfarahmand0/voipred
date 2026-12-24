# voipred

<img src="man/figures/logo.png" align="right" height="139" alt="voipred logo" />

voipred is an R package for validating clinical prediction models. It tells
you whether using a model leads to better decisions than treating everyone
or no one, and whether your validation sample is large enough to trust that
answer.

- Net benefit and decision curves with `nb_val()`, for binary, survival and
  competing-risk outcomes, and for one model or several.
- Value of information with `evpi()` and `evsi()`, which shows what the
  remaining uncertainty costs and what a further validation study would be
  worth.
- Subgroup checks for treatments whose benefit differs between groups of
  patients.
- Results that print, summarise, plot and convert to data frames in the same
  way everywhere.

## Installation

```r
# install.packages("pak")
pak::pak("amirfarahmand0/voipred")
```

voipred contains C++ code, so R needs a compiler to install it. That is
Rtools on Windows and the Xcode command line tools on macOS. Install or
update the package in a fresh R session. Interactive plots need the plotly
package, which is optional.

## Tutorial

Start with [Get started](vignettes/voipred.qmd), which runs a complete
analysis in a few lines. The other articles each cover one topic.

| Article | Topic |
|---|---|
| [Net benefit and decision curves](vignettes/net-benefit.qmd) | Computing and reading a decision curve |
| [Value of information](vignettes/value-of-information.qmd) | EVPI, P(useful), P(best) and EVSI, explained from the start |
| [Prior information](vignettes/priors.qmd) | The Bayesian side of the package and how to set a prior |
| [Survival and competing risks](vignettes/survival.qmd) | Time-to-event outcomes and censoring |
| [Subgroups](vignettes/subgroups.qmd) | When the benefit of treatment differs between patients |
| [Plots, tables and reporting](vignettes/reporting.qmd) | ggplot2 changes, smoothing, tables and scales |
| [Choosing a prior](vignettes/choosing-priors.qmd) | What each prior does and when to use it (advanced) |

The Reference in the menu documents every function.

## Authors

Amirhosein Farahmand (maintainer), Mohsen Sadatsafavi and Laure Wynants
(PI).

To cite voipred, see [Citation](CITATION.html).
