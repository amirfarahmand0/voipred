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

## Usage

Give `nb_val()` the validation data, the models or their predicted risks,
and the name of the outcome. Then pass its result to `evpi()`.

```r
library(voipred)

# Two models from 5,000 GUSTO-I patients, validated on 500 others
set.seed(2023)
i <- sample(nrow(gusto))
dev <- gusto[i[1:5000], ]
val <- gusto[i[5001:5500], ]
fit_full <- glm(day30 ~ age + Killip + sysbp + pulse + pmi +
                  miloc + sex, family = binomial, data = dev)
fit_age <- glm(day30 ~ age, family = binomial, data = dev)

# Net benefit at thresholds from 1% to 30%
res <- nb_val(data = val,
              predicted_risk = list(Full = fit_full,
                                    `Age only` = fit_age),
              outcome = "day30",
              thresholds = seq(0.01, 0.30, by = 0.01))

# Expected value of perfect information
set.seed(10)
e <- evpi(res, n_sim = 5000)

# Decision curve with EVPI under it
plot(res, evpi = e)
```

<img src="man/figures/README-usage.png" width="640" alt="Decision curve of the two models with the EVPI curve under it" />

`summary(res)` and `summary(e)` print the numbers, and `as.data.frame()`
returns them for your own tables. `evsi(res, future_n = 1000)` gives the
expected value of a further validation study with 1,000 patients. `evpi()`
gives a warning here, because 500 patients are too few to trust the zeros at
the lowest thresholds.
[Get started](vignettes/voipred.qmd) walks through the same example step by step.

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
