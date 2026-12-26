# voipred <img src="man/figures/logo.png" align="right" height="139" alt="voipred logo" />

Decision curve analysis and value of information analysis for the validation
of clinical prediction models (development version of voipred).

## Installation

```r
# install.packages("pak")
pak::pak("amirfarahmand0/voipred")
library(voipred)
```

voipred contains C++ code, so R needs a compiler to install it. That is
Rtools on Windows and the Xcode command line tools on macOS. Install or
update the package in a new R session (RStudio: Session > Restart R),
because R cannot replace a package that is loaded. Running the command again
updates voipred when GitHub has a newer version. Interactive plots
(`interactive = TRUE`) need the plotly package, which is optional.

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
[Get started](https://amirfarahmand0.github.io/voipred/vignettes/voipred.html) walks through the same example step by step.

## Tutorial

The tutorial is on the [package website](https://amirfarahmand0.github.io/voipred/).
Start with [Get started](https://amirfarahmand0.github.io/voipred/vignettes/voipred.html),
which runs a complete analysis in a few lines. Each of the other articles
covers one topic.

| Article | Topic |
|---|---|
| [Net benefit and decision curves](https://amirfarahmand0.github.io/voipred/vignettes/net-benefit.html) | Computing and reading a decision curve |
| [Value of information](https://amirfarahmand0.github.io/voipred/vignettes/value-of-information.html) | EVPI, P(useful), P(best) and EVSI, explained from the start |
| [Prior information](https://amirfarahmand0.github.io/voipred/vignettes/priors.html) | The Bayesian side of the package and how to set a prior |
| [Survival and competing risks](https://amirfarahmand0.github.io/voipred/vignettes/survival.html) | Time-to-event outcomes and censoring |
| [Subgroups](https://amirfarahmand0.github.io/voipred/vignettes/subgroups.html) | When the benefit of treatment differs between patients |
| [Plots, tables and reporting](https://amirfarahmand0.github.io/voipred/vignettes/reporting.html) | ggplot2 changes, smoothing, tables and scales |
| [Choosing a prior](https://amirfarahmand0.github.io/voipred/vignettes/choosing-priors.html) | What each prior does and when to use it (advanced) |

The website also has a Reference page for every function.

## Guides for collaborators

Detailed guides that go through every option and check (the tutorial above is
the main documentation):

- [Net benefit guide](vignettes/articles/voipred_nb_guide.Rmd)
  ([rendered](reports/voipred_nb_guide.html))
- [Value of information guide](vignettes/articles/voipred_voi_guide.Rmd)
  ([rendered](reports/voipred_voi_guide.html))
- [Tests and messages](reports/voipred_nb_tests_and_messages.pdf) (October 2026
  version): the tests (checked against dcurves, the modelling packages' own
  predictions, predtools, the EVSI paper's code and bayesDCA) and the error and
  warning messages.

**The guides install and update automatically.** When a guide is knitted, its
first chunk installs the packages it uses that are missing, and installs or
updates voipred from GitHub, before anything is loaded (RStudio's Knit
button runs it in a new R session). `install_github()` asks GitHub for the
latest version, which GitHub allows 60 times an hour per internet address
without a login; on a shared network, a GitHub token raises this
(`usethis::create_github_token()`, then `gitcreds::gitcreds_set()`). If GitHub
cannot be reached, the guides use the installed version.

## Authors

Amirhosein Farahmand (maintainer), Mohsen Sadatsafavi, Laure Wynants (PI).
