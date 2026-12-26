# Draws the figure shown under "Usage" in README.md and on the website home
# page. Run from the package root after installing voipred.

library(voipred)

set.seed(2023)
i <- sample(nrow(gusto))
dev <- gusto[i[1:5000], ]
val <- gusto[i[5001:5500], ]

fit_full <- glm(day30 ~ age + Killip + sysbp + pulse + pmi + miloc + sex,
                family = binomial, data = dev)
fit_age <- glm(day30 ~ age, family = binomial, data = dev)

res <- nb_val(data = val,
              predicted_risk = list(Full = fit_full, `Age only` = fit_age),
              outcome = "day30",
              thresholds = seq(0.01, 0.30, by = 0.01))

set.seed(10)
e <- evpi(res, n_sim = 5000)

ggplot2::ggsave("man/figures/README-usage.png", plot(res, evpi = e),
                width = 7.5, height = 8, dpi = 130, bg = "white")
