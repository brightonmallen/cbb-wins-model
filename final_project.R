library(readr)
library(tidyverse)
library(corrplot)
library(bestglm)
library(glmnet)
library(gridExtra)
library(car)
library(pROC)

cbb <- read_csv("STAT 330/cbb.csv")
View(cbb)

set.seed(14)
cbb_trad <- cbb |> 
  select(W, G, TOR, TORD, ORB, DRB, FTR, FTRD, `2P_O`, `2P_D`, `3P_O`, `3P_D`, YEAR) |> 
  filter(G >= 20) |> 
  mutate(wpct = W / G) |> 
  select(-W) |> 
  select(-G) |> 
  filter(!is.na(wpct))

cbb_adv <- cbb |> 
  select(W, ADJOE, ADJDE, ADJ_T, YEAR)

corrplot(cor(cbb_adv),
         method = "color",
         type = "upper",
         addCoef.col = "black",
         number.cex = 0.7)

## linearity
adv_fit <- lm(wpct ~ ., data = cbb_trad)

adv_aug <- cbb_trad |>
  mutate(fitted = fitted(adv_fit), residual = resid(adv_fit))

adv_aug |>
  ggplot(aes(x = fitted, y = residual)) +
  geom_point(alpha = 0.6) +
  geom_hline(yintercept = 0, color = "#2f5f8f")

avPlots(adv_fit)

## normality of errors

adv_aug2 <- adv_aug |>
  mutate(std_residual = rstandard(trad_fit))

adv_aug2 |>
  ggplot(aes(x = residual)) +
  geom_histogram(aes(y = after_stat(density)), bins = 15, fill = "#d7d1c8", color = "white") +
  stat_function(
    fun = dnorm,
    args = list(mean = mean(adv_aug2$residual), sd = sd(adv_aug2$residual)),
    color = "#2f5f8f", linewidth = 1.1
  ) +
  labs(x = "Residual", y = "Density", title = "Residual histogram")
ggplot(adv_aug2, aes(sample = std_residual)) +
  stat_qq(alpha = 0.6) +
  stat_qq_line(color = "#2f5f8f", linewidth = 1) +
  labs(x = "Theoretical quantiles", y = "Standardized residual quantiles", title = "Normal Q-Q plot")

## equal variance

adv_aug2 |>
  ggplot(aes(x = fitted, y = sqrt(abs(std_residual)))) +
  geom_point(alpha = 0.6) +
  geom_smooth(se = FALSE, color = "#9b3d2e", linewidth = 0.9) +
  labs(
    x = "Fitted win total",
    y = expression(sqrt("|Standardized residual|")),
    title = "Scale-location plot"
  )

cbb_x <- model.matrix(wpct ~ ., data = cbb_trad)[, -1, drop = FALSE]
cbb_y <- cbb_trad$wpct

cbb_lasso_cv <- cv.glmnet(
  x = cbb_x, y = cbb_y, type.measure = "mse", alpha = 1
)
plot(cbb_lasso_cv)
cbb_lasso_cv
cbb_lasso_coef <- as.matrix(coef(cbb_lasso_cv, s = "lambda.min"))
cbb_lasso_coef

tourny <- cbb |> 
  filter(G >= 20) |> 
  mutate(wpct = W / G) |> 
  filter(POSTSEASON != "N/A") |> 
  mutate(sweet_sixteen = case_when(
    POSTSEASON %in% c("R64", "R32") ~ 0,
    .default = 1
  )) |> 
  select(sweet_sixteen, wpct, TOR, TORD, ORB, DRB, FTR, FTRD, `2P_O`, `2P_D`, `3P_O`, `3P_D`, YEAR)

tourny_logistic <- glm(sweet_sixteen ~ .,
                      data = tourny,
                      family = binomial(link = "logit"))
summary(tourny_logistic)

tourny_selected <- attr(terms(tourny_logistic), "term.labels")
for (predictor in tourny_selected) {
  scatter.smooth(tourny[[predictor]], tourny$sweet_sixteen,
                 xlab = predictor, ylab = "S16 (0/1)")
}

plot(tourny_logistic, which = 5)

vif(tourny_logistic)
max(vif(tourny_logistic))
mean(vif(tourny_logistic))

lr_stat <- tourny_logistic$null.deviance - tourny_logistic$deviance
lr_stat

pchisq(lr_stat,
       df = length(coef(tourny_logistic)) - 1,
       lower.tail = FALSE)
1 - tourny_logistic$deviance / tourny_logistic$null.deviance

tourny_preds <- predict(tourny_logistic, type = "response")
tourny_binary <- ifelse(tourny$sweet_sixteen == "yes", 1, 0)

possible_cutoffs <- seq(0, 1, by = 0.01)
pct_misclass <- map_dbl(possible_cutoffs, \(c) {
  mean((tourny_preds > c) != tourny_binary)
})

tibble(cutoff = possible_cutoffs, misclass = pct_misclass) |>
  ggplot(aes(x = cutoff, y = misclass)) +
  geom_line() +
  labs(x = "Cutoff Value", y = "Misclassification Rate")

possible_cutoffs[which.min(pct_misclass)]
