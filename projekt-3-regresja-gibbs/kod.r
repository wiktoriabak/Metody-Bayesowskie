library(dplyr)
library(lmtest)
library(readxl)
library(caret)
library(MASS)
library(tidyr)
library(ggplot2)
library(gridExtra)
library(invgamma)


dane_poprzednie_badanie <- read.csv("C:/Users/Kinga/Desktop/mgr/2sem/Bayes/MBayes2_BakMaciaszWojcik/gestosc_bayes.csv",dec = ",", sep = ";")

dane_poprzednie_badanie <- dane_poprzednie_badanie %>%
  mutate(
    y=log(y),
    x2=log(x2),
    x3=log(x3)
  )

model0 <- lm(y ~ x1+x2+x3+x4+x5, data = dane_poprzednie_badanie)

summary(model0)
#shapiro.test(model0$residuals)
#bptest(model0)



dane_nowe_badanie <- read_excel("C:/Users/Kinga/Desktop/mgr/2sem/Bayes/MBayes2_BakMaciaszWojcik/gestosc_2024.xlsx")

dane_nowe_badanie <- dane_nowe_badanie %>%
  mutate(
    y=log(y),
    x2=log(x2),
    x3=log(x3)
  )

set.seed(123)

indeks <- createDataPartition(dane_nowe_badanie$y, p = 0.8, list = FALSE)
trening <- dane_nowe_badanie[indeks, ]
test <- dane_nowe_badanie[-indeks, ]


model1 <- lm(y ~ x1+x2+x3+x4+x5, data = trening)

summary(model1)
#shapiro.test(model1$residuals)
#bptest(model1)

X_new <- model.matrix(model1)
y_new <- as.matrix(trening$y)




# ---------------------------------- WARIANT 1 ----------------------------------

# Parametry rozkładu a priori 

beta0 <- coef(model0)
alpha0 <- nrow(dane_poprzednie_badanie) - (length(beta0))
delta0 <- sum((residuals(model0))^2)
duza_sigma0 <- vcov(model0)
duza_sigma0_inv <- solve(duza_sigma0)



# Parametry rozkładu a posteriori - Próbnik Gibbsa

S <- 10000
burn_in <- 2000
n <- nrow(X_new)
k <- ncol(X_new)


wyniki_gibbs <- data.frame(
  iteracja = 1:S,
  beta0 = numeric(S),
  beta1 = numeric(S),
  beta2 = numeric(S),
  beta3 = numeric(S),
  beta4 = numeric(S),
  beta5 = numeric(S),
  sigma2 = numeric(S)
)


sigma2_curr <- 1
alpha1 <- alpha0 + n


for(i in 1:S)
{
  Sigma1 <- solve((1/sigma2_curr) * t(X_new) %*% X_new + duza_sigma0_inv)
  beta1_mean <- Sigma1 %*% ((1/sigma2_curr) * t(X_new) %*% y_new + duza_sigma0_inv %*% beta0)
  beta_curr <- mvrnorm(
    n = 1,
    mu = as.vector(beta1_mean),
    Sigma = Sigma1
  )
  
  reszty <- y_new - X_new %*% beta_curr
  delta1 <- delta0 + t(reszty) %*% reszty
  sigma2_curr <- 1 / rgamma(
    1,
    shape = alpha1 / 2,
    rate = delta1 / 2
  )
  
  wyniki_gibbs$beta0[i] <- beta_curr[1]
  wyniki_gibbs$beta1[i] <- beta_curr[2]
  wyniki_gibbs$beta2[i] <- beta_curr[3]
  wyniki_gibbs$beta3[i] <- beta_curr[4]
  wyniki_gibbs$beta4[i] <- beta_curr[5]
  wyniki_gibbs$beta5[i] <- beta_curr[6]
  
  wyniki_gibbs$sigma2[i] <- sigma2_curr
}

wyniki_gibbs <- wyniki_gibbs[(burn_in + 1):S, ]


results_long <- pivot_longer(
  wyniki_gibbs,
  cols = c(beta0, beta1, beta2, beta3, beta4, beta5, sigma2),
  names_to = "Parametr",
  values_to = "Wartość"
)

ggplot(results_long,
       aes(x = iteracja, y = Wartość)) +
  geom_line() +
  facet_wrap(
    ~Parametr,
    scales = "free_y",
    ncol = 2) +
  labs(
    title = "Trace plots parametrów — Gibbs sampler",
    x = "Iteracja",
    y = "Wartość"
  ) +
  theme_minimal()




# ---------------------------------- Rozkłady brzegowe ----------------------------------

prior_means <- beta0
prior_sds <- sqrt(diag(duza_sigma0))
nazwy_beta <- c("beta0","beta1","beta2","beta3","beta4","beta5")

wykresy <- list()

for(i in 1:6)
{
  posterior_samples <- wyniki_gibbs[[ nazwy_beta[i] ]]
  posterior_density <- density(posterior_samples)
  
  xmin <- min(
    prior_means[i] - 4*prior_sds[i],
    posterior_density$x
  )
  
  xmax <- max(
    prior_means[i] + 4*prior_sds[i],
    posterior_density$x
  )
  
  x_grid <- seq(xmin, xmax, length.out = 2000)
  
  y_prior <- dnorm(
    x_grid,
    mean = prior_means[i],
    sd = prior_sds[i]
  )
  
  y_post <- approx(
    posterior_density$x,
    posterior_density$y,
    xout = x_grid
  )$y
  

  df_plot <- data.frame(
    x = rep(x_grid, 2),
    y = c(y_prior, y_post),
    rozklad = factor(
      rep(c("a priori", "a posteriori"),
          each = length(x_grid))
    )
  )
  
  post_mean <- mean(posterior_samples)
  
  
  p <- ggplot(df_plot,
              aes(x = x, y = y, color = rozklad)) +
    geom_line(size = 1) +
    geom_vline(
      xintercept = prior_means[i],
      linetype = "dashed",
      color = "blue") +
    geom_vline(
      xintercept = post_mean,
      linetype = "dashed",
      color = "red") +
    labs(
      title = paste("Rozkład brzegowy:", nazwy_beta[i]),
      x = "wartość",
      y = "gęstość",
      color = "Rozkład") +
    scale_color_manual(
      values = c(
        "a priori" = "turquoise",
        "a posteriori" = "red")) +
    theme_minimal() +
    theme(legend.position = "bottom")
  
  wykresy[[i]] <- p
}

do.call("grid.arrange", c(wykresy, ncol = 2))



shape_prior <- alpha0 / 2
rate_prior <- delta0 / 2

E_var_prior <- rate_prior / (shape_prior - 1)

posterior_samples_sigma <- wyniki_gibbs$sigma2
posterior_density_sigma <- density(posterior_samples_sigma)

xmin <- 0.0001
xmax <- max(
  E_var_prior * 3,
  posterior_density_sigma$x
)

x_grid <- seq(xmin, xmax, length.out = 2000)

y_prior <- dinvgamma(
  x_grid,
  shape = shape_prior,
  rate = rate_prior
)

y_post <- approx(
  posterior_density_sigma$x,
  posterior_density_sigma$y,
  xout = x_grid
)$y


df_plot <- data.frame(
  x = rep(x_grid, 2),
  y = c(y_prior, y_post),
  rozklad = factor(
    rep(c("a priori", "a posteriori"),
        each = length(x_grid))
  )
)


E_var_post <- mean(posterior_samples_sigma)

ggplot(df_plot,
       aes(x = x, y = y, color = rozklad)) +
  geom_line(size = 1) +
  geom_vline(
    xintercept = E_var_prior,
    linetype = "dashed",
    color = "blue") +
  geom_vline(
    xintercept = E_var_post,
    linetype = "dashed",
    color = "red") +
  labs(
    title = expression(paste("Rozkład brzegowy parametru ", sigma^2)),
    x = expression(sigma^2),
    y = "gęstość",
    color = "Rozkład") +
  scale_color_manual(
    values = c(
      "a priori" = "turquoise",
      "a posteriori" = "red")) +
  theme_minimal() +
  theme(legend.position = "bottom")




# ---------------------------------- Porównanie estymatorów bayesowskich z MNK ----------------------------------

# Bety

final_betas <- colMeans(
  wyniki_gibbs[, c("beta0","beta1","beta2","beta3","beta4","beta5")]
)


get_hpdi <- function(draws, prob = 0.95)
{
  sorted_draws <- sort(draws)
  n <- length(sorted_draws)
  m <- ceiling(prob * n)
  num_intervals <- n - m
  
  widths <- sorted_draws[(m+1):n] -
    sorted_draws[1:num_intervals]
  
  best_idx <- which.min(widths)
  
  return(c(
    lower = sorted_draws[best_idx],
    upper = sorted_draws[best_idx + m - 1]
    ))
}


hpdi_results <- t(
  sapply(
    wyniki_gibbs[, c("beta0","beta1","beta2","beta3","beta4","beta5")],
    get_hpdi
    )
  )


beta_mnk <- coef(model1)
confint_mnk <- confint(model1, level = 0.95)


istotnosc <- ifelse(
  hpdi_results[,1] * hpdi_results[,2] > 0,
  "TAK",
  "NIE"
)


wyniki_beta <- data.frame(
  parametr = colnames(X_new),
  bayes = final_betas,
  hpdi_lower = hpdi_results[,1],
  hpdi_upper = hpdi_results[,2],
  istotny_bayes = istotnosc,
  mnk = beta_mnk,
  mnk_lower = confint_mnk[,1],
  mnk_upper = confint_mnk[,2]
)

wyniki_beta



df_plot <- data.frame(
  zmienna = rep(colnames(X_new), 2),
  estymator = c(final_betas, beta_mnk),
  
  lower = c(
    hpdi_results[,1],
    confint_mnk[,1]
  ),
  
  upper = c(
    hpdi_results[,2],
    confint_mnk[,2]
  ),
  
  metoda = rep(
    c("Bayes", "MNK"),
    each = length(final_betas)
  )
)


ggplot(df_plot,
       aes(x = metoda, y = estymator, color = metoda)) +
  geom_point(size = 2) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.2) +
  facet_wrap(~ zmienna, scales = "free") +
  labs(
    title = "Porównanie Bayes vs MNK",
    x = "",
    y = "Wartość") +
  theme_minimal() +
  theme(legend.position = "none")



# Wariancja

var_bayes <- mean(wyniki_gibbs$sigma2)

hpdi_sigma <- get_hpdi(
  wyniki_gibbs$sigma2,
  prob = 0.95
)

lower_var <- hpdi_sigma[1]
upper_var <- hpdi_sigma[2]


n <- nrow(trening)
k <- ncol(X_new)
a <- 0.05

var_mnk <- sum(residuals(model1)^2) / (n - k)

lower_mnk_var <- ((n-k) * var_mnk) / qchisq(1-a/2, df = n-k)
upper_mnk_var <- ((n-k) * var_mnk) / qchisq(a/2, df = n-k)



tabela_var <- data.frame(
  metoda = c("Bayes", "MNK"),
  
  estymator = c(
    var_bayes,
    var_mnk
  ),
  
  lower = c(
    lower_var,
    lower_mnk_var
  ),
  
  upper = c(
    upper_var,
    upper_mnk_var
  )
)

tabela_var


ggplot(
  tabela_var,
  aes(x = metoda,y = estymator,color = metoda)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower,ymax = upper),
    width = 0.2,
    size = 1) +
  labs(
    title = expression(
      paste("Porównanie wariancji: Bayes vs MNK")
    ),
    x = "",
    y = expression(sigma^2)) +
  scale_color_manual(
    values = c(
      "Bayes" = "red",
      "MNK" = "turquoise")) +
  theme_minimal() +
  theme(legend.position = "none")




# ---------------------------------- Rozkłady predykcyjne ----------------------------------

X_test <- model.matrix(
  lm(y ~ x1 + x2 + x3 + x4 + x5,
     data = test)
)

y_test <- test$y


S_post <- nrow(wyniki_gibbs)
n_test <- nrow(X_test)

y_pred_samples <- matrix(
  NA,
  nrow = S_post,
  ncol = n_test
)


for(s in 1:S_post)
{
  beta_s <- as.numeric(
    wyniki_gibbs[s, c("beta0","beta1","beta2","beta3","beta4","beta5")]
  )
  
  y_pred_samples[s, ] <- X_test %*% beta_s
}


y_pred_bayes <- colMeans(y_pred_samples)


hpdi_pred <- t(
  apply(
    y_pred_samples,
    2,
    get_hpdi
  )
)

lower_pred <- hpdi_pred[,1]
upper_pred <- hpdi_pred[,2]


pred_mnk <- predict(
  model1,
  newdata = test,
  interval = "prediction",
  level = 0.95
)


wyniki_pred <- data.frame(
  y_true = y_test,
  bayes = y_pred_bayes,
  bayes_lower = lower_pred,
  bayes_upper = upper_pred,
  mnk = pred_mnk[, "fit"],
  mnk_lower = pred_mnk[, "lwr"],
  mnk_upper = pred_mnk[, "upr"]
)

wyniki_pred



ggplot(
  wyniki_pred,
  aes(x = y_true)) +
  geom_point(
    aes(y = bayes),
    color = "blue",
    alpha = 0.6) +
  geom_point(
    aes(y = mnk),
    color = "red",
    alpha = 0.6) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed") +
  labs(
    title = "Predykcje: Bayes vs MNK",
    x = "Wartości rzeczywiste",
    y = "Predykcje") +
  theme_minimal()



set.seed(123)

obs <- sample(1:n_test, 3)
obs


plot_pred_dist <- function(i)
{
  draws <- y_pred_samples[, i]
  pred_density <- density(draws)
  hpdi_i <- get_hpdi(draws)
  
  df_plot <- data.frame(
    x = pred_density$x,
    y = pred_density$y
  )
  
  ggplot(
    df_plot,
    aes(x = x, y = y)) +
    geom_line(
      color = "blue",
      size = 1) +
    geom_vline(
      xintercept = hpdi_i[1],
      linetype = "dashed",
      color = "blue") +
    geom_vline(
      xintercept = hpdi_i[2],
      linetype = "dashed",
      color = "blue") +
    geom_vline(
      xintercept = y_pred_bayes[i],
      color = "blue",
      size = 1) +
    geom_vline(
      xintercept = pred_mnk[i, "fit"],
      color = "red",
      size = 1) +
    geom_vline(
      xintercept = pred_mnk[i, "lwr"],
      linetype = "dashed",
      color = "red") +
    geom_vline(
      xintercept = pred_mnk[i, "upr"],
      linetype = "dashed",
      color = "red") +
    geom_vline(
      xintercept = y_test[i],
      color = "black",
      size = 1) +
    labs(
      title = paste("Rozkład predykcyjny — obserwacja", i),
      subtitle = "Blue = Bayes, Red = MNK, Black = prawdziwe y",
      x = "y",
      y = "gęstość") +
    theme_minimal()
}


plot_pred_dist(obs[1])
plot_pred_dist(obs[2])
plot_pred_dist(obs[3])



rmse_bayes <- sqrt(
  mean((y_test - y_pred_bayes)^2)
)

rmse_mnk <- sqrt(
  mean((y_test - pred_mnk[, "fit"])^2)
)

mae_bayes <- mean(
  abs(y_test - y_pred_bayes)
)

mae_mnk <- mean(
  abs(y_test - pred_mnk[, "fit"])
)

porownanie_bledow <- data.frame(
  metoda = c("Bayes", "MNK"),
  RMSE = c(
    rmse_bayes,
    rmse_mnk
  ),
  MAE = c(
    mae_bayes,
    mae_mnk
  )
)

porownanie_bledow




# ---------------------------------- Istotność wybranej zmiennej (x4) ----------------------------------

beta4_draws <- wyniki_gibbs$beta4

p_beta4_gt0 <- mean(beta4_draws > 0)
p_beta4_lt0 <- mean(beta4_draws < 0)

wyniki_beta4 <- data.frame(
  parametr = "beta4",
  P_beta_gt_0 = p_beta4_gt0,
  P_beta_lt_0 = p_beta4_lt0
)

wyniki_beta4


t_test_x4 <- summary(model1)$coefficients["x4", ]


porownanie_istotnosci <- data.frame(
  zmienna = "x4",
  
  P_beta_gt_0 = p_beta4_gt0,
  P_beta_lt_0 = p_beta4_lt0,
  
  estimate_MNK = t_test_x4["Estimate"],
  p_value_MNK = t_test_x4["Pr(>|t|)"]
)

porownanie_istotnosci




# ---------------------------------- WARIANT 2 ----------------------------------

# Parametry rozkładu a priori

beta0 <- coef(model0)
alpha0 <- nrow(dane_poprzednie_badanie) - length(beta0)
delta0 <- sum(residuals(model0)^2)
duza_sigma0 <- vcov(model0)
duza_sigma0_inv <- solve(duza_sigma0)

v <- 5



# Parametry rozkładu a posteriori - Próbnik Gibbsa

S <- 10000
burn_in <- 2000
n <- nrow(X_new)
k <- ncol(X_new)


wyniki_gibbs2 <- data.frame(
  iteracja = 1:S,
  beta0 = numeric(S),
  beta1 = numeric(S),
  beta2 = numeric(S),
  beta3 = numeric(S),
  beta4 = numeric(S),
  beta5 = numeric(S),
  sigma2 = numeric(S)
)

lambda_draws <- matrix(
  1,
  nrow = S,
  ncol = n
)

colnames(lambda_draws) <- paste0("lambda_", 1:n)


sigma2_curr <- 1
lambda_curr <- rep(1, n)
alpha1 <- alpha0 + n


for(i in 1:S)
{
  Lambda <- diag(lambda_curr)
  Sigma1 <- solve((1 / sigma2_curr) * t(X_new) %*% Lambda %*% X_new + duza_sigma0_inv)
  beta1_mean <- Sigma1 %*% ((1 / sigma2_curr) * t(X_new) %*% Lambda %*% y_new + duza_sigma0_inv %*% beta0)
  beta_curr <- mvrnorm(
    n = 1,
    mu = as.vector(beta1_mean),
    Sigma = Sigma1
  )
  
  reszty <- as.vector(y_new - X_new %*% beta_curr)
  delta1 <- delta0 + t(reszty) %*% Lambda %*% reszty
  sigma2_curr <- 1 / rgamma(
    1,
    shape = alpha1 / 2,
    rate = delta1 / 2
  )
  
  v1 <- v + 1
  v2 <- v + (1 / sigma2_curr) * reszty^2
  
  lambda_curr <- rgamma(
    n,
    shape = v1 / 2,
    rate = v2 / 2
  )
  
  wyniki_gibbs2$beta0[i] <- beta_curr[1]
  wyniki_gibbs2$beta1[i] <- beta_curr[2]
  wyniki_gibbs2$beta2[i] <- beta_curr[3]
  wyniki_gibbs2$beta3[i] <- beta_curr[4]
  wyniki_gibbs2$beta4[i] <- beta_curr[5]
  wyniki_gibbs2$beta5[i] <- beta_curr[6]
  
  wyniki_gibbs2$sigma2[i] <- sigma2_curr
  
  lambda_draws[i, ] <- lambda_curr
}


wyniki_gibbs2 <- wyniki_gibbs2[(burn_in + 1):S, ]
lambda_draws2 <- lambda_draws[(burn_in + 1):S, ]

lambda_mean <- apply(
  lambda_draws2,
  2,
  mean
)

hpdi_lambda <- apply(
  lambda_draws2,
  2,
  get_hpdi
)

lambda_lower <- hpdi_lambda[1, ]
lambda_upper <- hpdi_lambda[2, ]


df_lambda <- data.frame(
  obs = 1:n,
  mean = lambda_mean,
  lower = lambda_lower,
  upper = lambda_upper
)


ggplot(df_lambda,
       aes(x = obs, y = mean)) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.3) +
  geom_line(linewidth = 0.4) +
  labs(
    title = expression("Estymacja parametrów "~lambda[i]),
    x = "Numer obserwacji",
    y = expression(lambda[i])) +
  theme_minimal()


results_long2 <- pivot_longer(
  wyniki_gibbs2,
  cols = c(beta0, beta1, beta2, beta3, beta4, beta5, sigma2),
  names_to = "Parametr",
  values_to = "Wartość"
)

ggplot(
  results_long2,
  aes(x = iteracja, y = Wartość)) +
  geom_line() +
  facet_wrap(
    ~Parametr,
    scales = "free_y",
    ncol = 2) +
  labs(
    title = "Trace plots parametrów — Gibbs sampler po burn-in",
    x = "Iteracja",
    y = "Wartość") +
  theme_minimal()




# ---------------------------------- Rozkłady brzegowe ----------------------------------

prior_means <- beta0
prior_sds <- sqrt(diag(duza_sigma0))
nazwy_beta <- c("beta0","beta1","beta2","beta3","beta4","beta5")

wykresy <- list()

for(i in 1:6)
{
  posterior_samples <- wyniki_gibbs2[[ nazwy_beta[i] ]]
  posterior_density <- density(posterior_samples)
  
  xmin <- min(
    prior_means[i] - 4 * prior_sds[i],
    posterior_density$x
  )
  
  xmax <- max(
    prior_means[i] + 4 * prior_sds[i],
    posterior_density$x
  )
  
  x_grid <- seq(
    xmin,
    xmax,
    length.out = 2000
  )

  y_prior <- dnorm(
    x_grid,
    mean = prior_means[i],
    sd = prior_sds[i]
  )
  
  y_post <- approx(
    posterior_density$x,
    posterior_density$y,
    xout = x_grid
  )$y
  
  
  df_plot <- data.frame(
    x = rep(x_grid, 2),
    y = c(y_prior, y_post),
    rozklad = factor(
      rep(c("a priori", "a posteriori"),
          each = length(x_grid))
    )
  )
  
  post_mean <- mean(posterior_samples)
  
  
  p <- ggplot(df_plot,
              aes(x = x,y = y,color = rozklad)) +
    geom_line(size = 1) +
    geom_vline(
      xintercept = prior_means[i],
      linetype = "dashed",
      color = "blue") +
    geom_vline(
      xintercept = post_mean,
      linetype = "dashed",
      color = "red") +
    labs(
      title = paste("Rozkład brzegowy:", nazwy_beta[i]),
      x = "wartość",
      y = "gęstość",
      color = "Rozkład") +
    scale_color_manual(
      values = c(
        "a priori" = "turquoise",
        "a posteriori" = "red")) +
    theme_minimal() +
    theme(legend.position = "bottom")
  
  wykresy[[i]] <- p
}

do.call("grid.arrange", c(wykresy, ncol = 2))



shape_prior <- alpha0 / 2
rate_prior <- delta0 / 2

E_var_prior <- rate_prior / (shape_prior - 1)

posterior_samples_sigma <- wyniki_gibbs2$sigma2
posterior_density_sigma <- density(posterior_samples_sigma)

xmin <- 0.0001
xmax <- max(
  E_var_prior * 3,
  posterior_density_sigma$x
)

x_grid <- seq(xmin, xmax, length.out = 2000)

y_prior <- dinvgamma(
  x_grid,
  shape = shape_prior,
  rate = rate_prior
)

y_post <- approx(
  posterior_density_sigma$x,
  posterior_density_sigma$y,
  xout = x_grid
)$y


df_plot <- data.frame(
  x = rep(x_grid, 2),
  y = c(y_prior, y_post),
  rozklad = factor(
    rep(c("a priori", "a posteriori"),
      each = length(x_grid))
  )
)


E_var_post <- mean(posterior_samples_sigma)


ggplot(df_plot,
       aes(x = x, y = y,color = rozklad)) +
  geom_line(size = 1) +
  geom_vline(
    xintercept = E_var_prior,
    linetype = "dashed",
    color = "blue") +
  geom_vline(
    xintercept = E_var_post,
    linetype = "dashed",
    color = "red") +
  labs(
    title = expression(paste("Rozkład brzegowy parametru ", sigma^2)),
    x = expression(sigma^2),
    y = "gęstość",
    color = "Rozkład") +
  scale_color_manual(
    values = c(
      "a priori" = "turquoise",
      "a posteriori" = "red")) +
  theme_minimal() +
  theme(legend.position = "bottom")




# ---------------------------------- Porównanie estymatorów ----------------------------------

# Bety

final_betas <- colMeans(
  wyniki_gibbs2[, c("beta0","beta1","beta2","beta3","beta4","beta5")]
)


hpdi_results <- t(
  sapply(
    wyniki_gibbs2[, c("beta0","beta1","beta2","beta3","beta4","beta5")],
    get_hpdi
  )
)


beta_mnk <- coef(model1)
confint_mnk <- confint(model1,level = 0.95)


istotnosc <- ifelse(
  hpdi_results[,1] * hpdi_results[,2] > 0,
  "TAK",
  "NIE"
)


wyniki_beta <- data.frame(
  parametr = colnames(X_new),
  bayes = final_betas,
  hpdi_lower = hpdi_results[,1],
  hpdi_upper = hpdi_results[,2],
  istotny_bayes = istotnosc,
  mnk = beta_mnk,
  mnk_lower = confint_mnk[,1],
  mnk_upper = confint_mnk[,2]
)

wyniki_beta



df_plot <- data.frame(
  zmienna = rep(colnames(X_new), 2),
  estymator = c(final_betas, beta_mnk),
  
  lower = c(
    hpdi_results[,1],
    confint_mnk[,1]
  ),
  
  upper = c(
    hpdi_results[,2],
    confint_mnk[,2]
  ),
  
  metoda = rep(
    c("Bayes", "MNK"),
    each = length(final_betas)
  )
)


ggplot(df_plot,
       aes(x = metoda, y = estymator, color = metoda)) +
  geom_point(size = 2) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.2) +
  facet_wrap(~ zmienna, scales = "free") +
  labs(
    title = "Porównanie Bayes vs MNK",
    x = "",
    y = "Wartość") +
  scale_color_manual(
    values = c(
      "Bayes" = "red",
      "MNK" = "turquoise")) +
  theme_minimal() +
  theme(legend.position = "none")



# Wariancja

var_bayes <- mean(wyniki_gibbs2$sigma2)

hpdi_sigma <- get_hpdi(
  wyniki_gibbs2$sigma2,
  prob = 0.95
)

lower_var <- hpdi_sigma[1]
upper_var <- hpdi_sigma[2]


n <- nrow(trening)
k <- ncol(X_new)
a <- 0.05

var_mnk <- sum(residuals(model1)^2) / (nrow(trening) - ncol(X_new))

lower_mnk_var <- ((n-k) * var_mnk) / qchisq(1-a/2, df = n-k)
upper_mnk_var <- ((n-k) * var_mnk) / qchisq(a/2, df = n-k)



tabela_var <- data.frame(
  metoda = c("Bayes", "MNK"),
  
  estymator = c(
    var_bayes,
    var_mnk
  ),
  
  lower = c(
    lower_var,
    lower_mnk_var
  ),
  
  upper = c(
    upper_var,
    upper_mnk_var
  )
)

tabela_var


ggplot(
  tabela_var,
  aes(x = metoda, y = estymator, color = metoda)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.2,
    size = 1) +
  labs(
    title = expression(
      paste("Porównanie wariancji: Bayes vs MNK")
    ),
    x = "",
    y = expression(sigma^2)) +
  scale_color_manual(
    values = c(
      "Bayes" = "red",
      "MNK" = "turquoise")) +
  theme_minimal() +
  theme(legend.position = "none")




# ---------------------------------- Rozkłady predykcyjne ----------------------------------

X_test <- model.matrix(
  lm(y ~ x1 + x2 + x3 + x4 + x5,
     data = test)
)

y_test <- test$y


S_post <- nrow(wyniki_gibbs2)
n_test <- nrow(X_test)

y_pred_samples <- matrix(
  NA,
  nrow = S_post,
  ncol = n_test
)


for(s in 1:S_post)
{
  beta_s <- as.numeric(
    wyniki_gibbs2[s, c("beta0","beta1","beta2","beta3","beta4","beta5")]
  )
  
  y_pred_samples[s, ] <- X_test %*% beta_s
}


y_pred_bayes <- colMeans(y_pred_samples)


hpdi_pred <- t(
  apply(
    y_pred_samples,
    2,
    get_hpdi
  )
)

lower_pred <- hpdi_pred[,1]
upper_pred <- hpdi_pred[,2]


pred_mnk <- predict(
  model1,
  newdata = test,
  interval = "prediction",
  level = 0.95
)


wyniki_pred <- data.frame(
  y_true = y_test,
  bayes = y_pred_bayes,
  bayes_lower = lower_pred,
  bayes_upper = upper_pred,
  mnk = pred_mnk[, "fit"],
  mnk_lower = pred_mnk[, "lwr"],
  mnk_upper = pred_mnk[, "upr"]
)

wyniki_pred



ggplot(
  wyniki_pred,
  aes(x = y_true)) +
  geom_point(
    aes(y = bayes),
    color = "blue",
    alpha = 0.6) +
  geom_point(
    aes(y = mnk),
    color = "red",
    alpha = 0.6) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed") +
  labs(
    title = "Predykcje: Bayes vs MNK",
    x = "Wartości rzeczywiste",
    y = "Predykcje") +
  theme_minimal()



set.seed(123)

obs <- sample(1:n_test, 3)
obs


plot_pred_dist <- function(i)
{
  draws <- y_pred_samples[, i]
  pred_density <- density(draws)
  hpdi_i <- get_hpdi(draws)
  
  df_plot <- data.frame(
    x = pred_density$x,
    y = pred_density$y
  )
  
  ggplot(
    df_plot,
    aes(x = x, y = y)) +
    geom_line(
      color = "blue",
      size = 1) +
    geom_vline(
      xintercept = hpdi_i[1],
      linetype = "dashed",
      color = "blue") +
    geom_vline(
      xintercept = hpdi_i[2],
      linetype = "dashed",
      color = "blue") +
    geom_vline(
      xintercept = y_pred_bayes[i],
      color = "blue",
      size = 1) +
    geom_vline(
      xintercept = pred_mnk[i, "fit"],
      color = "red",
      size = 1) +
    geom_vline(
      xintercept = pred_mnk[i, "lwr"],
      linetype = "dashed",
      color = "red") +
    geom_vline(
      xintercept = pred_mnk[i, "upr"],
      linetype = "dashed",
      color = "red") +
    geom_vline(
      xintercept = y_test[i],
      color = "black",
      size = 1) +
    labs(
      title = paste("Rozkład predykcyjny — obserwacja", i),
      subtitle = "Blue = Bayes, Red = MNK, Black = prawdziwe y",
      x = "y",
      y = "gęstość") +
    theme_minimal()
}


plot_pred_dist(obs[1])
plot_pred_dist(obs[2])
plot_pred_dist(obs[3])



rmse_bayes <- sqrt(
  mean((y_test - y_pred_bayes)^2)
)

rmse_mnk <- sqrt(
  mean((y_test - pred_mnk[, "fit"])^2)
)

mae_bayes <- mean(
  abs(y_test - y_pred_bayes)
)

mae_mnk <- mean(
  abs(y_test - pred_mnk[, "fit"])
)

porownanie_bledow <- data.frame(
  metoda = c("Bayes", "MNK"),
  RMSE = c(
    rmse_bayes,
    rmse_mnk
  ),
  MAE = c(
    mae_bayes,
    mae_mnk
  )
)

porownanie_bledow




# ---------------------------------- Istotność wybranej zmiennej (x4) ----------------------------------

beta4_draws <- wyniki_gibbs2$beta4

p_beta4_gt0 <- mean(beta4_draws > 0)
p_beta4_lt0 <- mean(beta4_draws < 0)

wyniki_beta4 <- data.frame(
  parametr = "beta4",
  P_beta_gt_0 = p_beta4_gt0,
  P_beta_lt_0 = p_beta4_lt0
)

wyniki_beta4


t_test_x4 <- summary(model1)$coefficients["x4", ]


porownanie_istotnosci <- data.frame(
  zmienna = "x4",
  
  P_beta_gt_0 = p_beta4_gt0,
  P_beta_lt_0 = p_beta4_lt0,
  
  estimate_MNK = t_test_x4["Estimate"],
  p_value_MNK = t_test_x4["Pr(>|t|)"]
)

porownanie_istotnosci



