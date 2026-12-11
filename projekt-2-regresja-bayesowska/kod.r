library(dplyr)
library(lmtest)
library(car)
library(caret)
library(readxl)
library(gridExtra)
library(ggplot2)
library(invgamma)
library(coda)

dane_poprzednie_badanie <- read.csv("gestosc_bayes.csv",dec = ",", sep = ";")

dane_poprzednie_badanie <- dane_poprzednie_badanie %>%
  mutate(
    y=log(y),
    x2=log(x2),
    x3=log(x3)
  )

model0 <- lm(y ~ x1+x2+x3+x4+x5, data = dane_poprzednie_badanie)

summary(model0)
shapiro.test(model0$residuals)
bptest(model0)



# Parametry rozkładu a priori

beta0 <- coef(model0)
alpha0 <- nrow(dane_poprzednie_badanie) - (length(beta0))
delta0 <- sum((residuals(model0))^2)
X_old <- model.matrix(model0)
duza_sigma0 <- solve(t(X_old) %*% X_old)



# Parametry rozładu a posteriori

dane_nowe_badanie <- read_excel("gestosc_2024.xlsx")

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
shapiro.test(model1$residuals)
bptest(model1)

X_new <- model.matrix(model1)
y_new <- as.matrix(trening$y)

duza_sigma1 <- solve(t(X_new) %*% X_new + solve(duza_sigma0))
beta1 <- duza_sigma1 %*% (t(X_new) %*% y_new + solve(duza_sigma0) %*% beta0)
alpha1 <- alpha0 + nrow(trening)
delta1 <- delta0 + t(y_new) %*% y_new - t(beta1) %*% solve(duza_sigma1) %*% beta1 + t(beta0) %*% solve(duza_sigma0) %*% beta0



# Rozkłady brzegowe

mala_sigma_post <- as.numeric(delta1 / alpha1)
sd_beta_post <- sqrt(diag(mala_sigma_post * duza_sigma1))
st_swob_post <- alpha1

mala_sigma_prior <- as.numeric(delta0 / alpha0)
sd_beta_prior <- sqrt(diag(mala_sigma_prior * duza_sigma0))
st_swob_prior <- alpha0


beta1 <- as.vector(beta1)
names(beta1) <- names(beta0)

wykresy <- list()

for (j in 1:length(beta1)) {
  
  xmin <- min(beta0[j] - 3 * sd_beta_prior[j], beta1[j] - 3 * sd_beta_post[j])
  xmax <- max(beta0[j] + 3 * sd_beta_prior[j], beta1[j] + 3 * sd_beta_post[j])
  
  x_grid <- seq(xmin, xmax, length = 2000)
  
  y_prior <- dt((x_grid - beta0[j]) / sd_beta_prior[j], df = st_swob_prior) / sd_beta_prior[j]
  y_post <- dt((x_grid - beta1[j]) / sd_beta_post[j], df = st_swob_post) / sd_beta_post[j]
  
  df_plot <- data.frame(
    x = rep(x_grid, 2),
    y = c(y_prior, y_post),
    rozklad = factor(rep(c("a priori", "a posteriori"), each = length(x_grid)))
  )
  
  p <- ggplot(df_plot, aes(x = x, y = y, color = rozklad)) +
    geom_line(size = 1) +
    geom_vline(xintercept = beta0[j], linetype = "dashed", color = "blue") +
    geom_vline(xintercept = beta1[j], linetype = "dashed", color = "red") +
    labs(title = paste("Rozkład brzegowy: Beta", j-1),
         x = "wartość",
         y = "gęstość",
         color = "Rozkład") +
    theme_minimal() +
    theme(legend.position = "bottom")
  
  wykresy[[j]] <- p
}

do.call("grid.arrange", c(wykresy, ncol = 2))



shape_prior <- alpha0 / 2
rate_prior <- delta0 / 2
shape_post <- alpha1 / 2
rate_post <- delta1 / 2

E_var_prior <- delta0 / (alpha0 - 2)
E_var_post <- delta1 / (alpha1 - 2)

xmin <- 0.0001
xmax <- max(E_var_prior, E_var_post) * 2

x_grid <- seq(xmin, xmax, length = 2000)

y_prior <- dinvgamma(x_grid, shape = shape_prior, rate = rate_prior)
y_post  <- dinvgamma(x_grid, shape = shape_post, rate = rate_post)

df_plot <- data.frame(
  x = rep(x_grid, 2),
  y = c(y_prior, y_post),
  rozklad = factor(rep(c("a priori", "a posteriori"), each = length(x_grid)))
)

ggplot(df_plot, aes(x = x, y = y, color = rozklad)) +
  geom_line(size = 1) +
  geom_vline(xintercept = E_var_prior, linetype = "dashed", color = "blue") +
  geom_vline(xintercept = E_var_post, linetype = "dashed", color = "red") +
  labs(title = "Rozkład brzegowy parametru wariancji σ²",
       x = "σ²",
       y = "gęstość",
       color = "Rozkład") +
  theme_minimal() +
  scale_color_manual(values = c("a priori" = "turquoise", "a posteriori" = "red")) +
  theme(legend.position = "bottom")



# Estymatory bayesowskie

beta_bayes <- beta1
beta_mnk <- coef(model1)

porownanie_bet <- data.frame(
  MNK = beta_mnk,
  Bayes = beta_bayes
)

print(porownanie_bet)


a <- 0.05

lower <- beta1 - qt(1 - a/2, df = st_swob_post) * sd_beta_post
upper <- beta1 + qt(1 - a/2, df = st_swob_post) * sd_beta_post

istotnosci_beta1 <- data.frame(
  beta_bayes = beta1,
  istotny = ifelse(lower * upper > 0, "TAK", "NIE")
)

istotnosci_beta1


confint_mnk <- confint(model1, level = 0.95)

tabela_porownanie <- data.frame(
  beta_bayes = beta1,
  lower_hpdi = lower,
  upper_hpdi = upper,
  beta_mnk = beta_mnk,
  lower_mnk = confint_mnk[, 1],
  upper_mnk = confint_mnk[, 2]
)

print(tabela_porownanie)



df_plot <- data.frame(
  zmienna = rep(rownames(confint_mnk), 2),
  estymator = c(beta1, beta_mnk),
  lower = c(lower, confint_mnk[, 1]),
  upper = c(upper, confint_mnk[, 2]),
  metoda = rep(c("Bayes", "MNK"), each = length(beta1))
)

ggplot(df_plot, aes(x = metoda, y = estymator, color = metoda)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2) +
  facet_wrap(~ zmienna, scales = "free") +
  labs(title = "Porównanie Bayes vs MNK",
       x = "",
       y = "Wartość") +
  theme_minimal() +
  theme(legend.position = "none")



var_bayes <- as.numeric(delta1 / (alpha1 - 2))
var_mnk <- sum(residuals(model1)^2) / (nrow(trening) - length(beta1))

porownanie_wariancji <- data.frame(
  MNK = var_mnk,
  Bayes = var_bayes
)

porownanie_wariancji


set.seed(123)

samples <- 1 / rgamma(10000, shape = alpha1, rate = delta1)
var_hpdi <- HPDinterval(as.mcmc(samples), prob = 0.95)

lower_var <- var_hpdi[1]
upper_var <- var_hpdi[2]

przedzial_var <- data.frame(
  variance_bayes = var_bayes,
  lower = lower_var,
  upper = upper_var
)

przedzial_var


n <- nrow(trening)
k <- length(beta1)

lower_mnk_var <- (n - k) * var_mnk / qchisq(1 - a/2, df = n - k)
upper_mnk_var <- (n - k) * var_mnk / qchisq(a/2, df = n - k)

tabela_var <- data.frame(
  metoda = c("Bayes", "MNK"),
  estymator = c(var_bayes, var_mnk),
  lower = c(lower_var, lower_mnk_var),
  upper = c(upper_var, upper_mnk_var)
)

tabela_var



ggplot(tabela_var, aes(x = metoda, y = estymator, color = metoda)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, size = 1) +
  labs(title = "Porównanie wariancji: Bayes vs MNK",
       x = "",
       y = "Wariancja") +
  theme_minimal() +
  theme(legend.position = "none")



# Rozkłady predykcyjne dla danych testowych

X_test <- model.matrix(lm(y ~ x1 + x2 + x3 + x4 + x5, data = test))
y_test <- test$y
beta1 <- as.matrix(beta1)
y_pred_bayes <- X_test %*% beta1

pred_var <- numeric(nrow(X_test))

for (i in 1:nrow(X_test)) {
  x_i <- X_test[i, , drop = FALSE]
  pred_var[i] <- (delta1 / alpha1) * (1 + x_i %*% duza_sigma1 %*% t(x_i))
}


lower_pred <- y_pred_bayes - qt(1 - a/2, df = alpha1) * sqrt(pred_var)
upper_pred <- y_pred_bayes + qt(1 - a/2, df = alpha1) * sqrt(pred_var)

pred_mnk <- predict(model1, newdata = test, interval = "prediction", level = 0.95)


wyniki_pred <- data.frame(
  y_true = y_test,
  bayes = y_pred_bayes,
  bayes_lower = lower_pred,
  bayes_upper = upper_pred,
  mnk = pred_mnk[, "fit"],
  mnk_lower = pred_mnk[, "lwr"],
  mnk_upper = pred_mnk[, "upr"]
)



ggplot(wyniki_pred, aes(x = y_true)) +
  geom_point(aes(y = bayes), color = "blue", alpha = 0.6) +
  geom_point(aes(y = mnk), color = "red", alpha = 0.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(title = "Predykcje: Bayes vs MNK",
       x = "Wartości rzeczywiste",
       y = "Predykcje") +
  theme_minimal()



rmse_bayes <- sqrt(mean((y_test - y_pred_bayes)^2))
rmse_mnk <- sqrt(mean((y_test - pred_mnk[, "fit"])^2))

mae_bayes <- mean(abs(y_test - y_pred_bayes))
mae_mnk <- mean(abs(y_test - pred_mnk[, "fit"]))

porownanie_bledow <- data.frame(
  metoda = c("Bayes", "MNK"),
  RMSE = c(rmse_bayes, rmse_mnk),
  MAE = c(mae_bayes, mae_mnk)
)

porownanie_bledow



plot_pred_dist <- function(i) {
  
  mu <- y_pred_bayes[i]
  sigma <- sqrt(pred_var[i])
  df <- alpha1
  
  x_grid <- seq(mu - 4*sigma, mu + 4*sigma, length = 1000)
  y_bayes <- dt((x_grid - mu)/sigma, df = df) / sigma
  
  df_plot <- data.frame(x = x_grid, y = y_bayes)
  
  ggplot(df_plot, aes(x = x, y = y)) +
    geom_line(color = "blue", size = 1) +
    geom_vline(xintercept = lower_pred[i], linetype = "dashed", color = "blue") +
    geom_vline(xintercept = upper_pred[i], linetype = "dashed", color = "blue") +
    geom_vline(xintercept = pred_mnk[i, "fit"], color = "red") +
    geom_vline(xintercept = pred_mnk[i, "lwr"], linetype = "dashed", color = "red") +
    geom_vline(xintercept = pred_mnk[i, "upr"], linetype = "dashed", color = "red") +
    geom_vline(xintercept = y_test[i], color = "black", size = 1) +
    labs(title = paste("Obserwacja", i),
         subtitle = "Blue = Bayes, Red = MNK, Black = prawdziwe y",
         x = "y",
         y = "gęstość") +
    
    theme_minimal()
}

plot_pred_dist(11)
plot_pred_dist(44)
plot_pred_dist(67)

obs <- c(11, 44, 67)

tabela_pred <- data.frame(
  obserwacja = obs,
  y_true = y_test[obs],
  bayes_pred = y_pred_bayes[obs],
  bayes_lower = lower_pred[obs],
  bayes_upper = upper_pred[obs],
  mnk_pred = pred_mnk[obs, "fit"],
  mnk_lower = pred_mnk[obs, "lwr"],
  mnk_upper = pred_mnk[obs, "upr"]
)

tabela_pred



# Porównanie modeli


log_marginal_likelihood <- function(n, Sigma0, Sigma1, alpha0, alpha1, delta0, delta1) {
  
  log_ml <-
    -(n / 2) * log(pi) +
    0.5 * log(det(Sigma1)) -
    0.5 * log(det(Sigma0)) +
    lgamma(alpha1 / 2) -
    lgamma(alpha0 / 2) +
    (alpha0 / 2) * log(delta0) -
    (alpha1 / 2) * log(delta1)
  
  return(log_ml)
}

n <- nrow(trening)


log_ml_full <- log_marginal_likelihood(
  n = n,
  Sigma0 = duza_sigma0,
  Sigma1 = duza_sigma1,
  alpha0 = alpha0,
  alpha1 = alpha1,
  delta0 = delta0,
  delta1 = delta1
)


# Istotność jednej zmiennej (x4)

model_red_1 <- lm(y ~ x1 + x2 + x3 + x5, data = trening)

X_red_1 <- model.matrix(model_red_1)
y_red_1 <- as.matrix(trening$y)

idx_1 <- c(1, 2, 3, 4, 6)

beta0_red_1 <- beta0[idx_1]
Sigma0_red_1 <- duza_sigma0[idx_1, idx_1]
Sigma0_red_1_inv <- solve(Sigma0_red_1)

Sigma1_red_1 <- solve(t(X_red_1) %*% X_red_1 + Sigma0_red_1_inv)

beta1_red_1 <- Sigma1_red_1 %*% (
  t(X_red_1) %*% y_red_1 +
    Sigma0_red_1_inv %*% beta0_red_1
)

alpha1_red_1 <- alpha0 + nrow(X_red_1)

delta1_red_1 <- delta0 +
  t(y_red_1) %*% y_red_1 -
  t(beta1_red_1) %*% solve(Sigma1_red_1) %*% beta1_red_1 +
  t(beta0_red_1) %*% Sigma0_red_1_inv %*% beta0_red_1


log_ml_red_1 <- log_marginal_likelihood(
  n = n,
  Sigma0 = Sigma0_red_1,
  Sigma1 = Sigma1_red_1,
  alpha0 = alpha0,
  alpha1 = alpha1_red_1,
  delta0 = delta0,
  delta1 = delta1_red_1
)

BF_10_x4 <- exp(log_ml_full - log_ml_red_1)
log10_BF_10_x4 <- log10(BF_10_x4)


t_test <- summary(model1)$coefficients["x4", ]

wyniki_x4 <- data.frame(
  zmienna = "x4",
  BF_10 = BF_10_x4,
  log10_BF_10 = log10_BF_10_x4,
  t_stat = t_test["t value"],
  p_value = t_test["Pr(>|t|)"]
)

wyniki_x4



# Łączna istotność dwóch zmiennych (x3 i x4)

model_red_2 <- lm(y ~ x1 + x2 + x5, data = trening)

X_red_2 <- model.matrix(model_red_2)
y_red_2 <- as.matrix(trening$y)

idx_2 <- c(1, 2, 3, 6)

beta0_red_2 <- beta0[idx_2]
Sigma0_red_2 <- duza_sigma0[idx_2, idx_2]
Sigma0_red_2_inv <- solve(Sigma0_red_2)


Sigma1_red_2 <- solve(t(X_red_2) %*% X_red_2 + Sigma0_red_2_inv)

beta1_red_2 <- Sigma1_red_2 %*% (
  t(X_red_2) %*% y_red_2 +
    Sigma0_red_2_inv %*% beta0_red_2
)

alpha1_red_2 <- alpha0 + nrow(X_red_2)

delta1_red_2 <- delta0 +
  t(y_red_2) %*% y_red_2 -
  t(beta1_red_2) %*% solve(Sigma1_red_2) %*% beta1_red_2 +
  t(beta0_red_2) %*% Sigma0_red_2_inv %*% beta0_red_2


log_ml_red_2 <- log_marginal_likelihood(
  n = n,
  Sigma0 = Sigma0_red_2,
  Sigma1 = Sigma1_red_2,
  alpha0 = alpha0,
  alpha1 = alpha1_red_2,
  delta0 = delta0,
  delta1 = delta1_red_2
)

BF_10_joint <- exp(log_ml_full - log_ml_red_2)
log10_BF_10_joint <- log10(BF_10_joint)


anova_res <- anova(model_red_2, model1)

F_stat <- anova_res$F[2]
p_value_F <- anova_res$`Pr(>F)`[2]

wyniki_joint <- data.frame(
  restrykcja = "x3 = 0, x4 = 0",
  BF_10 = BF_10_joint,
  log10_BF_10 = log10_BF_10_joint,
  F_stat = F_stat,
  p_value = p_value_F
)

wyniki_joint

