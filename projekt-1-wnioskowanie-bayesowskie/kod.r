# część 1

library(ggplot2)
library(tidyr)

m <- c(120,140,150,160,180)
sigma <- 20

dane <- c(200,162,158,142,150,128,188,162,178,102,140,140,192,128,148) 

a_priori1 <- 1/25
a_priori2 <- 6/25
a_priori3 <- 9/25
a_priori4 <- 7/25
a_priori5 <- 2/25

tabelka <- data.frame()

for(x in dane)
{
  P1 <- a_priori1 * dnorm(x, mean = 120, sd = sigma)
  P2 <- a_priori2 * dnorm(x, mean = 140, sd = sigma)
  P3 <- a_priori3 * dnorm(x, mean = 150, sd = sigma)
  P4 <- a_priori4 * dnorm(x, mean = 160, sd = sigma)
  P5 <- a_priori5 * dnorm(x, mean = 180, sd = sigma)
  
  P_sum <- P1 + P2 + P3 + P4 + P5
  
  a_post1 <- P1 / P_sum
  a_post2 <- P2 / P_sum
  a_post3 <- P3 / P_sum
  a_post4 <- P4 / P_sum
  a_post5 <- P5 / P_sum
  
  a_priori1 <- a_post1
  a_priori2 <- a_post2
  a_priori3 <- a_post3
  a_priori4 <- a_post4
  a_priori5 <- a_post5
  
  tabelka <- rbind(
    tabelka,
    data.frame(
      x = x,
      m120 = a_priori1,
      m140 = a_priori2,
      m150 = a_priori3,
      m160 = a_priori4,
      m180 = a_priori5
    )
  )
}

tabelka$krok <- 1:nrow(tabelka)

tabelka$bayes_est <- tabelka$m120*120 + tabelka$m140*140 +tabelka$m150*150 +tabelka$m160*160 +
  tabelka$m180*180

tabelka$mnw <- cumsum(dane) / (1:length(dane))

tabelka_long <- pivot_longer(
  tabelka,
  cols = starts_with("m1"),
  names_to = "hipoteza",
  values_to = "prawdopodobienstwo"
)

ggplot(tabelka_long, aes(x = krok, y = prawdopodobienstwo, color = hipoteza)) +
  geom_line(linewidth = 1) +
  labs(title = "Ewolucja rozkładu a posteriori")

bayes_mnw <- data.frame(
  krok = tabelka$krok,
  Bayes = tabelka$bayes_est,
  MNW = tabelka$mnw
)

bayes_mnw_long <- pivot_longer(bayes_mnw, cols = c("Bayes","MNW"),
                            names_to = "typ", values_to = "wartosc")

ggplot(bayes_mnw_long, aes(x = krok, y = wartosc, color = typ)) +
  geom_line(linewidth = 1.2) +
  labs(title = "Bayes vs MNW", y = "Estymator m")



# część 2

library(ggplot2)
library(tidyr)


dane <- c(55,59,55,53,58,55,57,65,65,61,61,62,51,52,53,57,61)

sigma <- 3

mu <- 58
tau <- 3.04

tabelka_B <- data.frame()
mu_vec <- c()
tau_vec <- c()

krok <- 1


for(x in dane)
{
  tau2_n <- 1 / (1/tau^2 + 1/sigma^2)
  tau_n <- sqrt(tau2_n)
  
  mu_n <- tau2_n * (mu/tau^2 + x/sigma^2)

  lower <- mu_n - 1.645 * tau_n
  upper <- mu_n + 1.645 * tau_n
  
  tabelka_B <- rbind(
    tabelka_B,
    data.frame(
      krok = krok,
      x = x,
      mu = mu_n,
      tau = tau_n,
      lower = lower,
      upper = upper
    )
  )
  
  mu <- mu_n
  tau <- tau_n
  
  mu_vec <- c(mu_vec, mu_n)
  tau_vec <- c(tau_vec, tau_n)
  
  krok <- krok + 1
}


tabelka_B$mnw <- cumsum(dane) / (1:length(dane))

ggplot(tabelka_B, aes(x = krok)) +
  geom_line(aes(y = mu, color="Bayes"), linewidth=1.2) +
  geom_line(aes(y = mnw, color="MNW"), linewidth=1.2) +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=0.2) +
  labs(title="Bayes vs MNW + HPDI", y="m")



x_seq <- seq(50, 70, length.out = 300)

df_evo <- data.frame()

for(i in 1:length(mu_vec))
{
  dens <- dnorm(x_seq, mu_vec[i], tau_vec[i])
  
  df_evo <- rbind(df_evo,
                  data.frame(
                    x = x_seq,
                    density = dens,
                    krok = i
                  ))
}

ggplot(df_evo, aes(x = x, y = density, group = krok, color = krok)) +
  geom_line(alpha = 0.6) +
  geom_line(
    data = subset(df_evo, krok == max(krok)),
    aes(x = x, y = density),
    linewidth = 1
  ) +
  labs(title = "Ewolucja rozkładu a posteriori",
       x = "m",
       y = "gęstość")



a_priori <- dnorm(x_seq, 58, 3.04)

a_posteriori <- dnorm(x_seq,
                      tail(mu_vec, 1),
                      tail(tau_vec, 1))

df_plot <- data.frame(
  x = x_seq,
  a_priori = a_priori,
  a_posteriori = a_posteriori
)

df_plot_long <- pivot_longer(df_plot,
                             cols = c("a_priori", "a_posteriori"),
                             names_to = "typ",
                             values_to = "gestosc")

mu_post <- tail(mu_vec, 1)
tau_post <- tail(tau_vec, 1)

hpdi_lower <- mu_post - 1.645 * tau_post
hpdi_upper <- mu_post + 1.645 * tau_post


ggplot(df_plot_long, aes(x = x, y = gestosc, color = typ)) +
  
  annotate("rect",
           xmin = hpdi_lower,
           xmax = hpdi_upper,
           ymin = -Inf,
           ymax = Inf,
           fill = "grey70",
           alpha = 0.4) +
  
  geom_line(linewidth = 1.2) +
  
  geom_vline(xintercept = mu_post,
             linetype = "dashed",
             linewidth = 1,
             color = "black") +
  
  labs(title = "Rozkład a priori vs a posteriori (HPDI + estymator)",
       x = "m",
       y = "gęstość")


ggplot(tabelka_B, aes(x = krok, y = mu)) +
  geom_line(linewidth = 1.2, color = "blue") +
  labs(title = "Ewolucja wartości oczekiwanej rozkładu a posteriori",
       y = "μ_n")

ggplot(tabelka_B, aes(x = krok, y = tau)) +
  geom_line(linewidth = 1.2, color = "darkgreen") +
  labs(title = "Ewolucja odchylenia standardowego rozkładu a posteriori",
       y = "τ_n")