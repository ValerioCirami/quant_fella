getSymbols("AMZN", src = "yahoo", from = "2020-01-01", to = "2024-01-01")

amzn = to.monthly(AMZN)

plot(amzn)

set.seed(123)
S0 <- 100       # Prezzo iniziale sottostante
K  <- 85        # Strike price (es. Put Out-of-the-Money per vedere l'effetto salti)
T_mat <- 0.25   # Scadenza in anni (3 mesi)
r  <- 0.03      # Tasso risk-free (3%)
sigma <- 0.20   # Volatilità della parte continua (20%)

lambda = 1.5
mu_J = -0.15
sigma_J = 0.10

n_sim   <- 500000 # Numero di traiettorie simulate
n_steps <- 63    # Passi temporali (circa 63 giorni di borsa in 3 mesi)
dt      <- T_mat / n_steps

k <- exp(mu_J + 0.5 * sigma_J^2) - 1

S <- matrix(0, nrow = n_steps + 1, ncol = n_sim)
S[1, ] <- S0
for (t in 1:n_steps){
  Z = rnorm(n_sim, mean = 0, sd = 1)
  N_jumps = rpois(n_sim, lambda = lambda * dt)
  jump_size = ifelse(N_jumps > 0, 
                     rnorm(n_sim, mean = N_jumps * mu_J, sd = sqrt(N_jumps)*sigma_J), 0)
  
  drift = (r - lambda * k -0.5 * sigma^2) * dt
  diffusion = sigma * sqrt(dt) * Z
  S[t+1, ] = S[t, ] * exp(drift + diffusion + jump_size)
}
ST = S[n_steps +1, ]

payoff_merton = pmax(K - ST, 0)
prezzo_put_merton = exp(-r * T_mat) * mean(payoff_merton)
print(prezzo_put_merton)
payoff_call_merton = pmax(ST - K, 0)
prezzo_call_merton = exp(-r * T_mat) * mean(payoff_call_merton)

matplot(0:n_steps, S[, 1:100], type = "l", lty = 1, col = rainbow(20, alpha = 0.6),
        xlab = "Giorni", ylab = "Prezzo Sottostante (€)",
        main = "Simulazione Merton Jump-Diffusion")
abline(h = K, col = "black", lwd = 2, lty = 2)
bs_put <- function(S0, K, T_mat, r, sigma) {
  d1 <- (log(S0 / K) + (r + 0.5 * sigma^2) * T_mat) / (sigma * sqrt(T_mat))
  d2 <- d1 - sigma * sqrt(T_mat)
  return(K * exp(-r * T_mat) * pnorm(-d2) - S0 * pnorm(-d1))
}
prezzo_put_bs <- bs_put(S0, K, T_mat, r, sigma)
print(prezzo_put_bs)
print(prezzo_put_merton)
print(prezzo_call_merton)
