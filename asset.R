library(quantmod)

S0      <- 100    # Prezzo attuale dell'azione (€)
mu      <- 0.08   # Rendimento atteso annuo reale (8%)
sigma   <- 0.30   # Volatilità annua continua (30% - titolo vivace)
T_years <- 1

#parametri dei salti
lambda = 1.0
mu_J = -0.10
sigma_J = 0.12

#Parametri operativi
target_price = 120
stop_loss = 80
n_sim = 50000
n_steps = 252
dt = T_years / n_steps

#Montecarlo merton
k = exp(mu_J + 0.5 * sigma_J^2) -1
S = matrix(0, nrow = n_steps +1, ncol = n_sim)
S[1, ] = S0

for (t in 1:n_steps){
  Z = rnorm(n_sim, mean = 0, sd = 1)
  N_jumps = rpois(n_sim, lambda = lambda * dt)
  jump_size= ifelse(N_jumps > 0, rnorm(n_sim, mean = N_jumps * mu_J, sd = sqrt(N_jumps)*sigma_J), 0)
  
  drift = (mu - lambda * k - 0.5 * sigma^2)*dt
  diffusion = sigma * sqrt(dt)*Z
  S[t+1, ] = S[t, ] * exp(drift + diffusion + jump_size)
}
ST = S[n_steps +1, ]
media_ST = mean(ST)
teorico_ST = S0 * exp(mu * T_years)
mediana_ST = median(ST)
ic_90 = quantile(ST, probs = c(0.05, 0.95))

prob_earn = mean(ST > S0) * 100

min = apply(S, 2, min)
prob_stoploss = mean(min <= stop_loss) * 100

cat(sprintf("Prezzo Iniziale (S0):          %.2f €\n", S0))
cat(sprintf("Montante Teorico (S0*e^muT):   %.2f €\n", teorico_ST))
cat(sprintf("Media Simulata (mean ST):      %.2f €\n", media_ST))
cat(sprintf("Mediana Simulata (50° perc.):  %.2f €  <-- Scenario centrale reale\n", mediana_ST))
cat(sprintf("Intervallo di confidenza 90%%:  [%.2f €  -  %.2f €]\n", ic_90[1], ic_90[2]))
cat("---------------------------------------------\n")
cat(sprintf("Probabilità di chiudere in utile (>100€): %.1f%%\n", prob_earn))
cat(sprintf("Probabilità di toccare Stop-Loss (%d€):   %.1f%% (durante l'anno)\n", stop_loss, prob_stoploss))
par(mfrow = c(1,2))
hist(ST, breaks = 80, prob = TRUE, col = "lightblue", border = "white",
     xlim = c(20, 250), main = "Distribuzione Prezzi Futuri a 1 Anno (Merton)",
     xlab = "Prezzo Finale (€)", ylab = "Densità")
abline(v = S0, col = "black", lwd = 2, lty = 2)
abline(v = mediana_ST, col = "darkgreen", lwd = 2)
abline(v = media_ST, col = "red", lwd = 2)
legend("topright", legend = c("Prezzo Oggi (S0)", "Mediana", "Media"),
       col = c("black", "darkgreen", "red"), lwd = 2, lty = c(2, 1, 1))
matplot(0:n_steps, S[, 1:20], type = "l", lty = 1, col = rainbow(20, alpha = 0.6),
        xlab = "Giorni", ylab = "Prezzo Sottostante (€)",
        main = "Simulazione Merton Jump-Diffusion")


#funzione fast

simula_merton <- function(S0 = 100,
                          mu = 0.08,
                          sigma = 0.30,
                          T_years = 1,
                          lambda = 1.0,
                          mu_J = -0.10,
                          sigma_J = 0.12,
                          n_sim = 50000,
                          n_steps = 252,
                          seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  dt <- T_years / n_steps
  k <- exp(mu_J + 0.5 * sigma_J^2) - 1
  drift <- (mu - lambda * k - 0.5 * sigma^2) * dt
  vol_dt <- sigma * sqrt(dt)
  
  S <- matrix(0, nrow = n_steps + 1, ncol = n_sim)
  S[1, ] <- S0
  
  for (t in 1:n_steps) {
    Z <- rnorm(n_sim, mean = 0, sd = 1)
    N_jumps <- rpois(n_sim, lambda = lambda * dt)
    
    jump_size <- numeric(n_sim)
    idx_jumps <- N_jumps > 0
    if (any(idx_jumps)) {
      jump_size[idx_jumps] <- rnorm(
        n = sum(idx_jumps),
        mean = N_jumps[idx_jumps] * mu_J,
        sd = sqrt(N_jumps[idx_jumps]) * sigma_J
      )
    }
    
    S[t + 1, ] <- S[t, ] * exp(drift + vol_dt * Z + jump_size)
  }
  
  return(S)
}
##########################################
#PROVA CON PREZZI STORICI APPLE

getSymbols("AAPL", from = "2020-01-01", to = "2025-11-01", auto.assign = TRUE)
prezzi = as.numeric(Cl(AAPL))
n_sim = 50000
n_steps = 252
dt = T_years / n_steps
#calcolo rendimenti logaritmici
ret = diff(log(prezzi))
dt = 1/252

#separazione diffusione e salti
soglia = 3 * sd(ret)
is_jump = abs(ret - mean(ret)) > soglia

ret_norm = ret[!is_jump]
ret_jump = ret[is_jump]

sigma_stima = sd(ret_norm)/sqrt(dt)
mu_cont = mean(ret_norm)/dt + 0.5 * sigma_stima^2

lambda_stima = sum(is_jump)/(length(ret)*dt)
mu_J_stima = mean(ret_jump)
sigma_J_stima = sd(ret_jump)

k_stima = exp(mu_J_stima + 0.5*sigma_J_stima^2)-1
mu_stima = mu_cont + lambda_stima*k_stima
cat(sprintf("mu (rendimento atteso annuo): %.2f%%\n", mu_stima * 100))
cat(sprintf("sigma (volatilità continua):  %.2f%%\n", sigma_stima * 100))
cat(sprintf("lambda (salti per anno):      %.2f\n",   lambda_stima))
cat(sprintf("mu_J (ampiezza media salto):  %.2f%%\n", mu_J_stima * 100))
cat(sprintf("sigma_J (volatilità salto):   %.2f%%\n", sigma_J_stima * 100))
S0 = tail(prezzi,1)

matrice_S = simula_merton(S0 = S0, mu = mu_stima, sigma = sigma_stima, lambda = lambda_stima, mu_J = mu_J_stima, sigma_J = sigma_J_stima, seed = 42)

ST = matrice_S[n_steps +1, ]
media_ST = mean(ST)
teorico_ST = S0 * exp(mu_stima * 1)
mediana_ST = median(ST)
ic_90 = quantile(ST, probs = c(0.05, 0.95))

prob_earn = mean(ST > S0) * 100
stop_loss = S0*0.80
min = apply(matrice_S, 2, min)
prob_stoploss = mean(min <= stop_loss) * 100
cat(sprintf("Prezzo Iniziale (S0):          %.2f $\n", S0))
cat(sprintf("Media Simulata (mean ST):      %.2f $\n", media_ST))
cat(sprintf("Mediana Simulata (50° perc.):  %.2f $  <-- Scenario centrale reale\n", mediana_ST))
cat(sprintf("Intervallo di confidenza 90%%:  [%.2f $  -  %.2f €]\n", ic_90[1], ic_90[2]))
cat(sprintf("rendimento atteso %1f%%\n", teorico_ST))
cat("---------------------------------------------\n")
cat(sprintf("Probabilità di chiudere in utile (>20$): %.1f%%\n", prob_earn))
cat(sprintf("Probabilità di stop loss: %.1f%%\n", prob_stoploss))
par(mfrow = c(1,2))
hist(ST, breaks = 80, prob = TRUE, col = "lightblue", border = "white",
     xlim = c(80, 800), main = "Distribuzione Prezzi Futuri a 1 Anno (Merton)",
     xlab = "Prezzo Finale ($)", ylab = "Densità")
abline(v = S0, col = "black", lwd = 2, lty = 2)
abline(v = mediana_ST, col = "darkgreen", lwd = 2)
abline(v = media_ST, col = "red", lwd = 2)
#legend("topright", legend = c("Prezzo Oggi (S0)", "Mediana", "Media"),
#       col = c("black", "darkgreen", "red"), lwd = 2, lty = c(2, 1, 1))
matplot(0:n_steps, matrice_S[, 1:50], type = "l", lty = 1, col = rainbow(20, alpha = 0.6),
        xlab = "Giorni", ylab = "Prezzo Sottostante (€)",
        main = "Simulazione Merton Jump-Diffusion")
