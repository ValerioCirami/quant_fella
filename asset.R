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
