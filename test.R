library(quantmod)
library(ggplot2)
getSymbols("AAPL", src = "yahoo", from = "2020-01-01", to = "2024-01-01")


Apple_monthly = to.monthly(AAPL)

prezzo_ts = ts(as.numeric(Apple_monthly$AAPL.Adjusted), frequency = 12)
prezzo_mensile <- ts(as.numeric(Apple_monthly$AAPL.Adjusted), 
                     frequency = 12, 
                     start = c(2020, 1))
ottimizzazione_vera <- ottimizza_holt_out_of_sample(prezzo_ts, s = 12, mesi_test = 12)


print(ottimizzazione_vera$ParametriOttimali)

# 2. Genera il modello finale usando i parametri robusti trovati
alpha_opt <- ottimizzazione_vera$ParametriOttimali["alpha"]
beta_opt  <- ottimizzazione_vera$ParametriOttimali["beta"]
gamma_opt <- ottimizzazione_vera$ParametriOttimali["gamma"]

modello_finale <- Holt(serie = prezzo_ts, 
                       alpha = alpha_opt, 
                       beta = beta_opt, 
                       gamma = gamma_opt, 
                       s = 12, 
                       passi_futuri = 12)
limite_y <- range(c(prezzo_ts, modello_finale$Storiche, modello_finale$Future), na.rm = TRUE)
limite_y[2] <- limite_y[2] * 1.2 

# 2. Plottiamo con la nuova scala Y che dà respiro al grafico
plot(1:n, prezzo_ts, 
     type = "l", 
     col = "black", 
     lwd = 2,
     xlim = c(1, n + passi), 
     ylim = limite_y,
     main = "Previsione HW Custom su AAPL",
     xlab = "Periodi (Mesi)", 
     ylab = "Prezzo Adjusted ($)")

# 3. Aggiungiamo le linee storiche e future
lines(1:n, modello_finale$Storiche, col = "blue", lwd = 2, lty = 2)
lines((n + 1):(n + passi), modello_finale$Future, col = "red", lwd = 2)

# 4. Linea divisoria tra passato e futuro
abline(v = n, col = "darkgray", lty = 3, lwd = 2)

# 5. Legenda rimpicciolita e pulita
legend("topleft", 
       legend = c("Prezzo Reale", "Fitted Value (Modello)", "Previsione"),
       col = c("black", "blue", "red"), 
       lty = c(1, 2, 1), 
       lwd = 2, 
       bty = "n",   # Toglie il bordo fastidioso
       cex = 0.8)
modello_auto <- hw(prezzo_mensile, h = 12, seasonal = "multiplicative")
summary(modello_auto)
autoplot(modello_auto) +
  ggtitle("Previsione Holt-Winters su AAPL") +
  ylab("Prezzo Adjusted ($)") +
  xlab("Anno") +
  theme_minimal()

par(mfrow = c(2,1))
acf(prezzo_mensile, main = "ACF", lag.max = 20)
pacf(prezzo_mensile, main = "PACF", lag.max = 20)

#AR
diff_ap = diff(prezzo_mensile)
acf(diff_ap, main = "ACF", lag.max = 20)
pacf(diff_ap, main = "PACF", lag.max = 20)
modello_1 = arima(prezzo_mensile, order = c(1,1,0))
modello_2 = arima(prezzo_mensile, order = c(2,1,0))
modello_3 = arima(prezzo_mensile, order = c(0,1,0))
AIC(modello_1, modello_2, modello_3)
BIC(modello_1, modello_2, modello_3)
#scelgo modello_3

res = na.omit(residuals(modello_1))
rho = acf(res, lag.max = 10, plot = FALSE)$acf[-1]
n = length(res)

k = 1:10
sommatoria = (rho^2)/(n-k)
Q = n*(n+2)*sum(sommatoria)
gradi_libertà = 10 -1
p_value = 1- pchisq(Q, df = gradi_libertà)
cat("p_value" = p_value, "\n")
