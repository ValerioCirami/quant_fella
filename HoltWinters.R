######################################################################################################
#HOLT E WINTERS


Holt = function(serie, alpha, beta, gamma, s = 12, passi_futuri=24) {
  
  n = length(serie)
  
  L = numeric(n)        
  T_trend = numeric(n)  
  S = numeric(n)
  
  previsioni_storiche = numeric(n)
  
  L[s] = mean(serie[1:s])
  T_trend[s] = (mean(serie[(s+1):(2*s)]) - mean(serie[1:s])) / s
  
  for(i in 1:s){
    S[i] = serie[i]/L[s]
  }
  
  for (t in (s+1):n) {
    
    L[t]= alpha*(L[t-1] + T_trend[t-1]) + (1 - alpha)*(serie[t]/ S[t-s])
    T_trend[t] = beta*T_trend[t-1] + (1-beta)*(L[t]-L[t-1])
    S[t] = gamma*S[t-s] + (1-gamma)*(serie[t]/L[t])
    
    previsioni_storiche[t] = (L[t-1]+T_trend[t-1]) * S[t-s]
  }
  
  previsioni_future = numeric(passi_futuri)
  
  for (theta in 1:passi_futuri) {
    indice_stagionale = S[n-s + ((theta-1) %% s) +1]
    
    previsioni_future[theta] = (L[n] + T_trend[n] * theta) * indice_stagionale
    
  }
  
  previsioni_storiche[1:s] = NA
  return(list(
    Storiche = previsioni_storiche,
    Future = previsioni_future
  ))
}

ottimizza_holt <- function(serie, s = 12) {
  
  # 1. Definiamo la griglia: testiamo valori da 0.1 a 0.9 con step di 0.1
  griglia <- expand.grid(
    alpha = seq(0.1, 0.9, by = 0.1),
    beta  = seq(0.1, 0.9, by = 0.1),
    gamma = seq(0.1, 0.9, by = 0.1)
  )
  
  # Variabili per tenere traccia del vincitore
  miglior_errore <- Inf
  migliori_parametri <- c(alpha = NA, beta = NA, gamma = NA)
  for (i in 1:nrow(griglia)) {
    a <- griglia$alpha[i]
    b <- griglia$beta[i]
    g <- griglia$gamma[i]
    
    risultato <- Holt(serie = serie, alpha = a, beta = b, gamma = g, s = s, passi_futuri = 1)
    
    # 3. Calcolo dell'errore (RMSE)
    # Calcoliamo la differenza tra i dati reali e le previsioni storiche
    # na.rm = TRUE serve a ignorare i primi 's' valori NA che la tua funzione genera
    errori <- serie - risultato$Storiche
    rmse_attuale <- sqrt(mean(errori^2, na.rm = TRUE))
    
    # 4. Se questo errore è il più basso visto finora, salviamo i parametri
    if (!is.na(rmse_attuale) && rmse_attuale < miglior_errore) {
      miglior_errore <- rmse_attuale
      migliori_parametri <- c(alpha = a, beta = b, gamma = g)
    }
  }
  
  # 5. Restituiamo il risultato finale
  return(list(
    ParametriOttimali = migliori_parametri,
    RMSE_Minimo = miglior_errore
  ))
}
ottimizza_holt_out_of_sample <- function(serie, s = 12, mesi_test = 12) {
  
  n <- length(serie)
  
  # Dividiamo la serie storica in due blocchi
  train <- serie[1:(n - mesi_test)]
  test  <- serie[(n - mesi_test + 1):n]
  
  # Generiamo la griglia di combinazioni (729 combinazioni)
  griglia <- expand.grid(
    alpha = seq(0.1, 0.9, by = 0.1),
    beta  = seq(0.1, 0.9, by = 0.1),
    gamma = seq(0.1, 0.9, by = 0.1)
  )
  
  miglior_errore <- Inf
  migliori_parametri <- c(alpha = NA, beta = NA, gamma = NA)
  
  for (i in 1:nrow(griglia)) {
    a <- griglia$alpha[i]
    b <- griglia$beta[i]
    g <- griglia$gamma[i]
    
    # Gli chiediamo di sputare fuori una previsione FUTURA lunga quanto il TEST SET
    risultato <- Holt(serie = train, alpha = a, beta = b, gamma = g, s = s, passi_futuri = mesi_test)
        errori_test <- test - risultato$Future
    rmse_test <- sqrt(mean(errori_test^2))
    
    # Cerchiamo i parametri che minimizzano l'errore nel FUTURO, non nel passato
    if (!is.na(rmse_test) && rmse_test < miglior_errore) {
      miglior_errore <- rmse_test
      migliori_parametri <- c(alpha = a, beta = b, gamma = g)
    }
  }
  
  return(list(
    ParametriOttimali = migliori_parametri,
    RMSE_Su_Test = miglior_errore
  ))
}
BlackScholes <- function(S, K, r, sigma, Time, type = "call")
{
  d1 <- (log(S / K) + (r + sigma^2 / 2) * Time) / (sigma * sqrt(Time))
  d2 <- d1 - sigma * sqrt(Time)
  
  if (type == "call") {
    prezzo <- S * pnorm(d1) - K * exp(-r * Time) * pnorm(d2)
  } else if (type == "put") {
    prezzo <- K * exp(-r * Time) * pnorm(-d2) - S * pnorm(-d1)
  } else {
    stop('type deve essere "call" o "put"')
  }
  prezzo
}

BlackScholes(308,63, 315,00, 4.49, 9.655, 27)
