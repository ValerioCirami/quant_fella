getSymbols("AMZN", src = "yahoo", from = "2020-01-01", to = "2024-01-01")

amzn = to.monthly(AMZN)

plot(amzn)
