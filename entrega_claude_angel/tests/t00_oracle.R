# Test 00: cotas de referencia en validación (días 259-378).
# Oráculo: elegir cada día el mejor activo conociendo el rendimiento (inalcanzable).
datos <- read.csv("datos/stock_returns_train.csv")
X <- as.matrix(datos[, paste0("X", 1:5)])
val <- X[259:378, ]
cat("Oráculo (mejor activo cada día):", prod(1 + apply(val, 1, max)) - 1, "\n")
cat("Buy&hold cada activo:\n"); print(apply(val, 2, function(r) prod(1 + r) - 1))
cat("Pesos iguales:", prod(1 + rowMeans(val)) - 1, "\n")
cat("Medias train (1:258):\n"); print(colMeans(X[1:258, ]))
cat("Medias val:\n"); print(colMeans(val))
cat("SD train:\n"); print(apply(X[1:258, ], 2, sd))
cat("Oráculo signo: mejor activo con información del día anterior? -> ver ACF\n")
for (j in 1:5) cat("X", j, " acf1-5:", round(acf(X[, j], 5, plot = FALSE)$acf[2:6], 3), "\n")
cat("Oráculo excluyendo X4:", prod(1 + apply(val[, -4], 1, max)) - 1, "\n")
