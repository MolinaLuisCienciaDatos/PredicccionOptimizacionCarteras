# Test 02: EDA. Estructura de X3 y X4: regímenes, no linealidades, día de la semana, periodicidades.
datos <- read.csv("datos/stock_returns_train.csv")
X <- as.matrix(datos[, paste0("X", 1:5)])
n <- nrow(X)
# X3: AR(2) en ventanas móviles de 40 días
cat("X3: phi1, phi2 en ventanas de 40 días (cada 20)\n")
for (s in seq(1, n - 40, by = 20)) {
  y <- X[s:(s + 39), 3]
  f <- lm(y[3:40] ~ y[2:39] + y[1:38])
  cat(sprintf("%3d-%3d  c=%7.4f phi1=%6.2f phi2=%6.2f\n", s, s + 39, coef(f)[1], coef(f)[2], coef(f)[3]))
}
cat("\nX4: AR(1) en ventanas móviles de 60 días (cada 20)\n")
for (s in seq(1, n - 60, by = 20)) {
  y <- X[s:(s + 59), 4]
  f <- lm(y[2:60] ~ y[1:59])
  cat(sprintf("%3d-%3d  c=%7.4f phi1=%6.2f sd=%6.4f\n", s, s + 59, coef(f)[1], coef(f)[2], sd(resid(f))))
}
# Día de la semana
dow <- weekdays(as.Date(datos$fecha))
cat("\nMedias por día de la semana:\n"); a <- aggregate(X, list(dow), mean); a[,-1] <- round(a[,-1],4); print(a)
# Rolling mean of X4 and X5 in blocks of 20
cat("\nMedias por bloques de 20 días:\n")
blk <- ceiling(seq_len(n) / 20)
a <- aggregate(X, list(blk), mean); print(round(as.matrix(a),4))
cat("\nSD por bloques de 20 días:\n")
a <- aggregate(X, list(blk), sd); print(round(as.matrix(a),4))
