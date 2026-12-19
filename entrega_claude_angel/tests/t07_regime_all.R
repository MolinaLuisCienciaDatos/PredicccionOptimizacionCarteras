# Test 07: ¿dependen los demás activos del régimen de X3? Regímenes según los cortes de t06
# (87, 168, 251, 336). VAR(1) por régimen y comparación de BIC. También forma de la
# transición de phi3: onda cuadrada frente a sinusoide.
datos <- read.csv("datos/stock_returns_train.csv")
X <- as.matrix(datos[, paste0("X", 1:5)]); n <- nrow(X)
cortes <- c(87, 168, 251, 336)
reg <- rep(1, n); for (k in seq_along(cortes)) reg[cortes[k]:n] <- ifelse(k %% 2 == 1, 2, 1)
cat("Régimen (1 = phi3 > 0, 2 = phi3 < 0) por tramos:", rle(reg)$lengths, "\n")
y <- X[2:n, ]; Z <- cbind(1, X[1:(n - 1), ]); r <- reg[2:n]
for (j in 1:5) {
  f0 <- lm(y[, j] ~ Z - 1)
  fr <- lm(y[, j] ~ (Z - 1):factor(r))
  cat(sprintf("\nX%d: BIC común=%.1f  BIC por régimen=%.1f\n", j, BIC(f0), BIC(fr)))
  print(round(matrix(coef(fr), ncol = 2, dimnames = list(c("c", paste0("X", 1:5, "_1")), c("R1", "R2"))), 3))
  e <- resid(fr); cat("   sd resid R1/R2:", round(tapply(e, r, sd), 4), "\n")
}
# Forma de phi3(t)
x3 <- X[, 3]; yy <- x3[2:n]; xx <- x3[1:(n - 1)]; tt <- 2:n
sq <- ifelse(reg[2:n] == 1, 1, -1)
f_sq <- lm(yy ~ xx + I(xx * sq))
cat("\nOnda cuadrada: SSE", sum(resid(f_sq)^2), " coef:", round(coef(f_sq), 3), "\n")
best <- c(Inf)
for (P in seq(150, 180, by = 1)) for (ph in seq(0, P - 1, by = 1)) {
  s <- sin(2 * pi * (tt - ph) / P)
  f <- lm.fit(cbind(1, xx, xx * s), yy); sse <- sum(f$residuals^2)
  if (sse < best[1]) best <- c(sse, P, ph, f$coefficients)
}
cat("Sinusoide: SSE", best[1], " P=", best[2], " fase=", best[3], " coef:", round(best[4:6], 3), "\n")
best2 <- c(Inf)
for (P in seq(150, 180, by = 0.5)) for (ph in seq(0, P - 1, by = 0.5)) {
  s <- sign(sin(2 * pi * (tt - ph) / P))
  f <- lm.fit(cbind(1, xx, xx * s), yy); sse <- sum(f$residuals^2)
  if (sse < best2[1]) best2 <- c(sse, P, ph, f$coefficients)
}
cat("Onda cuadrada periódica: SSE", best2[1], " P=", best2[2], " fase=", best2[3], " coef:", round(best2[4:6], 3), "\n")
cat("  -> cambios de signo previstos en t =", round(best2[3] + best2[2] / 2 * (0:6), 1), "\n")
# Ajuste periódico usando solo train (1:258)
best3 <- c(Inf); m <- 257
for (P in seq(150, 180, by = 0.5)) for (ph in seq(0, P - 1, by = 0.5)) {
  s <- sign(sin(2 * pi * (tt[1:m] - ph) / P))
  f <- lm.fit(cbind(1, xx[1:m], xx[1:m] * s), yy[1:m]); sse <- sum(f$residuals^2)
  if (sse < best3[1]) best3 <- c(sse, P, ph, f$coefficients)
}
cat("Solo train: P=", best3[2], " fase=", best3[3], " -> cambios en t =", round(best3[3] + best3[2] / 2 * (0:6), 1), "\n")
