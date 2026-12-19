# Test 12: ¿coeficientes AR(1) (o intercepto) periódicos en X1, X2, X4, X5?
# Búsqueda en rejilla de periodo y fase (onda cuadrada y seno) y comparación con una nula
# simulada (AR(1) constante, misma longitud y varianza) para corregir la búsqueda múltiple.
source("tests/harness.R")
X <- XALL; n <- nrow(X); tt <- 2:n
grid_gain <- function(y, x, type = c("phi", "c")) {
  base <- sum(lm.fit(cbind(1, x), y)$residuals^2); best <- 0; arg <- c(NA, NA, NA)
  for (P in seq(40, 300, by = 4)) for (ph in seq(0, P - 1, by = max(1, P / 24))) {
    for (sh in c("sq", "sin")) {
      s <- sin(2 * pi * (tt - ph) / P); if (sh == "sq") s <- sign(s)
      Zs <- if (type == "phi") cbind(1, x, x * s) else cbind(1, x, s)
      g <- 1 - sum(lm.fit(Zs, y)$residuals^2) / base
      if (g > best) { best <- g; arg <- c(P, ph, sh) } } }
  list(gain = best, arg = arg)
}
set.seed(1)
for (j in c(3, 1, 2, 4, 5)) {
  y <- X[2:n, j]; x <- X[1:(n - 1), j]
  f0 <- lm(y ~ x); phi0 <- coef(f0)[2]; sd0 <- sd(resid(f0))
  for (type in c("phi", "c")) {
    obs <- grid_gain(y, x, type)
    null <- replicate(if (j == 3) 5 else 30, { e <- rnorm(n, 0, sd0); z <- numeric(n); for (t in 2:n) z[t] <- phi0 * z[t - 1] + e[t]
      grid_gain(z[2:n], z[1:(n - 1)], type)$gain })
    cat(sprintf("X%d %-3s ganancia R2=%.4f (P=%s fase=%s %s)  nula: media=%.4f p95=%.4f  p-valor=%.2f\n", j, type, obs$gain,
                obs$arg[1], obs$arg[2], obs$arg[3], mean(null), quantile(null, .95), mean(null >= obs$gain)))
  }
}
