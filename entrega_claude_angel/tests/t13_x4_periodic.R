# Test 13: X4 con phi periódico (onda cuadrada) frente a nula con errores GARCH(1,1)
# (los errores heterocedásticos inflan la ganancia de la búsqueda en rejilla).
# Se usa MCP ponderado por la varianza GARCH filtrada (más eficiente que MCO).
source("tests/harness.R")
X <- XALL; n <- nrow(X); tt <- 2:n
garch_var <- function(e, om = 6e-05, a = 0.0595, b = 0.9165) { v <- numeric(length(e)); v[1] <- var(e)
  for (t in 2:length(e)) v[t] <- om + a * e[t - 1]^2 + b * v[t - 1]; v }
grid_gain <- function(y, x, w = rep(1, length(y)), Ps = seq(40, 300, by = 4)) {
  base <- sum(w * lm.wfit(cbind(1, x), y, w)$residuals^2); best <- 0; arg <- NULL
  for (P in Ps) for (ph in seq(0, P - 1, by = max(1, P / 24))) {
    s <- sign(sin(2 * pi * (tt - ph) / P)); f <- lm.wfit(cbind(1, x, x * s), y, w)
    g <- 1 - sum(w * f$residuals^2) / base
    if (g > best) { best <- g; arg <- c(P = P, ph = ph, f$coefficients) } }
  list(gain = best, arg = arg)
}
y <- X[2:n, 4]; x <- X[1:(n - 1), 4]
f0 <- lm(y ~ x); e0 <- resid(f0); v <- garch_var(e0)
obs_ols <- grid_gain(y, x); obs_wls <- grid_gain(y, x, 1 / v)
cat("Observado MCO: gan=", round(obs_ols$gain, 4), " arg:", round(obs_ols$arg, 3), "\n")
cat("Observado MCP-GARCH: gan=", round(obs_wls$gain, 4), " arg:", round(obs_wls$arg, 3), "\n")
set.seed(2); phi0 <- coef(f0)[2]
sim <- function() { om <- 6e-05; a <- 0.0595; b <- 0.9165; h <- om / (1 - a - b); z <- numeric(n); e <- 0
  for (t in 2:n) { h <- om + a * e^2 + b * h; e <- sqrt(h) * rnorm(1); z[t] <- phi0 * z[t - 1] + e }; z }
null <- t(replicate(40, { z <- sim(); yy <- z[2:n]; xx <- z[1:(n - 1)]
  vv <- garch_var(resid(lm(yy ~ xx))); c(grid_gain(yy, xx)$gain, grid_gain(yy, xx, 1 / vv)$gain) }))
cat("Nula GARCH MCO: media", round(mean(null[, 1]), 4), " p95", round(quantile(null[, 1], .95), 4), " p-valor", mean(null[, 1] >= obs_ols$gain), "\n")
cat("Nula GARCH MCP: media", round(mean(null[, 2]), 4), " p95", round(quantile(null[, 2], .95), 4), " p-valor", mean(null[, 2] >= obs_wls$gain), "\n")
# Estabilidad: ¿el mismo periodo con solo 1:258?
m <- 257; o_tr <- (function() { yy <- y[1:m]; xx <- x[1:m]; vv <- v[1:m]; tt <<- 2:(m + 1); r <- grid_gain(yy, xx, 1 / vv); tt <<- 2:n; r })()
cat("Solo train (MCP): gan=", round(o_tr$gain, 4), " arg:", round(o_tr$arg, 3), "\n")
