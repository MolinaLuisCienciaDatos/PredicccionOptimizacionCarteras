# Test 10: búsqueda de estructura remanente en los residuos del modelo VAR(1) + régimen X3
# (ajustado con 1:258 y residuos evaluados en 1:258 y 259:378 por separado).
source("tests/harness.R")
X <- XALL; n <- nrow(X)
cortes <- c(87, 168, 251, 336)
s <- rep(1, n); for (k in seq_along(cortes)) s[cortes[k]:n] <- ifelse(k %% 2 == 1, -1, 1)
Z <- cbind(1, X[1:(n - 1), ], X[1:(n - 1), 3] * s[2:n]); Y <- X[2:n, ]
B <- matrix(0, 7, 5)
for (j in 1:5) { cols <- if (j == 3) c(1, 4, 7) else 1:6
  B[cols, j] <- solve(crossprod(Z[1:377, cols]), crossprod(Z[1:377, cols], Y[1:377, j])) }
E <- rbind(NA, Y - Z %*% B)   # E[t,] residuo del día t
tr <- 3:258; va <- 259:378
cat("1) ACF de residuos (lags 1..30) con |rho| > 2/sqrt(n) en toda la muestra:\n")
for (j in 1:5) { a <- acf(E[2:n, j], 30, plot = FALSE)$acf[-1]; sig <- which(abs(a) > 2 / sqrt(n - 1))
  cat(sprintf("  X%d: %s\n", j, paste(sprintf("%d(%.2f)", sig, a[sig]), collapse = " "))) }
cat("2) ACF de residuos^2 (lags 1..10), toda la muestra:\n")
for (j in 1:5) { a <- acf(E[2:n, j]^2, 10, plot = FALSE)$acf[-1]
  cat(sprintf("  X%d: %s  LBp=%.3f\n", j, paste(sprintf("%.2f", a), collapse = " "), Box.test(E[2:n, j]^2, 10, "Ljung")$p.value)) }
cat("3) Correlación residuo_t (fila) con transformaciones no lineales de X_{t-1} (columna), t-stat aprox:\n")
feats <- list(sq = X^2, abs = abs(X), pos = pmax(X, 0), sgn = sign(X), lag2 = rbind(NA, X[-n, ]), lag3 = rbind(NA, NA, X[-c(n - 1, n), ]))
for (nm in names(feats)) {
  F <- rbind(NA, feats[[nm]][-n, ])   # F[t,] = f(X_{t-1})
  tab <- sapply(1:5, function(k) sapply(1:5, function(j) { ok <- complete.cases(E[, j], F[, k]); cor(E[ok, j], F[ok, k]) * sqrt(sum(ok)) }))
  dimnames(tab) <- list(paste0("e", 1:5), paste0(nm, 1:5))
  big <- which(abs(tab) > 2.5, arr.ind = TRUE)
  if (nrow(big)) cat(sprintf("  %s: %s\n", nm, paste(sprintf("%s~%s(%.1f)", rownames(tab)[big[, 1]], colnames(tab)[big[, 2]], tab[big]), collapse = " ")))
}
cat("4) Residuos por día de la semana (media, t):\n")
dow <- factor(weekdays(as.Date(.datos$fecha)))
for (j in 1:5) { a <- anova(lm(E[, j] ~ dow)); cat(sprintf("  X%d F-p=%.3f\n", j, a$`Pr(>F)`[1])) }
cat("5) Residuos frente a interacciones X_{t-1,i}*X_{t-1,k}:\n")
for (j in 1:5) for (i in 1:5) for (k in i:5) {
  f <- c(NA, (X[-n, i] * X[-n, k])); ok <- complete.cases(E[, j], f)
  tt <- cor(E[ok, j], f[ok]) * sqrt(sum(ok)); if (abs(tt) > 3) cat(sprintf("  e%d ~ X%d*X%d  t=%.1f\n", j, i, k, tt)) }
cat("6) Residuos frente a medias móviles pasadas (5, 10, 20 días) de cada activo:\n")
for (w in c(5, 10, 20)) {
  MA <- stats::filter(X, rep(1 / w, w), sides = 1); MA <- rbind(NA, MA[-n, ])
  for (j in 1:5) for (k in 1:5) { ok <- complete.cases(E[, j], MA[, k]); tt <- cor(E[ok, j], MA[ok, k]) * sqrt(sum(ok))
    if (abs(tt) > 2.5) cat(sprintf("  w=%d e%d ~ MA(X%d) t=%.1f\n", w, j, k, tt)) } }
