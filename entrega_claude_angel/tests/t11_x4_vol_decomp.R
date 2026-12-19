# Test 11: (a) ¿la media de X4 depende de su volatilidad (efecto en media / régimen de crisis)?
# (b) descomposición de la cartera argmax del techo in-sample: qué activos elige y cuánto aporta cada uno.
source("tests/harness.R")
X <- XALL; n <- nrow(X)
cortes <- c(87, 168, 251, 336)
s <- rep(1, n); for (k in seq_along(cortes)) s[cortes[k]:n] <- ifelse(k %% 2 == 1, -1, 1)
Z <- cbind(1, X[1:(n - 1), ], X[1:(n - 1), 3] * s[2:n]); Y <- X[2:n, ]
fitB <- function(rows) { B <- matrix(0, 7, 5)
  for (j in 1:5) { cols <- if (j == 3) c(1, 4, 7) else 1:6
    B[cols, j] <- solve(crossprod(Z[rows, cols]), crossprod(Z[rows, cols], Y[rows, j])) }; B }
B <- fitB(1:377); E <- rbind(NA, Y - Z %*% B)
# (a) EWMA de e4^2 (lambda 0.94) con información hasta t-1
for (lam in c(0.9, 0.94, 0.97)) {
  v <- rep(NA, n); v[2] <- var(E[2:n, 4]); for (t in 3:n) v[t] <- lam * v[t - 1] + (1 - lam) * E[t - 1, 4]^2
  f <- lm(E[3:n, 4] ~ sqrt(v[3:n])); cat(sprintf("lambda=%.2f: e4 ~ sd_ewma  coef=%.3f t=%.2f | ", lam, coef(f)[2], summary(f)$coef[2, 3]))
  f2 <- lm(E[3:n, 4] ~ I(abs(E[2:(n - 1), 4]))); cat(sprintf("e4 ~ |e4_{t-1}| t=%.2f\n", summary(f2)$coef[2, 3]))
}
# GARCH(1,1) de e4 (tseries)
suppressMessages(library(tseries))
g <- garch(E[2:n, 4], order = c(1, 1), trace = FALSE); cat("GARCH(1,1) X4:", round(coef(g), 5), "\n")
for (j in c(1, 2, 3, 5)) { gj <- garch(E[2:n, j], order = c(1, 1), trace = FALSE); cat(sprintf("GARCH(1,1) X%d: %s\n", j, paste(round(coef(gj), 5), collapse = " "))) }
# (b) descomposición argmax en validación
mu <- (Z %*% B)[258:377, ]; R <- X[259:378, ]
pick <- max.col(mu); rr <- R[cbind(1:120, pick)]
cat("\nArgmax in-sample, validación. Veces elegido y log-crecimiento aportado por activo:\n")
print(rbind(veces = tabulate(pick, 5), logcrec = round(sapply(1:5, function(j) sum(log1p(rr[pick == j]))), 3),
            media_real = round(sapply(1:5, function(j) mean(rr[pick == j])), 4), media_pred = round(sapply(1:5, function(j) mean(mu[cbind(1:120, pick)][pick == j])), 4)))
cat("Total:", prod(1 + rr) - 1, "\n")
# oráculo: aporta por activo
best <- max.col(R); cat("Oráculo elige:", tabulate(best, 5), "\n")
