# Test 09: techo aproximado. Modelo "correcto" con parámetros ajustados en TODA la muestra
# (in-sample, usa validación: NO es una estrategia válida, solo una cota):
#   VAR(1) para X1, X2, X4, X5; X3 = c + phi * s_t * X3_{t-1} + ... con s_t conocido (cortes t06).
# Se compara con el mismo modelo ajustado solo con 1:258 (parámetros fijos) y regímenes conocidos.
source("tests/harness.R")
X <- XALL; n <- nrow(X)
cortes <- c(87, 168, 251, 336)
s <- rep(1, n); for (k in seq_along(cortes)) s[cortes[k]:n] <- ifelse(k %% 2 == 1, -1, 1)
Z <- cbind(1, X[1:(n - 1), ], X[1:(n - 1), 3] * s[2:n]); Y <- X[2:n, ]
colnames(Z) <- c("c", paste0("X", 1:5, "_1"), "X3s_1")
fitB <- function(rows) {
  B <- matrix(0, 7, 5)
  for (j in 1:5) {
    cols <- if (j == 3) c(1, 4, 7) else 1:6   # X3: AR(1) con signo de régimen (+ cte)
    B[cols, j] <- solve(crossprod(Z[rows, cols]), crossprod(Z[rows, cols], Y[rows, j]))
  }
  E <- Y[rows, ] - Z[rows, ] %*% B
  list(B = B, S = cov(E))
}
evalB <- function(fit, lab) {
  rows <- 258:377   # filas de Z que predicen t = 259:378
  mu <- Z[rows, ] %*% fit$B
  P <- list(mu = mu, S = array(fit$S, c(5, 5, 120)), X = X[259:378, ])
  r <- eval_gamma(P); m <- pred_metrics(P)
  cat(lab, "cumret g=0,.5,1,2,5,10,30,50:", round(r, 3), "\n  corr:", round(m["corr", ], 3), "\n")
}
evalB(fitB(1:377), "IN-SAMPLE (techo)")
evalB(fitB(1:257), "Train-only params, regímenes conocidos")
f <- fitB(1:377); print(round(f$B, 3)); print(round(sqrt(diag(f$S)), 4))
