# Test 14: techo in-sample con X3 por régimen + X4 con phi periódico (P=212, fase 35.3) + resto VAR(1).
# Sigue siendo una cota (usa validación para ajustar), no una estrategia.
source("tests/harness.R")
X <- XALL; n <- nrow(X); tt <- 1:n
cortes <- c(87, 168, 251, 336)
s3 <- rep(1, n); for (k in seq_along(cortes)) s3[cortes[k]:n] <- ifelse(k %% 2 == 1, -1, 1)
s4 <- sign(sin(2 * pi * (tt - 35.333) / 212))
Z <- cbind(1, X[1:(n - 1), ], X[1:(n - 1), 3] * s3[2:n], X[1:(n - 1), 4] * s4[2:n]); Y <- X[2:n, ]
specs <- list(A = list(c(1:6), c(1:6), c(1, 4, 7), c(1:6), c(1:6)),     # VAR + X3 régimen
              B = list(c(1:6), c(1:6), c(1, 4, 7), c(1:6, 8), c(1:6)),  # + X4 periódico
              C = list(c(1, 2, 3), c(1, 2, 3), c(1, 4, 7), c(1, 5, 8), c(1, 6)))  # parsimonioso
for (nm in names(specs)) {
  B <- matrix(0, 8, 5)
  for (j in 1:5) { cols <- specs[[nm]][[j]]; B[cols, j] <- solve(crossprod(Z[, cols]), crossprod(Z[, cols], Y[, j])) }
  E <- Y - Z %*% B
  mu <- (Z %*% B)[258:377, ]
  P <- list(mu = mu, S = array(cov(E), c(5, 5, 120)), X = X[259:378, ])
  cat(nm, " cumret g=0,.5,1,2,5,10,30,50:", round(eval_gamma(P), 3), " corr:", round(pred_metrics(P)["corr", ], 3), "\n")
}
