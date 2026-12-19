# Test 19: cota superior "trampa" con VAR(1) de coeficientes locales bidireccionales
# (kernel gaussiano, dejando fuera el día t). Usa el futuro: solo mide cuánta señal de tipo
# "coeficientes que varían suavemente" existe. X3 con su régimen conocido (signo) como regresor extra.
source("tests/harness.R")
X <- XALL; n <- nrow(X)
cortes <- c(87, 168, 251, 336); s3 <- rep(1, n); for (k in seq_along(cortes)) s3[cortes[k]:n] <- ifelse(k %% 2 == 1, -1, 1)
Z <- cbind(1, X[1:(n - 1), ], X[1:(n - 1), 3] * s3[2:n]); Y <- X[2:n, ]; tt <- 2:n
for (bw in c(10, 20, 40, 80)) {
  mu <- t(sapply(259:378, function(t) {
    w <- dnorm((tt - t) / bw); w[tt == t] <- 0
    sapply(1:5, function(j) { cols <- if (j == 3) c(1, 4, 7) else 1:6
      b <- solve(crossprod(Z[, cols] * w, Z[, cols]) + diag(1e-10, length(cols)), crossprod(Z[, cols] * w, Y[, j])); sum(Z[t - 1, cols] * b) }) }))
  P <- list(mu = mu, S = array(cov(Y - Z %*% solve(crossprod(Z), crossprod(Z, Y))), c(5, 5, 120)), X = X[259:378, ])
  cat(sprintf("bw=%d  cumret g=0,.5,1,2,5,10,30,50: %s  corr: %s\n", bw, paste(round(eval_gamma(P), 3), collapse = " "), paste(round(pred_metrics(P)["corr", ], 3), collapse = " ")))
}
