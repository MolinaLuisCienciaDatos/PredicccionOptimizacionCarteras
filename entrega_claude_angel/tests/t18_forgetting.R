# Test 18: factor de olvido (RLS ponderado) para X4 y para X1/X2/X5. Criterio: log-crecimiento
# total en F1+F2 (240 días) y rentabilidad acumulada en F2, con gamma = 0, 1, 2, 5, 10.
source("tests/harness.R"); source("tests/lib_pred.R")
pred_v2 <- function(X_train, X_test_past = NULL, lam4 = 0.98, lamO = 1, ordenO = "VAR1") {
  Y <- rbind(a_matriz(X_train), a_matriz(X_test_past)); n <- nrow(Y)
  activos <- paste0("X", 1:5); colnames(Y) <- activos
  Zf <- cbind(1, Y[1:(n - 1), ]); zf <- c(1, Y[n, ]); wO <- lamO^((n - 2):0)
  mu <- numeric(5); E <- matrix(NA, n - 1, 5)
  for (j in c(1, 2, 5)) {
    r <- if (ordenO == "VAR1") ols_pred(Y[2:n, j], Zf, zf, wO) else ols_pred(Y[2:n, j], Zf[, c(1, j + 1)], zf[c(1, j + 1)], wO)
    mu[j] <- r$pred; E[, j] <- r$res }
  r3 <- x3_predict(Y[, 3]); mu[3] <- r3$mu; E[, 3] <- r3$res
  y4 <- Y[2:n, 4]; Z4 <- cbind(1, Y[1:(n - 1), 4]); z4 <- c(1, Y[n, 4])
  r4 <- ols_pred(y4, Z4, z4); gp <- garch_fit(r4$res); h <- garch_filter(r4$res, gp)
  r4 <- ols_pred(y4, Z4, z4, lam4^((n - 2):0) / h[1:(n - 1)]); mu[4] <- r4$pred; E[, 4] <- r4$res
  S <- cov(E); R <- cov2cor(S); s <- sqrt(diag(S)); s[3] <- sqrt(r3$var); s[4] <- sqrt(h[n])
  Sigma <- diag(s) %*% R %*% diag(s); Sigma <- (Sigma + t(Sigma)) / 2; dimnames(Sigma) <- list(activos, activos)
  list(mu_hat = setNames(mu, activos), Sigma_hat = Sigma)
}
gam <- c(0, 1, 2, 5, 10)
res <- list()
for (lam4 in c(1, 0.99, 0.98, 0.97, 0.96, 0.95, 0.93)) for (lamO in c(1, 0.99)) for (oo in c("VAR1", "AR1")) {
  if (lamO == 0.99 && !(lam4 %in% c(0.98, 0.97))) next
  lab <- sprintf("lam4=%.2f lamO=%.2f %s", lam4, lamO, oo)
  P1 <- walk_preds(function(a, b) pred_v2(a, b, lam4, lamO, oo), 138, 258)
  P2 <- walk_preds(function(a, b) pred_v2(a, b, lam4, lamO, oo), 258, 378)
  c1 <- eval_gamma(P1, gam); c2 <- eval_gamma(P2, gam)
  tot <- log1p(c1) + log1p(c2)
  cat(sprintf("%-28s F1: %s | F2: %s | logF1+F2: %s\n", lab, paste(sprintf("%.2f", c1), collapse = " "),
              paste(sprintf("%.2f", c2), collapse = " "), paste(sprintf("%.2f", tot), collapse = " ")))
}
