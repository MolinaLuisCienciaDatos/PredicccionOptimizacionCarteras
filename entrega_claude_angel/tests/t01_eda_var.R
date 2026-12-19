# Test 01: EDA. VAR(1)/VAR(2) por MCO con t-estadísticos, en train (1:258) y en todo (1:378).
datos <- read.csv("datos/stock_returns_train.csv")
X <- as.matrix(datos[, paste0("X", 1:5)])
fitvar <- function(Y, p = 1) {
  n <- nrow(Y)
  Z <- cbind(1, do.call(cbind, lapply(1:p, function(k) Y[(p + 1 - k):(n - k), ])))
  colnames(Z) <- c("c", unlist(lapply(1:p, function(k) paste0(colnames(Y), "_l", k))))
  Yt <- Y[(p + 1):n, ]
  B <- solve(crossprod(Z), crossprod(Z, Yt))
  E <- Yt - Z %*% B
  s2 <- colSums(E^2) / (nrow(Z) - ncol(Z))
  se <- sqrt(outer(diag(solve(crossprod(Z))), s2))
  list(B = B, t = B / se, E = E, R2 = 1 - colSums(E^2) / colSums(sweep(Yt, 2, colMeans(Yt))^2))
}
for (rng in list(1:258, 1:378, 259:378)) {
  cat("\n==== Rango", min(rng), "-", max(rng), "====\n")
  f <- fitvar(X[rng, ], 1)
  cat("Coeficientes VAR(1) (columna = ecuación):\n"); print(round(f$B, 3))
  cat("t-stats:\n"); print(round(f$t, 1))
  cat("R2:\n"); print(round(f$R2, 3))
  cat("Correlación residuos:\n"); print(round(cor(f$E), 2))
  cat("SD residuos:\n"); print(round(apply(f$E, 2, sd), 4))
}
cat("\n==== VAR(2) en 1:378, t-stats ====\n")
f2 <- fitvar(X, 2); print(round(f2$t, 1)); print(round(f2$R2, 3))
