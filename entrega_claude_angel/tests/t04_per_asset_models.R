# Test 04: calidad predictiva (R2 fuera de muestra, walk-forward a un paso) por activo
# para varios modelos lineales: AR(p), VAR(p), RLS con olvido (lambda) y cruces.
source("tests/harness.R")
X <- XALL; n <- nrow(X)
lagmat <- function(Y, lags) {  # devuelve matriz con columnas Y_{t-l} para filas t
  do.call(cbind, lapply(lags, function(l) rbind(matrix(NA, l, ncol(Y)), Y[1:(nrow(Y) - l), , drop = FALSE])))
}
L1 <- lagmat(X, 1); L2 <- lagmat(X, 2); L3 <- lagmat(X, 3)
colnames(L1) <- paste0("X", 1:5, "_1"); colnames(L2) <- paste0("X", 1:5, "_2"); colnames(L3) <- paste0("X", 1:5, "_3")
# Predicción expanding OLS o RLS ponderado con olvido lambda (lambda = 1: OLS)
wf <- function(y, Z, t0, t1, lambda = 1, ridge = 0) {
  Z <- cbind(1, Z); pred <- rep(NA, t1)
  ok <- which(complete.cases(Z))
  for (t in t0:t1) {
    idx <- ok[ok < t]
    w <- lambda^(t - 1 - idx)
    A <- crossprod(Z[idx, , drop = FALSE] * w, Z[idx, , drop = FALSE]) + diag(c(0, rep(ridge, ncol(Z) - 1)), ncol(Z))
    b <- solve(A, crossprod(Z[idx, , drop = FALSE] * w, y[idx]))
    pred[t] <- sum(Z[t, ] * b)
  }
  pred[t0:t1]
}
r2 <- function(p, y) 1 - sum((y - p)^2) / sum(y^2)  # R2 frente a predicción 0
specs <- list(
  AR1 = function(j) L1[, j, drop = FALSE],
  AR2 = function(j) cbind(L1[, j], L2[, j]),
  AR3 = function(j) cbind(L1[, j], L2[, j], L3[, j]),
  VAR1 = function(j) L1,
  VAR1_ownL2 = function(j) cbind(L1, L2[, j]),
  VAR2 = function(j) cbind(L1, L2)
)
for (lam in c(1, 0.99, 0.98, 0.97, 0.95)) {
  cat("\n===== lambda =", lam, "=====  (R2 vs 0: F1 [139:258] / F2 [259:378])\n")
  tab <- sapply(names(specs), function(s) sapply(1:5, function(j) {
    p <- wf(X[, j], specs[[s]](j), 139, 378, lambda = lam)
    y <- X[139:378, j]
    sprintf("%6.3f/%6.3f", r2(p[1:120], y[1:120]), r2(p[121:240], y[121:240]))
  }))
  rownames(tab) <- paste0("X", 1:5); print(noquote(tab))
}
