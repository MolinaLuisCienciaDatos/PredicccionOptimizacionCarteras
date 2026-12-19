# Test 08: cortes estructurales (programación dinámica) en AR(1) con intercepto para cada activo,
# y también en la varianza (media constante a trozos de e^2). EDA con toda la muestra.
datos <- read.csv("datos/stock_returns_train.csv")
X <- as.matrix(datos[, paste0("X", 1:5)]); n <- nrow(X)
segfit <- function(y, Z, kmax = 5, minlen = 25) {
  m <- length(y); S <- matrix(Inf, m, m)
  for (a in 1:m) for (b in (a + minlen - 1):m) if (b <= m) {
    i <- a:b; f <- lm.fit(Z[i, , drop = FALSE], y[i]); S[a, b] <- sum(f$residuals^2) }
  out <- list()
  for (k in 0:kmax) {
    if (k == 0) { cuts <- c(); sse <- S[1, m] } else {
      D <- matrix(Inf, k + 1, m); arg <- matrix(NA, k + 1, m); D[1, ] <- S[1, ]
      for (s in 2:(k + 1)) for (b in 2:m) {
        cand <- vapply(1:(b - 1), function(a) D[s - 1, a] + S[a + 1, b], 0)
        D[s, b] <- min(cand); arg[s, b] <- which.min(cand) }
      cuts <- c(); b <- m
      for (s in (k + 1):2) { a <- arg[s, b]; cuts <- c(a, cuts); b <- a }
      sse <- D[k + 1, m] }
    bic <- m * log(sse / m) + ((k + 1) * ncol(Z) + k) * log(m)
    out[[k + 1]] <- list(k = k, cuts = cuts, bic = bic)
  }
  out
}
for (j in c(1, 2, 4, 5)) {
  y <- X[2:n, j]; Z <- cbind(1, X[1:(n - 1), j])
  o <- segfit(y, Z)
  cat(sprintf("\nX%d AR(1) cortes:\n", j))
  for (r in o) cat(sprintf("  k=%d BIC=%.1f cortes=%s\n", r$k, r$bic, paste(r$cuts + 1, collapse = ",")))
  e2 <- resid(lm(y ~ Z - 1))^2
  o2 <- segfit(log(e2 + 1e-8), matrix(1, length(e2), 1))
  cat(sprintf("X%d log(e^2) cortes (varianza):\n", j))
  for (r in o2) cat(sprintf("  k=%d BIC=%.1f cortes=%s\n", r$k, r$bic, paste(r$cuts + 1, collapse = ",")))
}
