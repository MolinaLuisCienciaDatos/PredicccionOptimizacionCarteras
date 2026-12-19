# Test 24: cortes en phi de X4 por programación dinámica con MCP (pesos 1/h GARCH), k = 0..5,
# modelo y = c + phi_seg * x (c común no; c y phi por segmento). Se imprimen BIC y phi por segmento.
source("tests/harness.R"); source("tests/lib_pred.R")
X <- XALL; n <- nrow(X); y <- X[2:n, 4]; x <- X[1:(n - 1), 4]; m <- length(y)
r <- ols_pred(y, cbind(1, x), c(1, X[n, 4])); h <- garch_filter(r$res, garch_fit(r$res))[1:m]
w <- 1 / h; yw <- y * sqrt(w); Z <- cbind(1, x) * sqrt(w)
cs <- function(v) c(0, cumsum(v))
S11 <- cs(Z[, 1]^2); S12 <- cs(Z[, 1] * Z[, 2]); S22 <- cs(Z[, 2]^2); S1y <- cs(Z[, 1] * yw); S2y <- cs(Z[, 2] * yw); Syy <- cs(yw^2)
sse <- function(a, b) { A <- matrix(c(S11[b + 1] - S11[a], S12[b + 1] - S12[a], S12[b + 1] - S12[a], S22[b + 1] - S22[a]), 2)
  v <- c(S1y[b + 1] - S1y[a], S2y[b + 1] - S2y[a]); Syy[b + 1] - Syy[a] - sum(v * solve(A, v)) }
coefseg <- function(a, b) { A <- matrix(c(S11[b + 1] - S11[a], S12[b + 1] - S12[a], S12[b + 1] - S12[a], S22[b + 1] - S22[a]), 2)
  solve(A, c(S1y[b + 1] - S1y[a], S2y[b + 1] - S2y[a])) }
minlen <- 25; S <- matrix(Inf, m, m)
for (a in 1:(m - minlen + 1)) for (b in (a + minlen - 1):m) S[a, b] <- sse(a, b)
for (k in 0:5) {
  if (k == 0) { cuts <- c(); tot <- S[1, m] } else {
    D <- matrix(Inf, k + 1, m); arg <- matrix(NA, k + 1, m); D[1, ] <- S[1, ]
    for (s in 2:(k + 1)) for (b in 2:m) { cand <- vapply(1:(b - 1), function(a) D[s - 1, a] + S[a + 1, b], 0); D[s, b] <- min(cand); arg[s, b] <- which.min(cand) }
    cuts <- c(); b <- m; for (s in (k + 1):2) { a <- arg[s, b]; cuts <- c(a, cuts); b <- a }; tot <- D[k + 1, m] }
  segs <- cbind(c(1, cuts + 1), c(cuts, m))
  phis <- apply(segs, 1, function(r) coefseg(r[1], r[2])[2])
  cat(sprintf("k=%d BIC=%.1f cortes(t)=%s  phi=%s  long=%s\n", k, m * log(tot / m) + (3 * k + 2) * log(m),
              paste(cuts + 2, collapse = ","), paste(round(phis, 2), collapse = ","), paste(segs[, 2] - segs[, 1] + 1, collapse = ",")))
}
