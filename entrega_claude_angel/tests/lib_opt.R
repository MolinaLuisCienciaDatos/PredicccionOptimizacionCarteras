# Optimizadores en el símplex {w >= 0, sum(w) = 1}. Solo R base.

# QP exacto: min 1/2 w'Qw + q'w en el símplex, enumerando los 2^n - 1 conjuntos de soporte
# (n = 5 -> 31 sistemas KKT de tamaño <= 6). Para Q definida positiva la solución KKT es única.
qp_simplex_exacto <- function(Q, q) {
  n <- length(q); Q <- (Q + t(Q)) / 2
  Q <- Q + diag(1e-12 * max(abs(diag(Q)), 1e-12), n)
  mejor <- NULL; fmejor <- Inf
  for (m in 1:(2^n - 1)) {
    S <- which(bitwAnd(m, 2^(0:(n - 1))) > 0); k <- length(S)
    K <- rbind(cbind(Q[S, S, drop = FALSE], 1), c(rep(1, k), 0))
    sol <- tryCatch(solve(K, c(-q[S], 1)), error = function(e) NULL)
    if (is.null(sol)) next
    wS <- sol[1:k]; nu <- sol[k + 1]
    if (any(wS < -1e-12)) next
    w <- numeric(n); w[S] <- wS
    lam <- drop(Q %*% w) + q + nu                   # multiplicadores de w_j >= 0
    if (k < n && any(lam[-S] < -1e-10)) next
    f <- 0.5 * sum(w * (Q %*% w)) + sum(q * w)
    if (f < fmejor) { fmejor <- f; mejor <- w }
  }
  if (is.null(mejor)) { mejor <- numeric(n); mejor[which.min(q)] <- 1 }
  mejor[mejor < 0] <- 0; mejor / sum(mejor)
}

# SQP para maximizar U(w) en el símplex: subproblema cuadrático exacto + búsqueda lineal Armijo.
# gr y he pueden ser NULL: entonces se usan diferencias centradas sobre U.
sqp_max_simplex <- function(U, w0, gr = NULL, he = NULL, tol = 1e-11, max_iter = 100, h = 1e-5) {
  n <- length(w0); E <- diag(h, n)
  if (is.null(gr)) gr <- function(w) vapply(1:n, function(i) (U(w + E[, i]) - U(w - E[, i])) / (2 * h), 0)
  if (is.null(he)) he <- function(w) { H <- sapply(1:n, function(i) (gr(w + E[, i]) - gr(w - E[, i])) / (2 * h)); (H + t(H)) / 2 }
  w <- w0
  for (k in 1:max_iter) {
    g <- gr(w); H <- -he(w); H <- (H + t(H)) / 2          # minimizamos -U
    ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) <= 1e-10 * max(abs(ev), 1e-12)) H <- H + diag(abs(min(ev)) + 1e-8 * max(abs(ev), 1e-8), n)
    y <- qp_simplex_exacto(H, -g - drop(H %*% w))
    d <- y - w
    if (max(abs(d)) <= tol) break
    a <- 1; f0 <- U(w); pend <- sum(g * d)
    while (U(w + a * d) < f0 + 1e-4 * a * pend && a > 1e-10) a <- a / 2
    w <- w + a * d
    if (abs(U(w) - f0) <= 1e-15 * max(1, abs(f0))) break
  }
  w[w < 0] <- 0; w / sum(w)
}
