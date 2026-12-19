# Banco de simulación: proceso generador ajustado a los 378 datos (VAR(1) + X3 con régimen
# periódico +-phi + X4 con errores GARCH(1,1) y, opcionalmente, phi de X4 periódico).
# Permite comparar predictores/optimizadores en muchos periodos de prueba simulados
# (entrenamiento 378 días + prueba 120), con momentos condicionales VERDADEROS conocidos.
source("tests/harness.R")
.fit_dgp <- function() {
  X <- XALL; n <- nrow(X)
  cortes <- c(87, 168, 251, 336); s3 <- rep(1, n); for (k in seq_along(cortes)) s3[cortes[k]:n] <- ifelse(k %% 2 == 1, -1, 1)
  s4 <- sign(sin(2 * pi * ((1:n) - 35.333) / 212))
  Z <- cbind(1, X[1:(n - 1), ], X[1:(n - 1), 3] * s3[2:n], X[1:(n - 1), 4] * s4[2:n]); Y <- X[2:n, ]
  B <- matrix(0, 8, 5); B4 <- matrix(0, 8, 5)
  for (j in 1:5) { cols <- if (j == 3) c(1, 4, 7) else 1:6
    B[cols, j] <- solve(crossprod(Z[, cols]), crossprod(Z[, cols], Y[, j])) }
  B4 <- B; cols <- c(1:6, 8); B4[cols, 4] <- solve(crossprod(Z[, cols]), crossprod(Z[, cols], Y[, 4]))
  E <- Y - Z %*% B
  list(B = B, B4 = B4, R = cor(E), sdv = apply(E, 2, sd), gp = c(6e-05, 0.0595, 0.9165))
}
DGP <- .fit_dgp()

# variante: "D1" (phi X4 constante), "D2" (phi X4 periódico, semiperiodo 106)
simulate_path <- function(N = 498, variante = "D1", burn = 50) {
  d <- DGP; L <- chol(d$R); h <- d$sdv[4]^2
  ph3 <- runif(1, 0, 166.5); ph4 <- runif(1, 0, 212)
  B <- if (variante == "D2") d$B4 else d$B
  x <- rep(0, 5); X <- matrix(0, N, 5); MU <- matrix(0, N, 5); S <- array(0, c(5, 5, N))
  for (t in (1 - burn):N) {
    s3 <- sign(sin(2 * pi * (t - ph3) / 166.5)); s4 <- sign(sin(2 * pi * (t - ph4) / 212))
    mu <- drop(c(1, x, x[3] * s3, x[4] * s4) %*% B)
    sd_t <- d$sdv; sd_t[4] <- sqrt(h)
    eps <- drop(rnorm(5) %*% L) * sd_t
    x <- mu + eps
    if (t >= 1) { X[t, ] <- x; MU[t, ] <- mu; S[, , t] <- diag(sd_t) %*% d$R %*% diag(sd_t) }
    h <- d$gp[1] + d$gp[2] * eps[4]^2 + d$gp[3] * h
  }
  colnames(X) <- paste0("X", 1:5)
  list(X = X, MU = MU, S = S)
}

Umv30 <- function(w, mu, S) sum(w * mu) - 15 * drop(crossprod(w, S %*% w))
Ulog30 <- function(w, mu, S) { a <- 1 + sum(w * mu); log(a) - 30 * drop(crossprod(w, S %*% w)) / (2 * a^2) }

# Evalúa un predictor sobre un camino: devuelve predicciones (mu, S) de los días 379..498
bench_preds <- function(path, pred_fun, n_tr = 378) {
  N <- nrow(path$X); Xtr <- path$X[1:n_tr, ]
  res <- lapply((n_tr + 1):N, function(t) {
    past <- if (t > n_tr + 1) path$X[(n_tr + 1):(t - 1), , drop = FALSE] else path$X[0, , drop = FALSE]
    pr <- pred_fun(Xtr, past); list(mu = as.numeric(pr$mu_hat), S = as.matrix(pr$Sigma_hat)) })
  list(mu = t(sapply(res, `[[`, "mu")), S = array(unlist(lapply(res, `[[`, "S")), c(5, 5, length(res))),
       X = path$X[(n_tr + 1):N, ], MU = path$MU[(n_tr + 1):N, ], ST = path$S[, , (n_tr + 1):N])
}
# Puntúa: rentabilidad acumulada para cada optimizador y utilidades MV/Log medias con momentos verdaderos
score_preds <- function(P, opt_list) {
  out <- c()
  for (nm in names(opt_list)) {
    W <- t(sapply(1:nrow(P$mu), function(h) opt_list[[nm]](P$mu[h, ], P$S[, , h])))
    out[paste0("cum_", nm)] <- prod(1 + rowSums(W * P$X)) - 1
    out[paste0("uMV_", nm)] <- mean(sapply(1:nrow(W), function(h) Umv30(W[h, ], P$MU[h, ], P$ST[, , h])))
    out[paste0("uLog_", nm)] <- mean(sapply(1:nrow(W), function(h) Ulog30(W[h, ], P$MU[h, ], P$ST[, , h])))
  }
  out
}
run_bench <- function(pred_funs, opt_list, nsim = 48, variante = "D1", seed = 1, cores = 8) {
  set.seed(seed); seeds <- sample.int(1e6, nsim)
  rows <- mclapply(seq_len(nsim), function(i) {
    set.seed(seeds[i]); path <- simulate_path(variante = variante)
    unlist(lapply(names(pred_funs), function(pn) {
      s <- score_preds(bench_preds(path, pred_funs[[pn]]), opt_list); names(s) <- paste0(pn, "|", names(s)); s }))
  }, mc.cores = cores)
  do.call(rbind, rows)
}
summ_bench <- function(M) {
  nm <- colnames(M); pred <- sub("\\|.*", "", nm); met <- sub(".*\\|", "", nm)
  cum <- grepl("^cum_", met)
  tab <- data.frame(pred = pred[cum], opt = sub("cum_", "", met[cum]),
    logcum_media = colMeans(log1p(M[, cum, drop = FALSE])),
    cum_mediana = apply(M[, cum, drop = FALSE], 2, median),
    P_2.5 = colMeans(M[, cum, drop = FALSE] > 2.5),
    uMV_x1e4 = colMeans(M[, sub("cum_", "uMV_", nm[cum]), drop = FALSE]) * 1e4,
    uLog_x1e4 = colMeans(M[, sub("cum_", "uLog_", nm[cum]), drop = FALSE]) * 1e4, row.names = NULL)
  tab
}
