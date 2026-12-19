# Test 20: distribución de la rentabilidad acumulada a 120 días bajo el proceso ajustado
# (VAR(1) + X3 con régimen periódico + X4 GARCH(1,1)) para una estrategia que CONOCE las medias
# y covarianzas condicionales verdaderas (cota superior de cualquier estrategia basada en predicción).
source("tests/harness.R")
X <- XALL; n <- nrow(X)
cortes <- c(87, 168, 251, 336); s3 <- rep(1, n); for (k in seq_along(cortes)) s3[cortes[k]:n] <- ifelse(k %% 2 == 1, -1, 1)
Z <- cbind(1, X[1:(n - 1), ], X[1:(n - 1), 3] * s3[2:n]); Y <- X[2:n, ]
B <- matrix(0, 7, 5); for (j in 1:5) { cols <- if (j == 3) c(1, 4, 7) else 1:6
  B[cols, j] <- solve(crossprod(Z[, cols]), crossprod(Z[, cols], Y[, j])) }
E <- Y - Z %*% B; R <- cor(E); sdv <- apply(E, 2, sd)
gp <- c(6e-05, 0.0595, 0.9165)
sim_path <- function(H = 120, start_t = 378, x0 = X[378, ], h0 = sdv[4]^2) {
  x <- x0; h <- h0; out <- matrix(0, H, 5); mus <- matrix(0, H, 5); Ss <- array(0, c(5, 5, H)); e4 <- 0
  L <- chol(R)
  for (k in 1:H) {
    t <- start_t + k; s <- if (((t - 84) %/% 83.25) %% 2 == 0) -1 else 1   # periodo 166.5, cambio en ~84+83.25k
    mu <- drop(c(1, x, x[3] * s) %*% B); sd_t <- sdv; sd_t[4] <- sqrt(h)
    Sg <- diag(sd_t) %*% R %*% diag(sd_t)
    eps <- drop(rnorm(5) %*% L) * sd_t
    x <- mu + eps; out[k, ] <- x; mus[k, ] <- mu; Ss[, , k] <- Sg
    h <- gp[1] + gp[2] * eps[4]^2 + gp[3] * h
  }
  list(X = out, mu = mus, S = Ss)
}
set.seed(123)
nsim <- 1000
res <- do.call(rbind, mclapply(1:nsim, function(i) {
  p <- sim_path(); P <- list(mu = p$mu, S = p$S, X = p$X)
  c(g0 = cumret(weights_ts(P, function(m, S) alpha_mv(m, S, 0)), P$X),
    g1 = cumret(weights_ts(P, function(m, S) alpha_mv(m, S, 1)), P$X),
    g2 = cumret(weights_ts(P, function(m, S) alpha_mv(m, S, 2)), P$X),
    g30 = cumret(weights_ts(P, function(m, S) alpha_mv(m, S, 30)), P$X),
    oracle = prod(1 + apply(P$X, 1, max)) - 1)
}, mc.cores = 8))
cat("Simulaciones:", nsim, " (estrategia con medias/covarianzas VERDADERAS)\n")
print(round(t(apply(res, 2, function(v) c(media = mean(v), q05 = quantile(v, .05), q25 = quantile(v, .25), mediana = median(v),
  q75 = quantile(v, .75), q95 = quantile(v, .95), P_mayor_1.11 = mean(v > 1.11), P_mayor_2.5 = mean(v > 2.5)))), 3))
saveRDS(res, "tests/t20_sim.rds")
