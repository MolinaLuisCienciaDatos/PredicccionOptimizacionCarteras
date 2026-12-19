# Infraestructura común de los tests (no forma parte de la entrega).
# - walk_preds(): predicciones a un paso en esquema walk-forward (paralelo).
# - qp_exact(): QP en el símplex por enumeración de conjuntos activos (exacto, n = 5).
# - eval_gamma(): rentabilidad acumulada de la cartera MV con distintos gamma.
suppressMessages(library(parallel))
.datos <- read.csv(if (file.exists("datos/stock_returns_train.csv")) "datos/stock_returns_train.csv" else "../datos/stock_returns_train.csv")
XALL <- as.matrix(.datos[, paste0("X", 1:5)])
FOLDS <- list(F1 = c(fit = 138, end = 258), F2 = c(fit = 258, end = 378))

walk_preds <- function(pred_fun, n_fit, n_end, cores = 8) {
  Xtr <- XALL[1:n_fit, , drop = FALSE]
  res <- mclapply((n_fit + 1):n_end, function(t) {
    past <- if (t > n_fit + 1) XALL[(n_fit + 1):(t - 1), , drop = FALSE] else XALL[0, , drop = FALSE]
    pr <- pred_fun(Xtr, past)
    list(mu = as.numeric(pr$mu_hat), S = as.matrix(pr$Sigma_hat))
  }, mc.cores = cores)
  H <- length(res)
  err <- sapply(res, function(r) inherits(r, "try-error") || is.null(r$mu))
  if (any(err)) stop("Errores en predicción: ", paste(which(err), collapse = ","), " ", as.character(res[[which(err)[1]]]))
  mu <- t(sapply(res, `[[`, "mu")); S <- array(unlist(lapply(res, `[[`, "S")), c(5, 5, H))
  list(mu = mu, S = S, X = XALL[(n_fit + 1):n_end, , drop = FALSE])
}

qp_exact <- function(Q, q) {
  n <- length(q); best <- NULL; bestf <- Inf
  for (m in 1:(2^n - 1)) {
    S <- which(bitwAnd(m, 2^(0:(n - 1))) > 0); k <- length(S)
    K <- rbind(cbind(Q[S, S, drop = FALSE], 1), c(rep(1, k), 0))
    sol <- tryCatch(solve(K, c(-q[S], 1)), error = function(e) NULL)
    if (is.null(sol)) next
    wS <- sol[1:k]; nu <- sol[k + 1]
    if (any(wS < -1e-12)) next
    w <- numeric(n); w[S] <- wS
    lam <- drop(Q %*% w) + q + nu
    if (any(lam[-S] < -1e-10)) next
    f <- 0.5 * sum(w * (Q %*% w)) + sum(q * w)
    if (f < bestf) { bestf <- f; best <- w }
  }
  best[best < 0] <- 0; best / sum(best)
}
alpha_mv <- function(mu, S, gamma) {
  if (gamma == 0) { w <- numeric(5); w[which.max(mu)] <- 1; return(w) }
  qp_exact(gamma * (S + t(S)) / 2, -mu)
}
cumret <- function(W, X) prod(1 + rowSums(W * X)) - 1
weights_ts <- function(P, f) t(sapply(seq_len(nrow(P$mu)), function(h) f(P$mu[h, ], P$S[, , h])))
eval_gamma <- function(P, gammas = c(0, 0.5, 1, 2, 5, 10, 30, 50)) {
  sapply(gammas, function(g) cumret(weights_ts(P, function(m, S) alpha_mv(m, S, g)), P$X))
}
pred_metrics <- function(P) {
  e <- P$X - P$mu
  rbind(RMSE = sqrt(colMeans(e^2)),
        R2oos = 1 - colSums(e^2) / colSums(sweep(P$X, 2, colMeans(P$X))^2),
        corr = sapply(1:5, function(j) cor(P$mu[, j], P$X[, j])))
}
run_all <- function(pred_fun, label, gammas = c(0, 0.5, 1, 2, 5, 10, 30, 50), folds = FOLDS) {
  out <- list()
  for (fn in names(folds)) {
    P <- walk_preds(pred_fun, folds[[fn]]["fit"], folds[[fn]]["end"])
    r <- eval_gamma(P, gammas); names(r) <- paste0("g", gammas)
    cat(sprintf("[%s] %s cumret: %s\n", label, fn, paste(sprintf("%s=%.3f", names(r), r), collapse = " ")))
    m <- pred_metrics(P); colnames(m) <- paste0("X", 1:5)
    cat(sprintf("[%s] %s corr(mu,x): %s\n", label, fn, paste(sprintf("%.3f", m["corr", ]), collapse = " ")))
    out[[fn]] <- list(P = P, cum = r, met = m)
  }
  invisible(out)
}
