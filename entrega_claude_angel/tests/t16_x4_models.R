# Test 16: modelos para la media de X4 (walk-forward). R2 (vs 0) y R2 ponderado por vol GARCH.
source("tests/harness.R"); source("tests/lib_pred.R")
X <- XALL
x4_models <- function(Y) {
  n <- nrow(Y); y <- Y[2:n, 4]; x <- Y[1:(n - 1), 4]; tt <- 2:n
  out <- c()
  out["AR1"] <- ols_pred(y, cbind(1, x), c(1, Y[n, 4]))$pred
  out["VAR1"] <- ols_pred(y, cbind(1, Y[1:(n - 1), ]), c(1, Y[n, ]))$pred
  out["AR1_0"] <- ols_pred(y, cbind(x), c(Y[n, 4]))$pred          # sin constante
  e <- y - out["AR1"]; r <- ols_pred(y, cbind(1, x), c(1, Y[n, 4]))
  gp <- garch_fit(r$res); h <- garch_filter(r$res, gp)[1:length(y)]
  out["AR1_wls"] <- ols_pred(y, cbind(1, x), c(1, Y[n, 4]), w = 1 / h)$pred
  out["VAR1_wls"] <- ols_pred(y, cbind(1, Y[1:(n - 1), ]), c(1, Y[n, ]), w = 1 / h)$pred
  for (lam in c(0.99, 0.98)) out[paste0("AR1_rls", lam)] <- ols_pred(y, cbind(1, x), c(1, Y[n, 4]), w = lam^(length(y):1) / h)$pred
  # periodic square wave grid (phi)
  best <- Inf
  for (P in seq(150, 300, by = 4)) for (ph in seq(0, P - 1, by = 4)) {
    s <- sign(sin(2 * pi * (tt - ph) / P)); f <- lm.wfit(cbind(1, x, x * s), y, 1 / h); sse <- sum(f$residuals^2 / h)
    if (sse < best) { best <- sse; bb <- c(P, ph, f$coefficients) } }
  sn <- sign(sin(2 * pi * (n + 1 - bb[2]) / bb[1]))
  out["AR1_per"] <- bb[3] + (bb[4] + bb[5] * sn) * Y[n, 4]
  ms <- tryCatch(ms_ar1(y, x, w = mean(h) / h), error = function(e) NULL)
  if (!is.null(ms)) { pn <- drop(ms$filt[length(y), ] %*% ms$P); out["AR1_ms"] <- sum(pn * (ms$B[1, ] + ms$B[2, ] * Y[n, 4])) } else out["AR1_ms"] <- out["AR1"]
  out["h_next"] <- garch_filter(r$res, gp)[length(y) + 1]
  out
}
for (fn in names(FOLDS)) {
  a <- FOLDS[[fn]]["fit"] + 1; b <- FOLDS[[fn]]["end"]
  out <- do.call(rbind, mclapply(a:b, function(t) x4_models(X[1:(t - 1), ]), mc.cores = 8))
  y <- X[a:b, 4]; h <- out[, "h_next"]
  res <- sapply(setdiff(colnames(out), "h_next"), function(m) c(R2 = 1 - sum((y - out[, m])^2) / sum(y^2),
                 R2w = 1 - sum((y - out[, m])^2 / h) / sum(y^2 / h), corr = cor(y, out[, m])))
  cat(fn, "\n"); print(round(res, 3))
}
