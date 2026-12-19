# Test 23: depuración del HMM de 2 regímenes para phi de X4 (ms_ar1) con los datos reales 1:378.
source("tests/harness.R"); source("tests/lib_pred.R")
X <- XALL; n <- nrow(X); y <- X[2:n, 4]; x <- X[1:(n - 1), 4]
r <- ols_pred(y, cbind(1, x), c(1, X[n, 4])); gp <- garch_fit(r$res); h <- garch_filter(r$res, gp)[1:(n - 1)]
cat("GARCH X4:", round(gp, 5), "\n")
ms <- tryCatch(ms_ar1(y, x, w = mean(h) / h), error = function(e) { print(e); NULL })
if (!is.null(ms)) { print(round(ms$B, 3)); cat("sig", ms$sig, "\n")
  reg <- ifelse(ms$G[, 1] > 0.5, 1, 2); print(rle(reg)) }
