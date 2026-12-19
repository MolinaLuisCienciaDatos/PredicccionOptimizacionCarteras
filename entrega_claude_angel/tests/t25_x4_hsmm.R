# Test 25: X4 con HSMM de 2 regímenes de phi (walk-forward F1, F2): R2, corr y P(phi alto).
source("tests/harness.R"); source("tests/lib_pred.R")
X <- XALL
r <- x4_predict(X); cat("Datos completos: B=\n"); print(round(r$B, 3)); cat("duraciones completas:", r$du$completas, " actual:", r$du$actual, " P(alto) mañana:", round(r$p_alto, 3), " mu:", round(r$mu, 4), "\n")
for (fn in names(FOLDS)) {
  a <- FOLDS[[fn]]["fit"] + 1; b <- FOLDS[[fn]]["end"]
  out <- do.call(rbind, mclapply(a:b, function(t) { r <- x4_predict(X[1:(t - 1), ]); r0 <- x4_predict(X[1:(t - 1), ], calendario = FALSE)
    c(mu = r$mu, mu0 = r0$mu, p = r$p_alto, p0 = r0$p_alto, ar1 = ols_pred(X[2:(t - 1), 4], cbind(1, X[1:(t - 2), 4]), c(1, X[t - 1, 4]))$pred) }, mc.cores = 4))
  y <- X[a:b, 4]; r2 <- function(p) 1 - sum((y - p)^2) / sum(y^2)
  cat(sprintf("%s: R2 hsmm=%.3f hmm=%.3f ar1=%.3f | corr hsmm=%.3f hmm=%.3f ar1=%.3f\n", fn, r2(out[, "mu"]), r2(out[, "mu0"]), r2(out[, "ar1"]),
              cor(out[, "mu"], y), cor(out[, "mu0"], y), cor(out[, "ar1"], y)))
  cat("   P(alto) hsmm cada 5 días:", round(out[seq(1, nrow(out), 5), "p"], 2), "\n")
  cat("   P(alto) hmm  cada 5 días:", round(out[seq(1, nrow(out), 5), "p0"], 2), "\n")
}
