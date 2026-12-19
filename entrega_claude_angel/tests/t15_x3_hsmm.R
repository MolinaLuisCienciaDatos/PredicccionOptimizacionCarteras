# Test 15: predicción de X3 a un paso con el HSMM (con y sin calendario) frente a entrega2.
source("tests/harness.R"); source("tests/lib_pred.R")
X <- XALL
e2 <- readRDS("tests/cache_entrega2.rds")
for (fn in names(FOLDS)) {
  a <- FOLDS[[fn]]["fit"] + 1; b <- FOLDS[[fn]]["end"]
  out <- do.call(rbind, mclapply(a:b, function(t) {
    r1 <- x3_predict(X[1:(t - 1), 3]); r0 <- x3_predict(X[1:(t - 1), 3], usar_calendario = FALSE)
    c(cal = r1$mu, nocal = r0$mu, p = r1$p_mas, p0 = r0$p_mas, phi = r1$em$phi, Dm = if (length(r1$du$completas)) mean(r1$du$completas) else NA)
  }, mc.cores = 8))
  y <- X[a:b, 3]; r2 <- function(p) 1 - sum((y - p)^2) / sum(y^2)
  cat(sprintf("%s: R2 cal=%.3f nocal=%.3f entrega2=%.3f | corr cal=%.3f nocal=%.3f entrega2=%.3f\n", fn,
              r2(out[, "cal"]), r2(out[, "nocal"]), r2(e2[[fn]]$P$mu[, 3]), cor(out[, "cal"], y), cor(out[, "nocal"], y), cor(e2[[fn]]$P$mu[, 3], y)))
  cat("   P(+) con calendario (cada 5 días):", round(out[seq(1, nrow(out), 5), "p"], 2), "\n")
  cat("   Duración media estimada (cada 10 días):", round(out[seq(1, nrow(out), 10), "Dm"], 1), "\n")
}
