# Test 43: log-crecimiento de la estrategia con medias/covarianzas VERDADERAS (gamma 1, 2, 3)
# en los mismos caminos del banco (semilla 11, ronda 2), para medir la distancia al techo.
source("tests/sim_bench.R")
for (v in c("D1", "D2")) {
  set.seed(11); seeds <- sample.int(1e6, 48)
  r <- t(sapply(1:48, function(i) { set.seed(seeds[i]); p <- simulate_path(variante = v); idx <- 379:498
    P <- list(mu = p$MU[idx, ], S = p$S[, , idx], X = p$X[idx, ])
    sapply(c(0, 1, 2, 3, 30), function(g) cumret(weights_ts(P, function(m, S) alpha_mv(m, S, g)), P$X)) }))
  cat(v, " log-crecimiento medio con momentos verdaderos, g = 0,1,2,3,30:", round(colMeans(log1p(r)), 3), " mediana cum:", round(apply(r, 2, median), 2), " P(>2.5):", round(colMeans(r > 2.5), 2), "\n")
}
