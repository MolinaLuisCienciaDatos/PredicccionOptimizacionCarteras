# Test 32: utilidad MV/Log (gamma = 30) con momentos VERDADEROS usando los pesos óptimos
# verdaderos (oráculo) y con pesos iguales, en caminos simulados (D1, D2). Sirve para situar
# las utilidades del banco (x1e4) entre "pesos iguales" y "óptimo inalcanzable".
source("tests/sim_bench.R")
for (v in c("D1", "D2")) {
  set.seed(11); seeds <- sample.int(1e6, 48)
  r <- t(sapply(1:48, function(i) { set.seed(seeds[i]); p <- simulate_path(variante = v); idx <- 379:498
    c(oraculo = mean(sapply(idx, function(t) { w <- alpha_mv(p$MU[t, ], p$S[, , t], 30); Umv30(w, p$MU[t, ], p$S[, , t]) })),
      iguales = mean(sapply(idx, function(t) Umv30(rep(.2, 5), p$MU[t, ], p$S[, , t])))) }))
  cat(v, ": utilidad MV media x1e4 -> oráculo:", round(mean(r[, 1]) * 1e4, 2), " pesos iguales:", round(mean(r[, 2]) * 1e4, 2), "\n")
}
