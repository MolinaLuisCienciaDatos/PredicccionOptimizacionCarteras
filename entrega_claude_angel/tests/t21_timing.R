# Test 21: tiempo por llamada del predictor y prueba rápida del banco de simulación (2 caminos).
source("tests/sim_bench.R"); source("tests/lib_pred.R")
set.seed(5); p <- simulate_path()
print(system.time(for (i in 1:5) pred_v1(p$X[1:378, ], p$X[379:440, ])))
print(system.time(for (i in 1:5) x3_predict(p$X[1:440, 3])))
print(system.time(for (i in 1:5) garch_fit(p$X[1:440, 4])))
cat("Desviaciones típicas simuladas:", round(apply(p$X, 2, sd), 4), " reales:", round(apply(XALL, 2, sd), 4), "\n")
cat("acf X3 sim lag1-4:", round(acf(p$X[, 3], 4, plot = FALSE)$acf[2:5], 2), "\n")
