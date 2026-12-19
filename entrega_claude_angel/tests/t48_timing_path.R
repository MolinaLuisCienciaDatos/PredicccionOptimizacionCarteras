# Test 48: tiempo de un camino del banco con la entrega final (predicción + 3 optimizadores).
source("tests/sim_bench.R")
ent <- new.env(); sys.source("funciones_entrega.R", envir = ent)
set.seed(5); path <- simulate_path()
print(system.time(P <- bench_preds(path, ent$getPred)))
print(system.time(W <- t(sapply(1:120, function(h) ent$getAlphaU(P$mu[h, ], P$S[, , h])))))
print(system.time(W <- t(sapply(1:120, function(h) ent$getAlphaLog(P$mu[h, ], P$S[, , h])))))
print(system.time(for (i in 1:5) ent$.x4_prediccion(path$X[1:450, 4], rep(0.0025, 449))))
print(system.time(for (i in 1:5) ent$.x3_prediccion(path$X[1:450, 3])))
