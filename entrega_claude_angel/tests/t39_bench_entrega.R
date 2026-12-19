# Test 39: la entrega final (funciones_entrega.R, con sus tres optimizadores) en el banco de
# simulación (48 caminos por variante, semilla 21): distribución de la rentabilidad acumulada a
# 120 días y utilidad MV/Log con momentos verdaderos; comparación con entrega2 (su inciso 3 = MV gamma 50).
# (Versión final: incluye la corrección de .duraciones (t44-t47) y la correlación CCC (t41).)
source("tests/sim_bench.R")
ent <- new.env(); sys.source("funciones_entrega.R", envir = ent)
e2 <- new.env(); sys.source("../entrega2/funciones_entrega.R", envir = e2)
for (v in c("D1", "D2")) {
  t0 <- Sys.time()
  M <- run_bench(list(entrega_final = ent$getPred, entrega2 = e2$getPred),
                 list(MV = ent$getAlphaMV, LOG = ent$getAlphaLog, U = ent$getAlphaU, U_e2_g50 = function(m, S) alpha_mv(m, S, 50)), nsim = 48, variante = v, seed = 21)
  saveRDS(M, sprintf("tests/t39_bench_%s.rds", v))
  cat("\n===== Variante", v, " (", round(difftime(Sys.time(), t0, units = "mins"), 1), "min) =====\n")
  print(summ_bench(M), digits = 3)
}
