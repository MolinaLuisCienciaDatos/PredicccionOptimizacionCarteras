# Test 22: banco de simulación (48 caminos por variante) para comparar predictores y gamma.
source("tests/sim_bench.R"); source("tests/lib_pred.R")
e2 <- new.env(); sys.source("../entrega2/funciones_entrega.R", envir = e2)
pred_funs <- list(
  entrega2 = function(a, b) e2$getPred(a, b),
  v1 = function(a, b) pred_v1(a, b),
  v1_rls98 = function(a, b) pred_v1(a, b, x4 = "AR1_rls", lam4 = 0.98),
  v1_x4cero = function(a, b) pred_v1(a, b, x4 = "cero"))
gam <- c(0, 0.5, 1, 2, 5, 10, 30)
opt_list <- setNames(lapply(gam, function(g) function(m, S) alpha_mv(m, S, g)), paste0("g", gam))
for (v in c("D1", "D2")) {
  t0 <- Sys.time(); M <- run_bench(pred_funs, opt_list, nsim = 48, variante = v)
  saveRDS(M, sprintf("tests/t22_bench_%s.rds", v))
  cat("\n===== Variante", v, " (", round(difftime(Sys.time(), t0, units = "mins"), 1), "min) =====\n")
  print(summ_bench(M), digits = 3)
}
