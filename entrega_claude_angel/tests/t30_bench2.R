# Test 30: banco de simulación, ronda 2: tratamiento de X4 (constante / HSMM / mezcla) en D1 y D2.
source("tests/sim_bench.R"); source("tests/lib_pred.R")
pred_funs <- list(v1 = function(a, b) pred_v1(a, b), v2 = function(a, b) pred_v2(a, b),
                  v2_sincal = function(a, b) pred_v2(a, b, x4_cal = FALSE), mix = function(a, b) pred_mix(a, b))
gam <- c(0, 1, 2, 3, 5, 30)
opt_list <- setNames(lapply(gam, function(g) function(m, S) alpha_mv(m, S, g)), paste0("g", gam))
for (v in c("D2", "D1")) {
  t0 <- Sys.time(); M <- run_bench(pred_funs, opt_list, nsim = 48, variante = v, seed = 11)
  saveRDS(M, sprintf("tests/t30_bench_%s.rds", v))
  cat("\n===== Variante", v, " (", round(difftime(Sys.time(), t0, units = "mins"), 1), "min) =====\n")
  print(summ_bench(M), digits = 3)
}
