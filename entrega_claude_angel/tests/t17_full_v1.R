# Test 17: predictor completo v1 (VAR1 + HSMM X3 + X4 AR1/GARCH) con optimizador MV para varios gamma.
source("tests/harness.R"); source("tests/lib_pred.R")
r <- run_all(function(a, b) pred_v1(a, b), "v1_AR1")
saveRDS(r, "tests/cache_v1.rds")
run_all(function(a, b) pred_v1(a, b, x4 = "cero"), "v1_X4cero")
run_all(function(a, b) pred_v1(a, b, otros = "AR1"), "v1_otrosAR1")
run_all(function(a, b) pred_v1(a, b, x4 = "AR1_rls"), "v1_X4rls")
