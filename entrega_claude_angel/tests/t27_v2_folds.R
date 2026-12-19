# Test 27: predictor v2 (X4 HSMM) en F1/F2 con el optimizador MV para varios gamma.
source("tests/harness.R"); source("tests/lib_pred.R")
r <- run_all(function(a, b) pred_v2(a, b), "v2"); saveRDS(r, "tests/cache_v2.rds")
run_all(function(a, b) pred_v2(a, b, x4_cal = FALSE), "v2_sinCal4")
