# Test 03: predictor de entrega2 y modelos simples, con el optimizador MV para varios gamma.
source("tests/harness.R")
source("../entrega2/funciones_entrega.R")
pred_hist <- function(Xtr, past) { Y <- rbind(Xtr, past); list(mu_hat = colMeans(Y), Sigma_hat = cov(Y)) }
pred_var1 <- function(Xtr, past) prediccion_cartera(Xtr, past, x3 = "none", lambda_X3 = NA, lambda_X4 = NA)
r0 <- run_all(pred_hist, "historica")
r1 <- run_all(pred_var1, "VAR1")
r2 <- run_all(getPred, "entrega2")
saveRDS(r2, "tests/cache_entrega2.rds")
