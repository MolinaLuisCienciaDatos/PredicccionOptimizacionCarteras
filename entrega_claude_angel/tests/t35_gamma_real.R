# Test 35: rentabilidad acumulada en F1 y F2 (y log-crecimiento conjunto) frente a gamma,
# con las predicciones de la entrega actual (mezcla en X4).
source("tests/harness.R")
ent <- new.env(); sys.source("funciones_entrega.R", envir = ent)
gam <- c(0, 1, 2, 3, 5, 8, 10, 15, 20, 30, 50)
Ps <- lapply(FOLDS, function(f) walk_preds(ent$getPred, f["fit"], f["end"]))
saveRDS(Ps, "tests/cache_entrega_mix.rds")
tab <- sapply(Ps, function(P) eval_gamma(P, gam)); rownames(tab) <- paste0("g", gam)
tab <- cbind(tab, log_total = log1p(tab[, 1]) + log1p(tab[, 2]))
print(round(tab, 3))
