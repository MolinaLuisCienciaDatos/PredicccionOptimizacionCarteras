# Test 47: efecto de la corrección de .duraciones en las predicciones de X4 de F2 (antes: caché t35).
source("tests/harness.R")
ent <- new.env(); sys.source("funciones_entrega.R", envir = ent)
old <- readRDS("tests/cache_entrega_mix.rds")$F2
new <- walk_preds(ent$getPred, 258, 378)
d <- new$mu[, 4] - old$mu[, 4]
cat("Días con cambio en mu4:", sum(abs(d) > 1e-8), " máx |cambio|:", signif(max(abs(d)), 3), " días:", head(which(abs(d) > 1e-6), 30), "\n")
cat("corr(mu4, x4) antes/después:", round(cor(old$mu[, 4], old$X[, 4]), 3), round(cor(new$mu[, 4], new$X[, 4]), 3), "\n")
for (g in c("getAlphaMV", "getAlphaU")) { Wo <- weights_ts(old, ent[[g]]); Wn <- weights_ts(new, ent[[g]])
  cat(g, ": días con pesos distintos:", sum(rowSums(abs(Wo - Wn)) > 1e-6), "\n") }
saveRDS(list(F2 = new), "tests/cache_entrega_fix.rds")
