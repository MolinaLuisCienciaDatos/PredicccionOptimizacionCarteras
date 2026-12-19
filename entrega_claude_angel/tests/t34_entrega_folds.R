# Test 34: la entrega (funciones_entrega.R) en los dos pliegues con sus tres optimizadores,
# frente a entrega2. F1: ajuste 1:138, prueba 139:258; F2: ajuste 1:258, prueba 259:378.
source("tests/harness.R")
ent <- new.env(); sys.source("funciones_entrega.R", envir = ent)
e2 <- new.env(); sys.source("../entrega2/funciones_entrega.R", envir = e2)
for (lab in c("entrega_final", "entrega2")) {
  env <- if (lab == "entrega_final") ent else e2
  for (fn in names(FOLDS)) {
    P <- walk_preds(env$getPred, FOLDS[[fn]]["fit"], FOLDS[[fn]]["end"])
    res <- sapply(c("getAlphaMV", "getAlphaLog", "getAlphaU"), function(f) cumret(weights_ts(P, env[[f]]), P$X))
    cat(sprintf("%-13s %s: MV=%.3f LOG=%.3f RENT=%.3f\n", lab, fn, res[1], res[2], res[3]))
  }
}
