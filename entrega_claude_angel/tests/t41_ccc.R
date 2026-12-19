# Test 41: correlación CCC-GARCH (residuos de X4 estandarizados) frente a la actual, en F1/F2.
source("tests/harness.R")
for (f in c("funciones_entrega.R", "tests/funciones_entrega_ccc.R")) {
  env <- new.env(); sys.source(f, envir = env)
  for (fn in names(FOLDS)) { P <- walk_preds(env$getPred, FOLDS[[fn]]["fit"], FOLDS[[fn]]["end"])
    res <- sapply(c("getAlphaMV", "getAlphaLog", "getAlphaU"), function(g) cumret(weights_ts(P, env[[g]]), P$X))
    # NLL gaussiana multivariante media (calidad de la distribución predictiva conjunta)
    nll <- mean(sapply(1:nrow(P$X), function(h) { e <- P$X[h, ] - P$mu[h, ]; S <- P$S[, , h]
      0.5 * (determinant(S)$modulus + sum(e * solve(S, e)) + 5 * log(2 * pi)) }))
    cat(sprintf("%-32s %s: MV=%.3f LOG=%.3f RENT=%.3f  NLL5=%.4f\n", f, fn, res[1], res[2], res[3], nll)) } }
