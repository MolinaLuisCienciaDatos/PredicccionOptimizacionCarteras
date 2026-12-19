# Test 45: corrección de .duraciones (no fundir la primera/última racha). Casos sintéticos,
# efecto en X3/X4 (duraciones detectadas) y diagnóstico de X4 al inicio de F2 tras la corrección.
ent <- new.env(); sys.source("funciones_entrega.R", envir = ent)
mk <- function(runs) { v <- unlist(mapply(function(l, k) rep(k, l), runs, rep(c(1, 0), length.out = length(runs)))); cbind(v, 1 - v) }
cat("B13,A124,B120 ->", ent$.duraciones(mk(c(13, 124, 120)), 15), "(esperado 124)\n")
cat("A10,B3,A100,B50 ->", ent$.duraciones(mk(c(10, 3, 100, 50)), 15), "(esperado vacío: A113 censurada)\n")
cat("A50,B80,A4,B10,A90,B5 ->", ent$.duraciones(mk(c(50, 80, 4, 10, 90, 5)), 15), "(esperado 94,90 tras fundir A4: B94, luego A90)\n")
cat("A85,B81,A83,B85,A43 ->", ent$.duraciones(mk(c(85, 81, 83, 85, 43)), 8), "(esperado 81,83,85)\n")
