# Test 50: el renombrado de variables de funciones_entrega.R no cambia nada.
# Se compara bit a bit (identical) la versión anterior (tests/funciones_entrega_antes_renombrar.R)
# con la actual: predicciones walk-forward de F1 y F2, entrenamientos cortos, 497 filas, y los
# cuatro optimizadores/utilidades en casos aleatorios y en las predicciones reales.
source("tests/harness.R")
antes <- new.env(); sys.source("tests/funciones_entrega_antes_renombrar.R", envir = antes)
ahora <- new.env(); sys.source("funciones_entrega.R", envir = ahora)
fallos <- 0
comprobar <- function(etiqueta, a, b) {
  ok <- identical(a, b)
  if (!ok) { fallos <<- fallos + 1; cat("DIFERENTE:", etiqueta, " máx dif:", max(abs(unlist(a) - unlist(b))), "\n") }
  ok
}
preds <- list()
for (fn in names(FOLDS)) {
  Pa <- walk_preds(antes$getPred, FOLDS[[fn]]["fit"], FOLDS[[fn]]["end"])
  Pb <- walk_preds(ahora$getPred, FOLDS[[fn]]["fit"], FOLDS[[fn]]["end"])
  cat(fn, "predicciones idénticas:", comprobar(paste(fn, "mu"), Pa$mu, Pb$mu) & comprobar(paste(fn, "Sigma"), Pa$S, Pb$S), "\n")
  preds[[fn]] <- Pb
}
datos <- read.csv("datos/stock_returns_train.csv")
for (nn in c(40, 80, 138, 378)) comprobar(paste("getPred", nn), antes$getPred(datos[1:nn, ]), ahora$getPred(datos[1:nn, ]))
Xb <- rbind(as.matrix(datos[, 3:7]), as.matrix(datos[260:378, 3:7]))
comprobar("getPred 497 filas", antes$getPred(Xb[1:378, ], Xb[379:497, ]), ahora$getPred(Xb[1:378, ], Xb[379:497, ]))
comprobar("getPred data.frame vs NULL", antes$getPred(datos[1:300, ], NULL), ahora$getPred(datos[1:300, ], NULL))
cat("getPred en entradas sueltas: comprobado\n")
set.seed(9); n_casos <- 0
casos <- c(lapply(1:300, function(i) { A <- matrix(rnorm(25), 5) * runif(1, 0.001, 0.05)
  list(mu = rnorm(5, 0, 0.01), S = crossprod(A) + diag(runif(5, 1e-6, 1e-4))) }),
  unlist(lapply(preds, function(P) lapply(seq_len(nrow(P$mu)), function(h) list(mu = P$mu[h, ], S = P$S[, , h]))), recursive = FALSE))
for (cs in casos) {
  n_casos <- n_casos + 1
  for (f in c("getAlphaMV", "getAlphaLog", "getAlphaU")) comprobar(paste(f, n_casos), antes[[f]](cs$mu, cs$S), ahora[[f]](cs$mu, cs$S))
  w <- rexp(5); w <- w / sum(w); comprobar(paste("utilidadU", n_casos), antes$utilidadU(w, cs$mu, cs$S), ahora$utilidadU(w, cs$mu, cs$S))
}
cat("Optimizadores comparados en", n_casos, "casos (aleatorios + predicciones reales de F1 y F2)\n")
cat(if (fallos == 0) "RESULTADO: TODO IDÉNTICO\n" else paste("RESULTADO:", fallos, "DIFERENCIAS\n"))
