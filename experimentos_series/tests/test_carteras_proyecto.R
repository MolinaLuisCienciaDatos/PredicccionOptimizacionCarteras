# Prueba de cartera con los validadores/optimizadores usados en la entrega.
# Ejecutar desde la raíz: Rscript experimentos_series/tests/test_carteras_proyecto.R

source("entrega/eval_funcs.R")
source("entrega/funciones_entrega.R")
source("experimentos_series/evaluacion_carteras.R")

stopifnot(exists("predecir_modelo_proyecto"))
stopifnot(exists("evaluar_carteras_proyecto"))

activos <- paste0("X", 1:5)
set.seed(2026)
train <- matrix(rnorm(80 * 5, sd = 0.01), ncol = 5,
                dimnames = list(NULL, activos))
test <- matrix(rnorm(6 * 5, sd = 0.01), ncol = 5,
               dimnames = list(NULL, activos))

historia_recibida <- list()
predictor <- function(X_train, X_test_past = NULL) {
  historia <- rbind(X_train, X_test_past)
  historia_recibida[[length(historia_recibida) + 1L]] <<- historia
  list(mu_hat = colMeans(historia), Sigma_hat = diag(0.01, 5))
}

pred <- predecir_modelo_proyecto(predictor, train, test)
stopifnot(length(historia_recibida) == nrow(test))
stopifnot(nrow(historia_recibida[[1]]) == nrow(train))
stopifnot(nrow(historia_recibida[[2]]) == nrow(train) + 1L)
stopifnot(identical(historia_recibida[[2]][nrow(train) + 1L, ], test[1, ]))

optimizadores <- list(MV = getAlphaMV, LOG = getAlphaLog, U = getAlphaU)
res <- evaluar_carteras_proyecto(pred, train, test, optimizadores)
stopifnot(identical(names(res$pesos), names(optimizadores)))
stopifnot(all(vapply(res$pesos, getChecks, logical(1))))
stopifnot(all(vapply(res$resumenes, function(x) all(is.finite(x)), logical(1))))
stopifnot(all(vapply(res$retornos_acumulados, is.finite, logical(1))))
stopifnot(identical(dim(res$metricas_prediccion), c(5L, 7L)))
stopifnot(length(res$NLL_multivariante_diaria) == nrow(test))
stopifnot(is.finite(res$NLL_multivariante_media))

for (nombre in names(optimizadores)) {
  retorno_directo <- getRet(res$pesos[[nombre]], test)
  stopifnot(isTRUE(all.equal(unname(retorno_directo),
                             unname(res$retornos_acumulados[[nombre]]))))
}

cat("OK: predicción walk-forward y evaluación con optimizadores del proyecto.\n")
