# Pruebas base R de la infraestructura de evaluación de predictores.
# Ejecutar desde la raíz del repositorio: Rscript experimentos_series/tests/test_evaluacion.R

source("experimentos_series/evaluacion.R")

activos <- paste0("X", 1:5)
train <- matrix(seq_len(100) / 1000, nrow = 20, ncol = 5,
                dimnames = list(NULL, activos))
test <- matrix(seq_len(20) / 100, nrow = 4, ncol = 5,
               dimnames = list(NULL, activos))

historias_vistas <- list()
predictor_sintetico <- function(historia) {
  historias_vistas[[length(historias_vistas) + 1L]] <<- historia
  list(mu_hat = colMeans(historia), Sigma_hat = diag(0.01, 5))
}

resultado <- evaluar_walk_forward(predictor_sintetico, train, test)
stopifnot(length(historias_vistas) == nrow(test))
stopifnot(identical(historias_vistas[[1]], train))
stopifnot(identical(historias_vistas[[2]], rbind(train, test[1, , drop = FALSE])))
stopifnot(identical(dim(resultado$mu_hat), c(nrow(test), 5L)))
stopifnot(identical(dim(resultado$Sigma_hat), c(5L, 5L, nrow(test))))
stopifnot(nrow(resultado$metricas_por_activo) == 5L)
stopifnot(all(is.finite(resultado$metricas_por_activo$RMSE)))
stopifnot(length(resultado$NLL_multivariante_diaria) == nrow(test))
stopifnot(is.finite(resultado$NLL_multivariante_media))

# Comprueba que una predicción mal formada se rechaza antes de puntuar.
error_media <- tryCatch({
  validar_prediccion(list(mu_hat = rep(NA_real_, 5), Sigma_hat = diag(5)))
  FALSE
}, error = function(e) TRUE)
stopifnot(error_media)

# Los predictores de referencia deben devolver momentos válidos.
set.seed(2026)
serie <- matrix(rnorm(300 * 5, sd = 0.01), ncol = 5,
                dimnames = list(NULL, activos))
for (predictor in list(predictor_VAR(1L), predictor_AR_independiente(1L))) {
  validar_prediccion(predictor(serie))
}

cat("OK: walk-forward sin fuga, formatos, métricas y predictores de referencia.\n")
