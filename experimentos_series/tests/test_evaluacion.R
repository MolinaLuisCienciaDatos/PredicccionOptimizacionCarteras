# Pruebas base R de la infraestructura de evaluación de predictores.
# Ejecutar desde la raíz del repositorio: Rscript experimentos_series/tests/test_evaluacion.R

source("entrega/eval_funcs.R")
source("entrega/funciones_entrega.R")
source("experimentos_series/evaluacion.R")
source("experimentos_series/evaluacion_carteras.R")
source("experimentos_series/predictores_hibridos.R")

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
for (predictor in list(
  function(x) predictor_VAR(1L)(x),
  function(x) predictor_AR_independiente(1L)(x)
)) {
  validar_prediccion(predictor(serie))
}

# El modelo híbrido solo sustituye la ecuación de X3; las otras medias siguen
# siendo las del VAR(1), y la salida conserva momentos válidos.
pred_var1 <- predictor_VAR(1L)(serie)
pred_hibrido <- predictor_VAR1_AR_X3(2L)(serie)
validar_prediccion(pred_hibrido)
stopifnot(isTRUE(all.equal(pred_hibrido$mu_hat[c(1, 2, 4, 5)],
                           pred_var1$mu_hat[c(1, 2, 4, 5)])))
stopifnot(is.finite(pred_hibrido$mu_hat[3]))

cat("OK: walk-forward sin fuga, formatos, métricas y predictores de referencia.\n")
