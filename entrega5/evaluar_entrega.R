# Evaluación Entrega5: mismo flujo directo que Entrega2, con EWMA-X4 y RENT adaptativa.
source("eval_funcs.R")
source("funciones_entrega.R")
source("modelo_ewma_x4.R")
source("funciones_gamma_x3.R")
source("soporte_evaluacion_entrega5.R")

fichero <- "stock_returns_train.csv"
datos <- read.csv(fichero, check.names = FALSE)
activos <- paste0("X", 1:5)
if (!all(activos %in% names(datos)) || nrow(datos) != 378L) {
  stop("Se esperaban 378 filas con las series X1-X5.", call. = FALSE)
}
ajuste <- .eval_matrix(datos[1:258, activos, drop = FALSE])
validacion <- .eval_matrix(datos[259:378, activos, drop = FALSE])
entorno <- .entorno_local_entrega5()

ajuste_modelo <- calibrar_modelo_ewma_x4(ajuste, entorno)
regla_elegida <- ajuste_modelo$regla_elegida
predictor <- crear_predictor_ewma_x4(ajuste_modelo, entorno)
pred <- entorno$getPred_ts(ajuste, validacion, predictor)
rent_adaptativa <- .evaluar_rent_adaptativa_entrega5(
  ajuste_modelo[[regla_elegida]]$predicciones_internas,
  pred,
  .eval_matrix(datos[207:378, activos, drop = FALSE]),
  entorno
)

modelo <- "EWMA_X4_adaptativo"
metricas_prediccion <- data.frame(
  modelo = modelo,
  entorno$getPredMetrics(ajuste, validacion, pred),
  stringsAsFactors = FALSE
)
metricas_covarianza <- .metricas_covarianza_entrega5(pred, validacion, modelo)
carteras <- .evaluar_carteras_externas_entrega5(
  pred, validacion, rent_adaptativa, entorno, modelo
)
if (!all(getChecks(as.matrix(carteras$pesos[, activos, drop = FALSE])))) {
  stop("La evaluación produjo pesos de cartera no factibles.", call. = FALSE)
}

resumen_reglas <- do.call(rbind, lapply(c("NLL", "RMSE"), function(regla) {
  resumen <- ajuste_modelo$carteras_internas[[regla]]$resumen
  data.frame(
    regla = regla,
    log_crecimiento_medio = mean(resumen$log_crecimiento),
    max_drawdown_medio = mean(resumen$max_drawdown),
    NLL_interno = ajuste_modelo[[regla]]$nll,
    elegida = identical(regla, regla_elegida),
    stringsAsFactors = FALSE
  )
}))
resultado <- .crear_resultado_entrega5(
  ajuste_modelo, pred, metricas_prediccion, metricas_covarianza,
  carteras, resumen_reglas, rent_adaptativa
)

directorio_salida <- "resultados_gamma_x3_z34_evaluacion"
dir.create(directorio_salida, showWarnings = FALSE, recursive = TRUE)
saveRDS(resultado, file.path(directorio_salida, "resultado_completo.rds"))

.imprimir_resumen_carteras_entrega5(carteras$resumen)
print(entorno$getPredMetrics(ajuste, validacion, pred))
