# Comparación walk-forward de predictores univariantes/multivariantes.
# Ejecutar desde la raíz: Rscript experimentos_series/comparar_modelos.R

source("experimentos_series/evaluacion.R")

archivo_datos <- "stock_returns_train.csv"
if (!file.exists(archivo_datos)) {
  stop("No encuentro stock_returns_train.csv; ejecuta el script desde la raíz del repositorio.")
}

datos <- read.csv(archivo_datos, check.names = FALSE)
activos <- paste0("X", 1:5)
if (!all(activos %in% names(datos)) || nrow(datos) != 378L) {
  stop("Se esperan las cinco columnas X1-X5 y 378 observaciones.")
}

train <- datos[1:258, activos, drop = FALSE]
test <- datos[259:378, activos, drop = FALSE]

modelos <- list(
  VAR_1 = predictor_VAR(1L),
  VAR_2 = predictor_VAR(2L),
  AR_independiente_1 = predictor_AR_independiente(1L),
  AR_independiente_2 = predictor_AR_independiente(2L)
)

resultados <- lapply(modelos, evaluar_walk_forward, train = train, test = test)

resumen_modelos <- do.call(rbind, lapply(names(resultados), function(nombre) {
  r <- resultados[[nombre]]
  data.frame(
    modelo = nombre,
    NLL_multivariante_media = r$NLL_multivariante_media,
    RMSE_medio = mean(r$metricas_por_activo$RMSE),
    MAE_medio = mean(r$metricas_por_activo$MAE),
    cobertura_95_media = mean(r$metricas_por_activo$cobertura_95),
    row.names = NULL
  )
}))

metricas_activos <- do.call(rbind, lapply(names(resultados), function(nombre) {
  cbind(modelo = nombre, resultados[[nombre]]$metricas_por_activo,
        row.names = NULL)
}))

# Guarda artefactos solo dentro de la carpeta nueva de experimentos.
dir.create("experimentos_series/resultados", showWarnings = FALSE, recursive = TRUE)
write.csv(resumen_modelos, "experimentos_series/resultados/resumen_modelos.csv", row.names = FALSE)
write.csv(metricas_activos, "experimentos_series/resultados/metricas_por_activo.csv", row.names = FALSE)

cat("Validación walk-forward: ajuste inicial con 258 observaciones,",
    "120 predicciones a un paso; después de cada predicción se incorpora",
    "el rendimiento observado.\n\n")
cat("Resumen (NLL menor es mejor):\n")
print(resumen_modelos, digits = 5, row.names = FALSE)
cat("\nMétricas detalladas por activo:\n")
print(metricas_activos, digits = 5, row.names = FALSE)
cat("\nResultados guardados en experimentos_series/resultados/.\n")
