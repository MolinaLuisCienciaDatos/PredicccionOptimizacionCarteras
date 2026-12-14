# Comparación walk-forward de predictores univariantes/multivariantes.
# Ejecutar desde la raíz: Rscript experimentos_series/comparar_modelos.R

source("entrega/eval_funcs.R")
source("entrega/funciones_entrega.R")
source("experimentos_series/evaluacion.R")
source("experimentos_series/evaluacion_carteras.R")
source("experimentos_series/predictores_hibridos.R")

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
source("experimentos_series/evalua_resumen.R")
cat("Walk-forward: 258 observaciones iniciales y 120 predicciones a un paso.\n")
cat("Los optimizadores getAlphaMV/getAlphaLog/getAlphaU del proyecto se aplicaron a cada candidato.\n")
cat("Resultados CSV y trayectorias guardados en experimentos_series/resultados/.\n")
