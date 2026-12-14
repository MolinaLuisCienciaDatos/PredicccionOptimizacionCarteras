# Infraestructura aislada de experimentos de series temporales

Esta carpeta permite ensayar predictores sin cambiar `entrega/funciones_entrega.R`, `final.Rmd` ni el flujo actual de evaluación.

## Ejecutar

Desde la raíz del repositorio:

```sh
Rscript experimentos_series/tests/test_evaluacion.R
Rscript experimentos_series/comparar_modelos.R
```

El segundo comando usa las primeras 258 observaciones para el ajuste inicial y evalúa las 120 siguientes en esquema walk-forward a un paso. Antes de predecir cada fecha, el predictor recibe únicamente el entrenamiento y las observaciones de validación ya reveladas; después se incorpora el rendimiento observado de ese día.

## Predictores iniciales

- `VAR_1` y `VAR_2`: modelos multivariantes con intercepto, estimados por mínimos cuadrados.
- `AR_independiente_1` y `AR_independiente_2`: cinco modelos AR univariantes por mínimos cuadrados. La covarianza residual conserva la dependencia contemporánea entre activos, no la dinámica cruzada.

Son referencias iniciales, no reemplazos del predictor actual ni selección final. Aún no se implementan MA/ARMA ni GARCH aquí.

## Evaluación y resultados

`evaluacion.R` valida la forma de cada predicción y calcula métricas por activo (RMSE, MAE, sesgo, cobertura normal aproximada al 95 % y NLL univariante), además de NLL normal multivariante por fecha y su promedio. Una NLL menor es preferible para la distribución predictiva evaluada. Estas métricas no sustituyen la evaluación de las utilidades/rentabilidades de cartera, que puede añadirse como etapa posterior con las funciones ya existentes.

Los CSV se escriben únicamente en `experimentos_series/resultados/`. La validación actual es una sola partición temporal, útil para exploración pero no suficiente para declarar un modelo ganador robusto; cualquier selección debe limitarse a entrenamiento/validación y confirmarse con un protocolo adicional sin reutilizar la misma validación repetidamente.
