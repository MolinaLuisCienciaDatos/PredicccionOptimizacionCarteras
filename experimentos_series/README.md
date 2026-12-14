# Infraestructura aislada de experimentos de series temporales

Esta carpeta permite ensayar predictores sin cambiar `entrega/funciones_entrega.R`, `final.Rmd` ni el flujo actual de evaluación.

## Ejecutar

Desde la raíz del repositorio:

```sh
Rscript experimentos_series/tests/test_evaluacion.R
Rscript experimentos_series/comparar_modelos.R
Rscript experimentos_series/tests/generar_informe.R
Rscript experimentos_series/tests/test_informe.R
```

El segundo comando usa las primeras 258 observaciones para el ajuste inicial y evalúa las 120 siguientes en esquema walk-forward a un paso. Antes de predecir cada fecha, el predictor recibe únicamente el entrenamiento y las observaciones de validación ya reveladas; después se incorpora el rendimiento observado de ese día.

## Predictores iniciales

- `VAR_1` y `VAR_2`: modelos multivariantes con intercepto, estimados por mínimos cuadrados.
- `AR_independiente_1` y `AR_independiente_2`: cinco modelos AR univariantes por mínimos cuadrados. La covarianza residual conserva la dependencia contemporánea entre activos, no la dinámica cruzada.
- `VAR_1_AR2_X3`: VAR(1) para los cinco activos; la predicción de la media de X3 se sustituye por un AR(2) univariante. La covarianza sigue estimándose con los residuos conjuntos del VAR(1).

Son referencias iniciales, no reemplazos del predictor actual ni selección final. Aún no se implementan MA/ARMA ni GARCH aquí.

## Evaluación y resultados

`comparar_modelos.R` usa `entrega/eval_funcs.R` y `entrega/funciones_entrega.R`: calcula métricas predictivas, aplica `getAlphaMV`, `getAlphaLog` y `getAlphaU`, y compara los retornos realizados en el mismo walk-forward. RMSE/MAE describen predicción; el NLL evalúa la distribución predictiva; los retornos realizados describen el resultado histórico de cada cartera.

`generar_informe.R` produce un HTML R Markdown con énfasis en gráficos de predicción, trayectorias de riqueza, composición de pesos y retorno-riesgo. Abre `experimentos_series/informes/informe_modelos.html` tras ejecutarlo. Las tablas CSV de métricas y datos longitudinales quedan en `experimentos_series/resultados/` como detalle descargable.

En `informe_modelos.Rmd`, el bloque de configuración define `candidato_a`, `candidato_b` y sus descripciones. Cambia esas dos etiquetas (entre VAR_1, VAR_2, AR_independiente_1, AR_independiente_2 y VAR_1_AR2_X3) para comparar otra pareja; el modelo actual se dibuja como referencia. El informe evita tablas largas y muestra gráficos de predicción, RMSE, carteras, pesos y ACF (residuos y residuos al cuadrado).

La comparación actual usa 258 observaciones iniciales y 120 de validación, actualizando a un paso según las observaciones reveladas; es la partición de validación que permite el enunciado, no la prueba final adicional.

El enunciado califica MV y Log con los momentos condicionales verdaderos del simulador. Estos no aparecen en el CSV entregado; por tanto, con los archivos disponibles no se puede reproducir ese score oficial. El banco sí evalúa la predicción, los pesos generados por cada optimizador y los retornos realizados en la validación. La rentabilidad acumulada de U es directamente la métrica del tercer inciso.

Los CSV se escriben únicamente en `experimentos_series/resultados/`. La validación actual es una sola partición temporal, útil para exploración pero no suficiente para declarar un modelo ganador robusto; cualquier selección debe limitarse a entrenamiento/validación y confirmarse con un protocolo adicional sin reutilizar la misma validación repetidamente.
