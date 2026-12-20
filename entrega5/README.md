# Tercera entrega — Predicción y optimización de carteras

- **Para enviar:** [tercera_entrega.zip](tercera_entrega.zip) o el contenido de `tercera_entrega/`. Mantiene los cuatro archivos de Entrega 2 y añade `covarianza_ewma_x4.R` y el informe. No incluye resultados ni experimentos.
- **Informe final:** [informe_entrega5.pdf](informe_entrega5.pdf), cuatro páginas.
- **Código:** `funciones_entrega.R` define el predictor y las tres utilidades; `covarianza_ewma_x4.R` contiene la actualización localizada de X4 y su calibración. `source("funciones_entrega.R")` no necesita leer datos ni cargar paquetes externos.
- **Interfaz:** `getPred(X_train, X_test_past = NULL)` es común a los tres incisos. `getAlphaMV(mu, Sigma)`, `getAlphaLog(mu, Sigma)` y `getAlphaU(mu, Sigma)` devuelven cinco pesos en orden X1–X5. RENT maximiza el Sharpe previsto con tasa libre de riesgo cero y tope del 95 % por activo. Si toda la matriz de covarianza es nula, maximiza la media con el mismo tope.

## Reproducir la evaluación

Desde la raíz del repositorio:

```sh
(cd entrega5 && Rscript --vanilla evaluar_entrega.R)
Rscript --vanilla entrega5/tests/test_contrato_oficial.R
Rscript --vanilla entrega5/tests/test_entrega4.R
Rscript --vanilla entrega5/generar_resultados_entrega5.R
Rscript --vanilla entrega5/preparar_entrega.R
```

Desde la carpeta de entrega también se puede ejecutar `source("evaluar_entrega.R")` en R. La evaluación usa `eval_funcs.R` sin modificaciones e imprime los resultados de MV, Log y RENT. `generar_resultados_entrega5.R` regenera el PDF y el RDS de trabajo. `preparar_entrega.R` reconstruye la carpeta de entrega y su ZIP; solo este último requiere `zip` en el `PATH`.

El predictor calibra los dos λ de la EWMA con el último 20 % del entrenamiento recibido, redondeado al entero más cercano: filas 207–258 en local y 303–378 en la prueba oficial. Reutiliza los λ mientras no cambie el entrenamiento; los retornos de prueba ya revelados entran en el pronóstico, no en la calibración. La validación local usa las filas 259–378, examinadas también en experimentos previos. La puntuación oficial de MV y Log requiere los momentos verdaderos y las referencias *easy* y *hard*; no puede deducirse de esta validación.

`resultados_gamma_x3_z34_evaluacion/` conserva resultados históricos de una variante adaptativa que no es el modelo entregado.
