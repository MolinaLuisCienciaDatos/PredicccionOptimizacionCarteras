# Entrega5 — EWMA-X4 y RENT adaptativa

Entrega final del modelo de cartera. Usa los datos originales de `stock_returns_train.csv` y se ejecuta con un único comando desde esta carpeta.

## Modelo

- La EWMA calibrada actualiza una sola vez la varianza de X4 y sus covarianzas cruzadas; las demás entradas permanecen en la matriz base.
- RENT usa `gamma_t = 30 + 34 p_t`, donde `p_t` es la probabilidad causal del estado favorable de X3. Gamma modifica la aversión al riesgo de la cartera, no las predicciones de medias ni covarianzas.
- La calibración mantiene candidatos por NLL gaussiano multivariante y RMSE de varianza de X4; para cada candidato, selecciona solo RENT adaptativa por crecimiento logarítmico, con desempates por máximo drawdown y NLL.
- La interfaz pública `getPred_base(X_train, X_test_past = NULL)` calibra con las primeras 258 filas, exige ese mínimo y reutiliza los lambdas mientras ese bloque permanezca idéntico. Las filas de entrenamiento y de pasado añadidas siguen entrando en cada pronóstico.

## Evaluación

El evaluador usa 378 filas: ajuste inicial en 1–206, selección interna en 207–258 y evaluación walk-forward en 259–378. La ventana externa se ha usado en experimentos previos; no es una evaluación final intocable.

Desde la raíz de `entrega5/`:

``` sh
Rscript --vanilla evaluar_entrega.R
```

El comando escribe `resultados_gamma_x3_z34_evaluacion/resultado_completo.rds` con las predicciones, covarianzas, pesos, retornos y calibración. Resume MV, LOG y RENT adaptativa en la ventana externa; solo RENT adaptativa es el modelo final.

## Informe y pruebas

El informe Markdown y siete gráficas PNG se regeneran después de evaluar:

[Informe Markdown](resultados_gamma_x3_z34_evaluacion/informe_gamma_x3_z34.md)

Gráficas:

- [Retorno acumulado](resultados_gamma_x3_z34_evaluacion/graficos/retorno_acumulado_gamma_z34.png)
- [Volatilidad móvil de 20 días](resultados_gamma_x3_z34_evaluacion/graficos/volatilidad_movil_20d.png)
- [Drawdown](resultados_gamma_x3_z34_evaluacion/graficos/drawdown_gamma_z34.png)
- [Pesos de RENT adaptativa](resultados_gamma_x3_z34_evaluacion/graficos/pesos_rent_adaptativa_z34.png)
- [Predicciones de medias frente a valores observados](resultados_gamma_x3_z34_evaluacion/graficos/predicciones_medias_vs_observado.png)
- [Matrices de covarianza externas](resultados_gamma_x3_z34_evaluacion/graficos/matrices_covarianza_externas.png)
- [Covarianzas de X4 frente a momentos realizados](resultados_gamma_x3_z34_evaluacion/graficos/covarianzas_x4_vs_momentos_realizados.png)

``` sh
Rscript --vanilla resultados_gamma_x3_z34_evaluacion/generar_informe_entrega5.R
```

Pruebas:

``` sh
Rscript --vanilla tests/test_entrega4.R
Rscript --vanilla tests/test_informe_entrega5.R
```

El informe incluye métricas de cartera, predicciones de las cinco series y covarianzas pronosticadas frente a retornos observados. No se entrega un HTML estático ni comparaciones con funciones objetivo o gammas alternativos.

Requiere R; los scripts no cargan paquetes externos.
