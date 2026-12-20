# Experimento histórico: EWMA-X4 y RENT adaptativa z=34

Estos resultados no corresponden al código final ni al contrato de RENT del evaluador oficial. Véase [el informe de la tercera entrega](../informe_entrega5.pdf).

## Resumen ejecutivo

RENT usa `gamma_t = 30 + 34 p_t`, con `p_t` como probabilidad causal del estado favorable de X3. En 172 decisiones hay 172 probabilidades X3 disponibles; gamma toma valores entre 30.00 y 64.00 (media 45.68).
La calibración seleccionó `NLL`, con `lambda_var_X4=0.9791`, `lambda_cov_X4=0.9814935`, NLL interno `-16.36247` y RMSE interno de varianza X4 `0.00219808`.
En la ventana externa, la cartera RENT adaptativa obtuvo retorno acumulado 120.1506%, volatilidad diaria 1.1382% y máximo drawdown 4.3650%.

La ventana externa se ha examinado en experimentos previos; no es una evaluación final intocable. Además, las 52 filas internas participan en la selección de parámetros y en la elección de regla, por lo que su rendimiento de cartera puede ser optimista.

## Modelo y evaluación

EWMA actualiza la varianza de X4 y sus cuatro covarianzas cruzadas; las otras entradas siguen la matriz base. La calibración mantiene candidatos por NLL gaussiano multivariante y RMSE de varianza X4; para cada candidato se evalúa únicamente RENT con `gamma_t = 30 + 34 p_t` y se selecciona por crecimiento logarítmico, luego máximo drawdown y NLL.

Se usan las 378 filas originales con X1–X5: ajuste inicial en filas 1–206, selección interna en 207–258 y evaluación externa walk-forward en 259–378. La trayectoria completa concatena las ventanas interna y externa sin reiniciar la riqueza.

## Resultados de cartera

| Ventana | Estrategia | Retorno acumulado | Volatilidad diaria | Máximo drawdown |
| --- | --- | --- | --- | --- |
| Interna (52) | RENT adaptativa (gamma=30+34p) | 26.5328% | 1.0473% | 3.7223% |
| Externa (120) | RENT adaptativa (gamma=30+34p) | 120.1506% | 1.1382% | 4.3650% |
| Completa (172) | RENT adaptativa (gamma=30+34p) | 178.5627% | 1.1126% | 4.3650% |

El retorno acumulado es `prod(1+r_t)-1`; la volatilidad es la desviación estándar muestral de retornos diarios; el drawdown máximo es la mayor caída de la riqueza compuesta desde un máximo anterior. Se muestran las ventanas interna, externa y completa de la única RENT entregada.

### Trayectorias y asignación

<img src="graficos/retorno_acumulado_gamma_z34.png" alt="Retorno acumulado de RENT adaptativa">

<img src="graficos/volatilidad_movil_20d.png" alt="Volatilidad diaria móvil de 20 días">

<img src="graficos/drawdown_gamma_z34.png" alt="Drawdown de RENT adaptativa">

<img src="graficos/pesos_rent_adaptativa_z34.png" alt="Pesos diarios de RENT adaptativa">

## Predicciones de medias

La tabla compara medias pronosticadas con retornos observados por serie. RMSE, MAE, sesgo y RMSE de referencia se expresan como porcentaje de retorno diario; cobertura usa `±1.96` desviaciones típicas pronosticadas. NLL normal menor es mejor.

| Ventana | Serie | RMSE (%) | MAE (%) | Sesgo (%) | RMSE media histórica (%) | Cobertura 95% | NLL normal |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Interna (52) | X1 | 0.9945 | 0.7938 | 0.1462 | 1.1101 | 92.3% | -3.1771 |
| Interna (52) | X2 | 0.9037 | 0.7005 | 0.0917 | 1.1589 | 94.2% | -3.2711 |
| Interna (52) | X3 | 0.9429 | 0.7637 | -0.0453 | 1.1006 | 98.1% | -3.2335 |
| Interna (52) | X4 | 4.0939 | 3.1783 | -0.1901 | 3.8908 | 98.1% | -1.7715 |
| Interna (52) | X5 | 0.9719 | 0.7450 | 0.0013 | 0.9438 | 92.3% | -3.1978 |
| Externa (120) | X1 | 0.8759 | 0.7231 | 0.0802 | 1.1335 | 98.3% | -3.3170 |
| Externa (120) | X2 | 0.7376 | 0.6081 | -0.0144 | 0.9454 | 98.3% | -3.4820 |
| Externa (120) | X3 | 0.9546 | 0.7744 | -0.0793 | 1.3700 | 96.7% | -3.2407 |
| Externa (120) | X4 | 5.5587 | 4.2806 | -0.9147 | 6.0757 | 87.5% | -1.4848 |
| Externa (120) | X5 | 0.9664 | 0.7462 | -0.2515 | 1.1449 | 92.5% | -3.2104 |

<img src="graficos/predicciones_medias_vs_observado.png" alt="Medias pronosticadas y retornos observados X1 a X5">

## Estimación de covarianzas

NLL multivariante y RMSE de segundo momento resumen el ajuste agregado. El segundo momento observado se calcula con errores `observado − media pronosticada`; los productos de errores son ruidosos día a día y sirven como proxy realizado, no como covarianza latente verdadera. Los ratios comparan segundo momento observado con varianza pronosticada media; 1 indica calibración agregada aproximada.

| Ventana | NLL multivariante | RMSE segundo momento | RMSE correlación | Ratio var X1 | Ratio var X2 | Ratio var X3 | Ratio var X4 | Ratio var X5 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Interna (52) | -16.36247 | 3.89912e-05 | 0.08178 | 1.234 | 1.261 | 0.842 | 0.912 | 1.254 |
| Externa (120) | -15.96771 | 0.00019925 | 0.03549 | 0.958 | 0.830 | 0.959 | 1.469 | 1.207 |

<img src="graficos/matrices_covarianza_externas.png" alt="Covarianza pronosticada y segundo momento residual externo">

<img src="graficos/covarianzas_x4_vs_momentos_realizados.png" alt="Covarianzas X4 pronosticadas y productos de errores observados">

## Pesos medios de RENT adaptativa

| Ventana | X1 (%) | X2 (%) | X3 (%) | X4 (%) | X5 (%) |
| --- | --- | --- | --- | --- | --- |
| Interna | 9.17 | 28.15 | 4.14 | 2.81 | 55.73 |
| Externa | 18.72 | 30.76 | 21.57 | 1.77 | 27.17 |

Los pesos medios ocultan cambios diarios; la figura muestra su trayectoria. No se descuentan costes de transacción.

## Archivos

- `resultado_completo.rds`: predicciones, covarianzas, pesos, retornos y calibración.
- `metricas_prediccion_interna_externa.csv` y `metricas_covarianza_interna_externa.csv`: métricas por ventana.
- `graficos/`: siete figuras PNG enlazadas desde este informe.

