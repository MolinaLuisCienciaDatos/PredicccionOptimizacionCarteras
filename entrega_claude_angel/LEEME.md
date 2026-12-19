# Entrega claude_angel

Misma estructura que la plantilla del profesor (`source/`):

- `funciones_entrega.R`: la entrega (`getPred`, `getAlphaMV`, `getAlphaLog`, `utilidadU`, `getAlphaU`). Solo R base y `stats`.
- `eval_funcs.R`: copia sin cambios de `source/eval_funcs.R`.
- `evaluar_entrega.R`: como `evaluar_ejemplo.R`: ajusta con las 258 primeras observaciones y valida con las 120 siguientes.
- `datos/stock_returns_train.csv`: copia de los datos.
- `tests/`: todos los experimentos (`tNN_*.R`) con su salida (`tNN_*.log`). Librerías de apoyo: `harness.R` (walk-forward y QP exacto), `lib_pred.R` (predictores candidatos), `lib_opt.R` (optimizadores) y `sim_bench.R` (banco de simulación).

Ejecutad `Rscript evaluar_entrega.R` desde esta carpeta.

## Modelo

| Activo | Media prevista | Varianza prevista |
|---|---|---|
| X1, X2, X5 | VAR(1) por MCO | constante (residuos) |
| X3 | AR(1) con φ = ±0.74 que cambia de signo en regímenes de ~83 días: HMM (EM) + filtro semi-Markov con las duraciones observadas | predictiva del HSMM (incluye la incertidumbre de régimen) |
| X4 | Promedio de AR(1) con φ constante y AR(1) con dos regímenes de φ (≈0.47 / ≈0.06, ~118 días; HMM + HSMM), ambos por MCP con pesos GARCH(1,1) | GARCH(1,1) + incertidumbre de régimen |

Correlación constante (CCC-GARCH). Optimizadores: QP exacto en el símplex por enumeración de soportes (MV), SQP con subproblema QP exacto (Log y utilidadU). Inciso 3: Kelly fraccional (`log(1+m) - γ_U v / (2(1+m)^2)` con γ_U = 3).

## Resultados (rentabilidad acumulada realizada)

| Pliegue | Inciso | entrega2 | claude_angel |
|---|---|---|---|
| F2 = validación oficial (ajuste 1:258, prueba 259:378) | MV | 1.119 | **1.169** |
| | LOG | 1.119 | **1.173** |
| | RENT | 1.075 | **1.364** |
| F1 = robustez (ajuste 1:138, prueba 139:258) | MV | 0.612 | **0.732** |
| | LOG | 0.604 | **0.730** |
| | RENT | **0.696** | 0.418 |

### Banco de simulación (48 periodos de prueba simulados por variante, 378 días de ajuste, `t39`)

D1 = proceso ajustado con φ de X4 constante; D2 = con φ de X4 periódico. Utilidades ×1e4 con los momentos verdaderos (como puntúa el profesor los incisos 1 y 2).

| | entrega2 D1 | claude_angel D1 | entrega2 D2 | claude_angel D2 |
|---|---|---|---|---|
| Utilidad MV (γ = 30) | 53.09 | **54.12** | 54.23 | **57.23** |
| Utilidad Log (γ = 30) | 52.88 | **53.91** | 54.01 | **57.12** |
| Inciso 3: mediana rent. acumulada | 1.13 | **1.84** | 1.22 | **1.89** |
| Inciso 3: P(rent. > 2.5) | 0.02 | **0.17** | 0.00 | **0.33** |

## Por qué no se persigue 2.5 en validación

- Oráculo sin X4 (elegir cada día el mejor de X1, X2, X3, X5 conociendo el futuro): 2.12 (`t00`).
- Modelo "correcto" con parámetros ajustados con toda la muestra (trampa): 1.41; con φ de X4 periódico conocido: ~1.7 (`t09`, `t14`).
- Simulando el proceso ajustado, una estrategia que conoce las medias verdaderas obtiene una mediana de ~1.6-1.8 a 120 días y supera 2.5 en ~25-30 % de las ventanas (`t20`, `t43`); nuestro predictor queda a ~0.03-0.1 de log-crecimiento de ella (`t22`, `t30`).
- Por tanto, un valor muy superior a ~1.5 en esta ventana concreta solo se conseguiría sobreajustando a ella.

Los hiperparámetros (γ_U, tratamiento de X4) se eligieron con el banco de simulación (`tests/sim_bench.R`) y los dos pliegues, no maximizando la validación.
