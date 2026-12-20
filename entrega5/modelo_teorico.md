# Modelo teórico de Entrega 5: predicción y optimización de carteras

Este documento describe cómo se construye el pronóstico y cómo se transforma en pesos de cartera. Los tres criterios de inversión comparten el mismo predictor; solo cambia el problema de optimización que resuelve cada uno.

## 1. Problema y orden temporal

Sea $Y_t=(Y_{1,t},\ldots,Y_{5,t})^\top$ el vector de rendimientos diarios de X1–X5, expresados en fracción. Antes de observar $Y_t$, se estiman su media condicional $\hat\mu_t\in\mathbb R^5$ y su matriz de covarianzas condicional $\hat\Sigma_t\in\mathbb R^{5\times5}$. Para unos pesos $w$, el rendimiento del día será $w^\top Y_t$; su media y varianza previstas son

$$
m(w)=w^\top\hat\mu_t,\qquad v(w)=w^\top\hat\Sigma_t w.
$$

La cartera es de inversión completa y sin posiciones cortas: $\sum_i w_i=1$ y $w_i\ge0$. Solo RENT añade un tope individual. El orden de decisión es **observar el historial → pronosticar → elegir los pesos → observar el retorno**.

`getPred(X_train, X_test_past)` recibe el conjunto de entrenamiento en orden cronológico y las observaciones de prueba ya reveladas. Para cada pronóstico vuelve a estimar el modelo base sobre la unión de ambos bloques. Los parámetros de la EWMA se eligen solo con `X_train` y se mantienen fijos mientras dicho conjunto no cambie. Así, revelar un retorno cambia el historial del pronóstico siguiente, no el tramo de calibración ni una decisión ya tomada.

## 2. Predicción de la media

### 2.1 Dependencias entre activos: VAR(1)

Se estima por mínimos cuadrados ordinarios un modelo vectorial autorregresivo de un retardo,

$$
Y_s=a+B Y_{s-1}+e_s.
$$

Cada ecuación incluye una constante y los cinco rendimientos del día anterior. Esto permite que el movimiento de un activo contribuya al pronóstico de otro. Se conservan las predicciones y los residuos de X1, X2, X4 y X5; para X3 se reemplazan por los de la ecuación descrita a continuación.

### 2.2 X3: regresión con dos regímenes

Sea $S_s\in\{1,2\}$ un estado latente. La ecuación para X3 conserva los cinco regresores retardados, pero permite que la **constante** y el **coeficiente de su propio retardo** dependan del estado:

$$
Y_{3,s}=a_{S_s}+\phi_{S_s}Y_{3,s-1}
        +\sum_{j\ne3}b_jY_{j,s-1}+\varepsilon_s,
\qquad \varepsilon_s\mid S_s\sim\mathcal N(0,\sigma^2).
$$

Los coeficientes $b_j$ y la varianza de la innovación $\sigma^2$ son comunes. Durante el ajuste se supone una cadena de Markov de matriz de transición $P$. El algoritmo EM combina el filtro de Hamilton y el suavizador de Kim para inferir probabilidades de estado y transiciones esperadas. Los coeficientes se actualizan por mínimos cuadrados ponderados, la varianza común por el promedio ponderado de los residuos al cuadrado y $P$ mediante las frecuencias esperadas de transición. Se prueban dos inicializaciones deterministas: el signo de una media móvil centrada de 21 días del producto $Y_{3,s}Y_{3,s-1}$ y la división del historial en dos mitades. Se conserva el ajuste de mayor verosimilitud. El suavizado y la inicialización centrada solo operan dentro del historial ya disponible en cada ajuste.

Para el siguiente día, se parte de las probabilidades **filtradas** del último estado. Como opción base, se propagan con $P$. Si el historial reconstruido por el estado suavizado más probable contiene duraciones completadas —tramos delimitados por dos cambios—, se estima una distribución normal discretizada $D$ para esas duraciones. Con edad actual $d$, media $\bar D$ y desviación $s_D$, la probabilidad de cambio usada es

$$
h(d)=\min\!\left\{0.8,\frac{\Pr(D\ge d)-\Pr(D\ge d+1)}{\max\{\Pr(D\ge d),10^{-12}\}}\right\}.
$$

Se usa la misma probabilidad de salida para ambos estados en la transición del próximo día. Con varias duraciones se impone $s_D\ge3$ días; con una sola se usa $s_D=6$ días. Si no hay duraciones completadas o $d>\bar D+3s_D$, se conserva la transición de Markov estimada. Esta corrección por duración se aplica solo al pronóstico a un paso, no al ajuste EM del historial.

Si $p_k$ es la probabilidad prevista del régimen $k$ y $m_k$ la media condicional a él, la media y la varianza previstas de X3 se obtienen por las leyes de esperanza y varianza totales:

$$
\hat\mu_{3,t}=\sum_{k=1}^2 p_km_k,\qquad
\hat v_{3,t}=\sigma^2+\sum_{k=1}^2 p_k(m_k-\hat\mu_{3,t})^2.
$$

El segundo término refleja el riesgo de no conocer el régimen siguiente. Para construir los residuos históricos de X3 se resta, en cada fila, la media de la mezcla con las probabilidades predictivas internas del filtro. Son residuos reconstruidos con el ajuste del historial disponible, no una colección de pronósticos guardados en tiempo real.

### 2.3 Respaldo: AR(2) con coeficiente local

Si falla la estimación de regímenes o esta no produce una predicción, varianza y residuos válidos, se usa un AR(2) para X3. Primero se ajusta por mínimos cuadrados y se mantienen su constante $c$ y el coeficiente $\phi_2$ del segundo retardo. Después se reestima $\phi_1$ mediante mínimos cuadrados ponderados de $Y_{3,s}-c-\phi_2Y_{3,s-2}$ sobre $Y_{3,s-1}$, con factor de descuento $0.93$ por día de antigüedad. Para construir cada residuo local, se usa el coeficiente ponderado anterior a esa observación. Se descartan los primeros 20 residuos del AR(2) y se usan las filas conjuntas completas para la covarianza. En este respaldo, la escala base de X3 se toma de sus residuos, no de una mezcla de regímenes.

## 3. Predicción de la covarianza

### 3.1 Matriz base

Para $N$ residuos conjuntos, sea $E_c$ la matriz de residuos centrados por columna y $C=E_c^\top E_c/N$. Se calcula su matriz de correlaciones $R=\operatorname{cov2cor}(C)$ y se construye

$$
\Sigma_{\mathrm{base}}=\operatorname{diag}(s)\,R\,\operatorname{diag}(s).
$$

En general $s_i=\sqrt{C_{ii}}$. Si está disponible la ecuación de regímenes, se usa $s_3=\sqrt{\hat v_{3,t}}$. Las correlaciones se estiman en bloque sobre el historial del ajuste; al incorporar datos y volver a ajustar, pueden cambiar. No se estiman cinco procesos de correlación independientes.

### 3.2 EWMA localizada en X4

La media móvil ponderada exponencialmente (EWMA) actualiza una estimación con la combinación $q_s=\lambda q_{s-1}+(1-\lambda)z_s$, inicializada con $q_1=z_1$. Se recorre el historial de residuos en orden temporal y se usa el último estado para el día siguiente. Un $\lambda$ alto da más memoria y menos peso a la innovación más reciente.

- **Varianza de X4:** se aplica la recursión a $z_s=e_{4,s}^2$, con residuos sin centrar y parámetro $\lambda_v$. El cuadrado evita que los errores positivos y negativos se cancelen. La estimación **puede bajar**: baja cuando el nuevo cuadrado es menor que el estado anterior.
- **Covarianza entre X4 y $j\ne4$:** se aplica a $z_s=(e_{4,s}-\bar e_4)(e_{j,s}-\bar e_j)$. Las cuatro actualizaciones comparten $\lambda_c$. Los productos conservan su signo; la estimación puede subir, bajar o cambiar de signo.

Con estas cinco estimaciones se construye una candidata $\Sigma_*$: se reemplazan la varianza de X4 y sus cuatro covarianzas, de forma simétrica. Las entradas que no involucran a X4 conservan exactamente su valor base para ese pronóstico. La EWMA no altera las medias previstas.

### 3.3 Coherencia de la matriz de riesgo

Suavizar componentes por separado no garantiza que la matriz candidata sea definida positiva. Por ello, a partir de una base definida positiva, se considera la familia

$$
\Sigma(\alpha)=(1-\alpha)\Sigma_{\mathrm{base}}+\alpha\Sigma_*,
\qquad 0\le\alpha\le1.
$$

Se conserva $\alpha=1$ si la candidata supera el control espectral y admite factorización de Cholesky. En otro caso se busca por bisección el mayor $\alpha$ admisible, con un máximo de 50 iteraciones. El menor autovalor debe alcanzar el suelo numérico: el máximo entre el 1 % del menor autovalor de la base y $100\varepsilon_{\mathrm{máq}}\max_{ij}|(\Sigma_{\mathrm{base}})_{ij}|$. Así se retrocede hacia la estimación base solo en el bloque de X4 y se preserva el subbloque de los demás activos.

## 4. Calibración de los dos parámetros de suavizado

Para $n$ filas de entrenamiento se reservan las últimas $k=\operatorname{round}(0.20n)$ para calibrar. Cada predicción base de ese tramo se reconstruye usando únicamente las filas anteriores a la fecha que predice. Si $u_t=Y_t-\hat\mu_t$ es el error de esa predicción a un paso y $\hat\Sigma_t$ su covarianza candidata, se calculan dos criterios:

$$
\mathrm{NLL}=\frac{1}{2k}\sum_t\left[5\log(2\pi)+\log\det\hat\Sigma_t+u_t^\top\hat\Sigma_t^{-1}u_t\right],
$$

$$
\mathrm{RMSE}_{X4}=\sqrt{\frac1k\sum_t\left((\hat\Sigma_t)_{44}-u_{4,t}^2\right)^2}.
$$

La NLL evalúa conjuntamente la escala, las covarianzas y la magnitud de los errores bajo una referencia gaussiana. El RMSE evalúa la varianza de X4 frente al error cuadrático a un paso, que es una aproximación ruidosa de la varianza realizada. La NLL se calcula por Cholesky, sin invertir explícitamente la matriz.

El algoritmo recorre **41 valores equiespaciados de $\lambda_v$ entre $0.80$ y $0.999$**. Para cada uno encuentra $\lambda_c$ por minimización unidimensional acotada de la NLL en el mismo intervalo. Entre esos pares se conservan el de menor NLL y el de menor RMSE de X4. Así, incluso el candidato elegido por RMSE obtiene su $\lambda_c$ mediante NLL; no son dos búsquedas conjuntas independientes.

Para elegir entre los dos candidatos se usa, **solo dentro de la calibración**, una cartera de referencia Log con penalización $\gamma_t=30+34p_t$, donde

$$
p_t=\Phi\!\left(\frac{\hat\mu_{3,t}}{\sqrt{(\hat\Sigma_t)_{33}}}\right)
$$

aproxima la probabilidad de que X3 tenga rendimiento positivo bajo una marginal normal. Si esa varianza es nula, se usa $\mathbf 1_{\{\hat\mu_{3,t}>0\}}$. **No es la probabilidad del estado latente favorable de X3**, ni interviene en la función RENT entregada. Se ordenan los candidatos por mayor crecimiento logarítmico de esta cartera de referencia, luego por menor caída máxima desde el pico de riqueza y finalmente por menor NLL. Esta comparación selecciona hiperparámetros; las filas usadas para elegirlos no constituyen una prueba independiente.

Los dos $\lambda$ elegidos se reutilizan mientras el entrenamiento sea idéntico. En la validación local, 258 filas dejan 52 para calibrar (207–258); con las 378 filas del entrenamiento oficial, se usan 76 (303–378). Las 120 fechas posteriores no entran en la calibración: cuando un retorno de prueba se revela, se añade al historial de los ajustes siguientes, que aplican los mismos $\lambda$.

## 5. Optimización de carteras

### 5.1 Media-varianza (MV)

Se maximiza $U_{\mathrm{MV}}(w)=m(w)-\tfrac{\gamma}{2}v(w)$ con $\gamma=30$. La varianza penaliza las carteras más volátiles para una misma media prevista. El problema equivale a minimizar una función cuadrática sobre el símplex, con matriz cuadrática $\gamma\hat\Sigma_t$ y término lineal $-\hat\mu_t$.

El optimizador usa **conjuntos activos**. Parte de pesos iguales, resuelve el sistema de condiciones de Karush–Kuhn–Tucker para las restricciones activas y avanza hasta que otra restricción se satura o hasta el mínimo del subproblema. Si no hay desplazamiento y un multiplicador indica que conviene liberar una restricción, se libera y se repite. Se reescala el objetivo por estabilidad y se añade una regularización diagonal pequeña al bloque cuadrático. Si la covarianza es nula, se asigna todo al activo de mayor media prevista.

### 5.2 Logarítmica penalizada (Log)

Para $a(w)=1+m(w)>0$ se maximiza

$$
U_{\mathrm{Log}}(w)=\log a(w)-\frac{\gamma\,v(w)}{2a(w)^2},\qquad \gamma=30.
$$

La expresión con $\gamma=1$ es la aproximación de Taylor de segundo orden de la esperanza del logaritmo del factor de crecimiento; fijar $\gamma=30$ aumenta la penalización del riesgo. Se usa **programación cuadrática secuencial** desde la solución MV, con gradiente y hessiano analíticos. Se minimiza el negativo de la utilidad, se regulariza el hessiano del subproblema si hace falta y se resuelve cada cuadrática mediante el mismo método de conjuntos activos. Una búsqueda lineal con retroceso de Armijo controla el tamaño del paso. El símplex es convexo, por lo que un paso entre dos puntos factibles conserva las restricciones de los pesos. Si la covarianza es nula, se maximiza la media como en MV.

### 5.3 RENT: Sharpe previsto con tope por activo

Se maximiza el exceso de retorno esperado dividido por su desviación típica:

$$
U_{\mathrm{RENT}}(w)=\frac{w^\top\hat\mu_t-r_f}{\sqrt{w^\top\hat\Sigma_t w}},
\qquad r_f=0,\qquad 0\le w_i\le0.95,\qquad \sum_i w_i=1.
$$

El cociente mide la rentabilidad prevista por unidad de volatilidad diaria. El 95 % limita la concentración y obliga a asignar al menos un 5 % fuera del activo de mayor peso, sin imponer que se utilicen los cinco. Es una restricción **dentro de la optimización**, no un recorte posterior. `utilidadU` descarta con $-\infty$ los pesos que exceden el tope, salvo la tolerancia numérica.

1. **Resolver sin tope individual.** Se examinan los vértices y los soportes del símplex. Para un soporte $A$ con óptimo interior de Sharpe positivo, la dirección candidata es $\hat\Sigma_{AA}^{-1}\hat\mu_A$; se conserva si todas sus componentes son positivas y se normaliza para que sumen uno. Si todas las medias son no positivas, basta comparar los vértices: la desigualdad triangular de la norma de riesgo impide mejorar el mejor cociente mezclándolos.
2. **Aplicar el tope.** Si el mejor peso sin tope ya es factible, se conserva. Si no, se comparan las cinco caras saturadas. Solo un peso puede ser igual a $0.95$; para la cara que lo fija en el activo $j$, las columnas de $T$ representan las carteras con el 95 % en $j$ y el 5 % en otro activo. Se escribe $w=Ty$ con $y$ en el símplex de cuatro componentes y se resuelve el mismo problema con momentos $T^\top\hat\mu_t$ y $T^\top\hat\Sigma_t T$. Se conserva la cara con mejor utilidad.
3. **Tratar covarianzas degeneradas.** Si una matriz no nula es semidefinida y falla Cholesky, se añade una corrección diagonal, compartida entre la evaluación de la utilidad y el optimizador. Si la matriz es nula, el denominador del Sharpe no está definido: se maximiza entonces la media respetando el tope, con el 95 % y el 5 % en los dos activos de mayor media.

Sharpe es el **criterio para decidir** con información previa. El objetivo del inciso, tal como se define en el enunciado, es el crecimiento acumulado de la riqueza, $\prod_t(1+w_t^\top Y_t)-1$. Son cantidades distintas: maximizar el cociente diario previsto no equivale a maximizar el retorno futuro conocido de antemano.

## 6. Correspondencia con el código

| Elemento | Implementación |
| --- | --- |
| Ajuste base y pronóstico común | `ajustar_VAR`, `x3_markov`, `ms_em`, `ajustar_X3_local` y `getPred` en [funciones_entrega.R](funciones_entrega.R) |
| EWMA, control espectral y calibración | `construir_covarianza_ewma_x4` y `.calibrar_ewma_entrega5` en [covarianza_ewma_x4.R](covarianza_ewma_x4.R) |
| Decisión de cartera | `getAlphaMV`, `getAlphaLog`, `utilidadU` y `getAlphaU` en [funciones_entrega.R](funciones_entrega.R) |
| Orden de evaluación y reglas de inversión | [Enunciado](../enunciado.pdf) y [evaluador oficial](eval_funcs.R) |
