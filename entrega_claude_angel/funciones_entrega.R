# =============================================================================
# Proyecto: predicción y optimización de carteras · Estadística y Optimización 2026-2027
# Solo R base + 'stats'.
#
# Funciones de la entrega [enunciado, p. 2]:
#   getPred(X_train, X_test_past = NULL) -> list(mu_hat, Sigma_hat)
#   getAlphaMV(mu, Sigma), getAlphaLog(mu, Sigma), utilidadU(w, mu, Sigma), getAlphaU(mu, Sigma)
#
# Resumen del modelo (justificación en tests/ y en el informe):
#  * X1, X2, X5: VAR(1) por MCO (parámetros estables: sin cortes estructurales, t08).
#  * X3: AR(1) cuyo coeficiente cambia de signo (+phi / -phi, |phi| ~ 0.74) en regímenes de
#    duración casi fija (~83 días, t06-t07). Se estima con un HMM (EM) y la probabilidad del
#    régimen de mañana sale de un filtro semi-Markov (HSMM) con la distribución de duraciones
#    de los regímenes ya completados (t15).
#  * X4: errores GARCH(1,1) (fuerte agrupamiento de la volatilidad, t10-t11). Media = promedio
#    de dos modelos ponderados por 1/h_t: AR(1) con phi constante y AR(1) con dos regímenes de
#    phi (~0.47 / ~0.06, duraciones ~115-125 días; HMM + HSMM, t13, t23-t25). La mezcla es la
#    opción más robusta en el banco de simulación (t30).
#  * Covarianza: correlación constante (CCC-GARCH: residuos de X4 estandarizados, t40-t41);
#    varianzas: constantes (X1, X2, X5), predictiva del HSMM (X3) y GARCH + incertidumbre de
#    régimen (X4).
#  * Optimizadores: QP exacto en el símplex por enumeración de soportes (MV) y SQP con
#    subproblema QP exacto (Log y utilidadU). Inciso 3: Kelly fraccional, gamma_U = 3 (t30, t35-t36).
# =============================================================================


## ---- utilidades ----
.activos <- paste0("X", 1:5)

.a_matriz <- function(datos) {
  if (is.null(datos)) return(NULL)
  if (is.data.frame(datos) && all(.activos %in% names(datos))) datos <- datos[.activos]
  datos <- as.matrix(datos)
  if (nrow(datos) == 0) return(NULL)
  storage.mode(datos) <- "double"
  datos
}

# Mínimos cuadrados (ponderados) con predicción para la fila regresores_nuevos
.mcp <- function(respuesta, regresores, regresores_nuevos, pesos = rep(1, length(respuesta))) {
  coeficientes <- solve(crossprod(regresores * pesos, regresores), crossprod(regresores * pesos, respuesta))
  list(prediccion = sum(regresores_nuevos * coeficientes),
       residuos = drop(respuesta - regresores %*% coeficientes),
       coeficientes = coeficientes)
}

# GARCH(1,1) con varianza objetivo (omega = varianza_muestral (1 - alpha - beta)), ajustado por
# cuasi-verosimilitud. parametros = c(omega, alpha, beta).
.garch_filtro <- function(residuos, parametros) {    # devuelve h_1, ..., h_{n_obs+1}
  n_obs <- length(residuos); varianzas <- numeric(n_obs + 1); varianzas[1] <- var(residuos)
  for (dia in 1:n_obs) {
    varianzas[dia + 1] <- parametros[1] + parametros[2] * residuos[dia]^2 + parametros[3] * varianzas[dia]
  }
  varianzas
}
.garch_ajuste <- function(residuos) {
  varianza_muestral <- var(residuos)
  menos_logverosimilitud <- function(parametros_libres) {
    alpha_arch <- plogis(parametros_libres[2]) * 0.3
    beta_garch <- plogis(parametros_libres[3]) * (0.999 - alpha_arch)
    varianzas <- .garch_filtro(residuos, c(varianza_muestral * (1 - alpha_arch - beta_garch), alpha_arch, beta_garch))[seq_along(residuos)]
    0.5 * sum(log(varianzas) + residuos^2 / varianzas)
  }
  optimo <- optim(c(0, qlogis(0.2), qlogis(0.9)), menos_logverosimilitud, method = "Nelder-Mead",
                  control = list(maxit = 400))
  alpha_arch <- plogis(optimo$par[2]) * 0.3
  beta_garch <- plogis(optimo$par[3]) * (0.999 - alpha_arch)
  c(varianza_muestral * (1 - alpha_arch - beta_garch), alpha_arch, beta_garch)
}


## ---- x3-regimenes ----
# HMM de 2 estados para y_t = c + s_t phi y_{t-1} + sigma e_t, s_t en {+1, -1}.
# respuesta = y_t, retardo = y_{t-1}. Devuelve las probabilidades suavizadas y filtradas de
# cada régimen (columna 1: +phi, columna 2: -phi).
.hmm_fb <- function(respuesta, retardo, intercepto, phi, sigma, prob_permanencia) {
  n_obs <- length(respuesta)
  verosimilitudes <- cbind(dnorm(respuesta, intercepto + phi * retardo, sigma),
                           dnorm(respuesta, intercepto - phi * retardo, sigma)) + 1e-300
  matriz_transicion <- matrix(c(prob_permanencia, 1 - prob_permanencia, 1 - prob_permanencia, prob_permanencia), 2, 2)
  prob_filtradas <- prob_predichas <- matrix(0, n_obs, 2); prob_siguiente <- c(.5, .5)
  for (dia in 1:n_obs) {
    prob_predichas[dia, ] <- prob_siguiente
    conjunta <- prob_siguiente * verosimilitudes[dia, ]
    prob_filtradas[dia, ] <- conjunta / sum(conjunta)
    prob_siguiente <- drop(prob_filtradas[dia, ] %*% matriz_transicion)
  }
  prob_suavizadas <- prob_filtradas
  for (dia in (n_obs - 1):1) {
    prob_suavizadas[dia, ] <- prob_filtradas[dia, ] *
      drop(matriz_transicion %*% (prob_suavizadas[dia + 1, ] / prob_predichas[dia + 1, ]))
  }
  list(prob_suavizadas = prob_suavizadas / rowSums(prob_suavizadas), prob_filtradas = prob_filtradas)
}

# EM con transición fija: devuelve intercepto, phi (> 0), sigma y probabilidades suavizadas/filtradas
.x3_em <- function(respuesta, retardo, prob_permanencia = 0.97, n_iter = 30) {
  # en AR(1) con signo alterno, rho_2 = phi^2
  autocorr_orden2 <- sum(respuesta[-1] * retardo[-length(retardo)]) / sum(retardo^2)
  phi <- sqrt(max(min(autocorr_orden2, 0.95), 0.05)); intercepto <- mean(respuesta); sigma <- sd(respuesta) * 0.8
  for (iter in 1:n_iter) {
    hmm <- .hmm_fb(respuesta, retardo, intercepto, phi, sigma, prob_permanencia)
    pesos <- c(hmm$prob_suavizadas[, 1], hmm$prob_suavizadas[, 2])
    regresores_apilados <- cbind(1, c(retardo, -retardo)); respuesta_apilada <- c(respuesta, respuesta)
    coeficientes <- solve(crossprod(regresores_apilados * pesos, regresores_apilados),
                          crossprod(regresores_apilados * pesos, respuesta_apilada))
    intercepto <- coeficientes[1]; phi <- coeficientes[2]
    sigma <- sqrt(sum(pesos * (respuesta_apilada - regresores_apilados %*% coeficientes)^2) / length(respuesta))
  }
  phi <- abs(phi)
  hmm <- .hmm_fb(respuesta, retardo, intercepto, phi, sigma, prob_permanencia)
  list(intercepto = intercepto, phi = phi, sigma = sigma,
       prob_suavizadas = hmm$prob_suavizadas, prob_filtradas = hmm$prob_filtradas)
}

# Duraciones de los regímenes completos (rachas del camino suavizado). Las rachas interiores
# más cortas que racha_minima son parpadeos y se funden con sus vecinas (que, con 2 estados,
# son del mismo régimen). La primera racha (censurada por la izquierda) y la última (en curso)
# no se funden ni se cuentan como completas: una primera racha corta es normal y fundirla
# borraría la duración completa siguiente (t44).
.duraciones <- function(prob_suavizadas, racha_minima = 8) {
  longitudes <- rle(ifelse(prob_suavizadas[, 1] >= 0.5, 1, 2))$lengths
  repeat {
    n_rachas <- length(longitudes); if (n_rachas <= 2) break
    rachas_cortas <- which(longitudes[2:(n_rachas - 1)] < racha_minima)
    if (!length(rachas_cortas)) break
    i_corta <- rachas_cortas[which.min(longitudes[rachas_cortas + 1])] + 1   # la racha interior más corta
    longitudes <- c(longitudes[seq_len(i_corta - 2)],
                    longitudes[i_corta - 1] + longitudes[i_corta] + longitudes[i_corta + 1],
                    longitudes[-seq_len(i_corta + 1)])
  }
  if (length(longitudes) > 2) longitudes[2:(length(longitudes) - 1)] else integer(0)
}

# Riesgo de cambio h(d) tras d días en el régimen: normal discretizada con la media y la
# desviación (>= sd_minima) de las duraciones completas; acotado en [riesgo_minimo, riesgo_maximo].
# Sin duraciones completas, o si el régimen dura ya mucho más de lo esperado: Markov
# (1 - prob_permanencia).
.hazard <- function(duraciones_completas, duracion_maxima, prob_permanencia, sd_minima = 3,
                    riesgo_minimo = 0.005, riesgo_maximo = 0.5) {
  if (length(duraciones_completas) == 0) return(rep(1 - prob_permanencia, duracion_maxima))
  duracion_media <- mean(duraciones_completas)
  duracion_sd <- if (length(duraciones_completas) >= 2) max(sd(duraciones_completas), sd_minima) else 2 * sd_minima
  dias <- 1:duracion_maxima
  prob_supervivencia <- pnorm((dias - 0.5 - duracion_media) / duracion_sd, lower.tail = FALSE)   # P(D >= d)
  riesgo <- (prob_supervivencia - pnorm((dias + 0.5 - duracion_media) / duracion_sd, lower.tail = FALSE)) /
    pmax(prob_supervivencia, 1e-12)
  riesgo <- pmin(pmax(riesgo, riesgo_minimo), riesgo_maximo)
  riesgo[dias > duracion_media + 4 * duracion_sd] <- 1 - prob_permanencia
  riesgo
}

# Filtro hacia delante del HSMM (estado = régimen x días en el régimen); P(régimen de mañana)
.hsmm_filtro <- function(verosimilitudes, riesgo, duracion_maxima) {
  # prob_estado[d, k]: probabilidad de estar en el régimen k y llevar d días en él
  prob_estado <- matrix(1 / (2 * duracion_maxima), duracion_maxima, 2)
  for (dia in seq_len(nrow(verosimilitudes))) {
    prob_estado <- sweep(prob_estado, 2, verosimilitudes[dia, ], "*"); prob_estado <- prob_estado / sum(prob_estado)
    masa_que_cambia <- prob_estado * riesgo; masa_que_sigue <- prob_estado * (1 - riesgo)
    prob_estado_siguiente <- matrix(0, duracion_maxima, 2)
    prob_estado_siguiente[2:duracion_maxima, ] <- masa_que_sigue[1:(duracion_maxima - 1), ]
    prob_estado_siguiente[duracion_maxima, ] <- prob_estado_siguiente[duracion_maxima, ] + masa_que_sigue[duracion_maxima, ]
    prob_estado_siguiente[1, 1] <- sum(masa_que_cambia[, 2]); prob_estado_siguiente[1, 2] <- sum(masa_que_cambia[, 1])
    prob_estado <- prob_estado_siguiente
  }
  prob_regimen <- colSums(prob_estado); prob_regimen / sum(prob_regimen)
}

.x3_prediccion <- function(serie_x3, prob_permanencia = 0.97, duracion_maxima = 400) {
  n_obs <- length(serie_x3); respuesta <- serie_x3[2:n_obs]; retardo <- serie_x3[1:(n_obs - 1)]
  ajuste_em <- .x3_em(respuesta, retardo, prob_permanencia)
  riesgo <- .hazard(.duraciones(ajuste_em$prob_suavizadas), duracion_maxima, prob_permanencia)
  verosimilitudes <- cbind(dnorm(respuesta, ajuste_em$intercepto + ajuste_em$phi * retardo, ajuste_em$sigma),
                           dnorm(respuesta, ajuste_em$intercepto - ajuste_em$phi * retardo, ajuste_em$sigma)) + 1e-300
  prob_regimen <- .hsmm_filtro(verosimilitudes, riesgo, duracion_maxima)
  signo_esperado <- prob_regimen[1] - prob_regimen[2]                   # E[s_{n+1}]
  matriz_transicion <- matrix(c(prob_permanencia, 1 - prob_permanencia, 1 - prob_permanencia, prob_permanencia), 2, 2)
  prob_predichas <- rbind(c(.5, .5), ajuste_em$prob_filtradas[-length(respuesta), , drop = FALSE] %*% matriz_transicion)
  list(media = ajuste_em$intercepto + ajuste_em$phi * signo_esperado * serie_x3[n_obs],
       # la varianza incluye la incertidumbre de régimen
       varianza = ajuste_em$sigma^2 + ajuste_em$phi^2 * serie_x3[n_obs]^2 * (1 - signo_esperado^2),
       # errores de predicción a un paso
       residuos = respuesta - (ajuste_em$intercepto + ajuste_em$phi * (prob_predichas[, 1] - prob_predichas[, 2]) * retardo))
}


## ---- x4-regimenes ----
# X4: AR(1) cuyo coeficiente alterna entre un régimen "alto" (phi ~ 0.47) y uno "bajo"
# (phi ~ 0.06) con duraciones de ~115-125 días (t13, t23-t25). HMM de 2 estados con
# (c_k, phi_k) propios y errores heterocedásticos (pesos GARCH), por EM; probabilidad del
# régimen de mañana con el mismo filtro semi-Markov que X3.
# coeficientes: matriz 2 x 2 (fila 1: intercepto, fila 2: phi; columna = régimen).
.x4_em <- function(respuesta, retardo, pesos, prob_permanencia = 0.99, n_iter = 40) {
  n_obs <- length(respuesta)
  producto_suavizado <- as.numeric(stats::filter(respuesta * retardo, rep(1 / 41, 41), sides = 2))
  producto_suavizado[is.na(producto_suavizado)] <- mean(respuesta * retardo)
  prob_suavizadas <- cbind(producto_suavizado > median(producto_suavizado),
                           producto_suavizado <= median(producto_suavizado)) * 0.9 + 0.05
  matriz_transicion <- matrix(c(prob_permanencia, 1 - prob_permanencia, 1 - prob_permanencia, prob_permanencia), 2, 2)
  regresores <- cbind(1, retardo)
  for (iter in 1:n_iter) {
    coeficientes <- sapply(1:2, function(regimen) {
      pesos_regimen <- prob_suavizadas[, regimen] * pesos
      solve(crossprod(regresores * pesos_regimen, regresores), crossprod(regresores * pesos_regimen, respuesta))
    })
    medias_regimen <- regresores %*% coeficientes
    sigma <- sqrt(sum(prob_suavizadas * (respuesta - medias_regimen)^2 * pesos) / n_obs)
    sd_diaria <- sigma / sqrt(pesos)
    verosimilitudes <- cbind(dnorm(respuesta, medias_regimen[, 1], sd_diaria),
                             dnorm(respuesta, medias_regimen[, 2], sd_diaria)) + 1e-300
    prob_filtradas <- prob_predichas <- matrix(0, n_obs, 2); prob_siguiente <- c(.5, .5)
    for (dia in 1:n_obs) {
      prob_predichas[dia, ] <- prob_siguiente
      conjunta <- prob_siguiente * verosimilitudes[dia, ]
      prob_filtradas[dia, ] <- conjunta / sum(conjunta)
      prob_siguiente <- drop(prob_filtradas[dia, ] %*% matriz_transicion)
    }
    prob_suavizadas <- prob_filtradas
    for (dia in (n_obs - 1):1) {
      prob_suavizadas[dia, ] <- prob_filtradas[dia, ] *
        drop(matriz_transicion %*% (prob_suavizadas[dia + 1, ] / prob_predichas[dia + 1, ]))
    }
    prob_suavizadas <- prob_suavizadas / rowSums(prob_suavizadas)
  }
  if (coeficientes[2, 1] < coeficientes[2, 2]) {          # régimen 1 = phi alto
    coeficientes <- coeficientes[, 2:1]; prob_suavizadas <- prob_suavizadas[, 2:1]
    prob_filtradas <- prob_filtradas[, 2:1]; verosimilitudes <- verosimilitudes[, 2:1]
  }
  list(coeficientes = coeficientes, prob_suavizadas = prob_suavizadas, prob_filtradas = prob_filtradas,
       verosimilitudes = verosimilitudes, matriz_transicion = matriz_transicion)
}

.x4_prediccion <- function(serie_x4, varianzas_garch, prob_permanencia = 0.99, duracion_maxima = 500) {
  n_obs <- length(serie_x4); respuesta <- serie_x4[2:n_obs]; retardo <- serie_x4[1:(n_obs - 1)]
  pesos <- mean(varianzas_garch) / varianzas_garch
  ajuste_em <- .x4_em(respuesta, retardo, pesos, prob_permanencia)
  riesgo <- .hazard(.duraciones(ajuste_em$prob_suavizadas, racha_minima = 15), duracion_maxima, prob_permanencia,
                    sd_minima = 4, riesgo_minimo = 0.003)
  prob_regimen <- .hsmm_filtro(ajuste_em$verosimilitudes, riesgo, duracion_maxima)
  media_por_regimen <- ajuste_em$coeficientes[1, ] + ajuste_em$coeficientes[2, ] * serie_x4[n_obs]
  media <- sum(prob_regimen * media_por_regimen)
  prob_predichas <- rbind(c(.5, .5), ajuste_em$prob_filtradas[-length(respuesta), , drop = FALSE] %*% ajuste_em$matriz_transicion)
  list(media = media, varianza_regimen = sum(prob_regimen * (media_por_regimen - media)^2),
       residuos = respuesta - rowSums(prob_predichas * (cbind(1, retardo) %*% ajuste_em$coeficientes)))
}


## ---- getPred ----
getPred <- function(X_train, X_test_past = NULL) {
  rendimientos <- rbind(.a_matriz(X_train), .a_matriz(X_test_past)); n_obs <- nrow(rendimientos)
  colnames(rendimientos) <- .activos
  regresores_var <- cbind(1, rendimientos[1:(n_obs - 1), ]); regresores_manana <- c(1, rendimientos[n_obs, ])
  medias <- numeric(5); residuos <- matrix(NA_real_, n_obs - 1, 5)

  # X1, X2, X5: VAR(1)
  for (activo in c(1, 2, 5)) {
    ajuste_var <- .mcp(rendimientos[2:n_obs, activo], regresores_var, regresores_manana)
    medias[activo] <- ajuste_var$prediccion; residuos[, activo] <- ajuste_var$residuos
  }

  # X3: AR(1) con régimen de signo (HSMM)
  pred_x3 <- tryCatch(.x3_prediccion(rendimientos[, 3]), error = function(condicion) NULL)
  if (is.null(pred_x3) || !all(is.finite(c(pred_x3$media, pred_x3$varianza))) || pred_x3$varianza <= 0) {
    ajuste_var_x3 <- .mcp(rendimientos[2:n_obs, 3], regresores_var, regresores_manana)
    pred_x3 <- list(media = ajuste_var_x3$prediccion, varianza = var(ajuste_var_x3$residuos),
                    residuos = ajuste_var_x3$residuos)
  }
  medias[3] <- pred_x3$media; residuos[, 3] <- pred_x3$residuos

  # X4: promedio de dos modelos (cada uno con pesos GARCH): AR(1) con phi constante y
  # AR(1) con dos regímenes de phi (HSMM). La combinación protege frente al error de modelo:
  # en simulación pierde muy poco si los regímenes no existen y gana si existen (t30).
  respuesta_x4 <- rendimientos[2:n_obs, 4]
  regresores_x4 <- cbind(1, rendimientos[1:(n_obs - 1), 4]); regresores_x4_manana <- c(1, rendimientos[n_obs, 4])
  ajuste_mco_x4 <- .mcp(respuesta_x4, regresores_x4, regresores_x4_manana)
  varianzas_garch <- .garch_filtro(ajuste_mco_x4$residuos, .garch_ajuste(ajuste_mco_x4$residuos))
  pred_x4_ar1 <- .mcp(respuesta_x4, regresores_x4, regresores_x4_manana, 1 / varianzas_garch[1:(n_obs - 1)])
  pred_x4_regimen <- tryCatch(.x4_prediccion(rendimientos[, 4], varianzas_garch[1:(n_obs - 1)]),
                              error = function(condicion) NULL)
  if (is.null(pred_x4_regimen) || !all(is.finite(c(pred_x4_regimen$media, pred_x4_regimen$varianza_regimen)))) {
    pred_x4_regimen <- list(media = pred_x4_ar1$prediccion, varianza_regimen = 0)
  }
  medias[4] <- 0.5 * pred_x4_ar1$prediccion + 0.5 * pred_x4_regimen$media
  residuos[, 4] <- pred_x4_ar1$residuos

  # Covarianza: correlación constante de los residuos; varianzas específicas para X3 y X4
  # (CCC-GARCH: la correlación se estima con los residuos de X4 estandarizados por su GARCH)
  varianzas_garch_residuos <- .garch_filtro(residuos[, 4], .garch_ajuste(residuos[, 4]))
  residuos_estandarizados <- residuos
  residuos_estandarizados[, 4] <- residuos[, 4] / sqrt(varianzas_garch_residuos[1:(n_obs - 1)])
  correlaciones <- cov2cor(cov(residuos_estandarizados)); desviaciones <- apply(residuos, 2, sd)
  desviaciones[3] <- sqrt(pred_x3$varianza)
  desviaciones[4] <- sqrt(varianzas_garch_residuos[n_obs] + pred_x4_regimen$varianza_regimen)
  Sigma <- diag(desviaciones) %*% correlaciones %*% diag(desviaciones)
  Sigma <- (Sigma + t(Sigma)) / 2
  dimnames(Sigma) <- list(.activos, .activos)
  list(mu_hat = setNames(medias, .activos), Sigma_hat = Sigma)
}


## ---- optimizacion ----
# QP exacto: min 1/2 w' termino_cuadratico w + termino_lineal' w  s.a. sum(w) = 1, w >= 0.
# Se enumeran los 2^n - 1 soportes posibles; en cada uno se resuelve el sistema KKT con
# igualdades y se comprueban la factibilidad (w >= 0) y el signo de los multiplicadores de las
# restricciones activas.
qp_simplex_exacto <- function(termino_cuadratico, termino_lineal) {
  n_activos <- length(termino_lineal)
  termino_cuadratico <- (termino_cuadratico + t(termino_cuadratico)) / 2
  termino_cuadratico <- termino_cuadratico + diag(1e-12 * max(abs(diag(termino_cuadratico)), 1e-12), n_activos)
  mejores_pesos <- NULL; mejor_objetivo <- Inf
  for (mascara in 1:(2^n_activos - 1)) {
    soporte <- which(bitwAnd(mascara, 2^(0:(n_activos - 1))) > 0); tam_soporte <- length(soporte)
    matriz_kkt <- rbind(cbind(termino_cuadratico[soporte, soporte, drop = FALSE], 1), c(rep(1, tam_soporte), 0))
    solucion <- tryCatch(solve(matriz_kkt, c(-termino_lineal[soporte], 1)), error = function(condicion) NULL)
    if (is.null(solucion)) next
    pesos_soporte <- solucion[1:tam_soporte]; mult_suma_uno <- solucion[tam_soporte + 1]
    if (any(pesos_soporte < -1e-12)) next
    pesos <- numeric(n_activos); pesos[soporte] <- pesos_soporte
    mult_no_negatividad <- drop(termino_cuadratico %*% pesos) + termino_lineal + mult_suma_uno
    if (tam_soporte < n_activos && any(mult_no_negatividad[-soporte] < -1e-10)) next
    objetivo <- 0.5 * sum(pesos * (termino_cuadratico %*% pesos)) + sum(termino_lineal * pesos)
    if (objetivo < mejor_objetivo) { mejor_objetivo <- objetivo; mejores_pesos <- pesos }
  }
  if (is.null(mejores_pesos)) { mejores_pesos <- numeric(n_activos); mejores_pesos[which.min(termino_lineal)] <- 1 }
  .limpiar(mejores_pesos)
}

.limpiar <- function(pesos) { pesos[pesos < 0] <- 0; pesos / sum(pesos) }

# SQP para max utilidad(w) en el símplex: modelo cuadrático (hessiano forzado a definido
# negativo), subproblema resuelto con qp_simplex_exacto y búsqueda lineal de Armijo.
# Si no se dan gradiente/hessiano se usan diferencias centradas sobre la utilidad.
sqp_simplex <- function(utilidad, pesos_iniciales, gradiente = NULL, hessiano = NULL, tolerancia = 1e-11,
                        max_iter = 100, paso_dif = 1e-5) {
  n_activos <- length(pesos_iniciales); incrementos <- diag(paso_dif, n_activos)
  if (is.null(gradiente)) gradiente <- function(pesos) vapply(1:n_activos, function(activo)
    (utilidad(pesos + incrementos[, activo]) - utilidad(pesos - incrementos[, activo])) / (2 * paso_dif), 0)
  if (is.null(hessiano)) hessiano <- function(pesos) {
    hess <- sapply(1:n_activos, function(activo)
      (gradiente(pesos + incrementos[, activo]) - gradiente(pesos - incrementos[, activo])) / (2 * paso_dif))
    (hess + t(hess)) / 2
  }
  pesos <- pesos_iniciales
  for (iter in 1:max_iter) {
    grad <- gradiente(pesos)
    curvatura <- -hessiano(pesos); curvatura <- (curvatura + t(curvatura)) / 2     # minimizamos -utilidad
    autovalores <- eigen(curvatura, symmetric = TRUE, only.values = TRUE)$values
    if (min(autovalores) <= 1e-10 * max(abs(autovalores), 1e-12)) {
      curvatura <- curvatura + diag(abs(min(autovalores)) + 1e-8 * max(abs(autovalores), 1e-8), n_activos)
    }
    direccion <- qp_simplex_exacto(curvatura, -grad - drop(curvatura %*% pesos)) - pesos
    if (max(abs(direccion)) <= tolerancia) break
    paso <- 1; utilidad_actual <- utilidad(pesos); pendiente <- sum(grad * direccion)
    while (utilidad(pesos + paso * direccion) < utilidad_actual + 1e-4 * paso * pendiente && paso > 1e-10) paso <- paso / 2
    pesos <- pesos + paso * direccion
    if (abs(utilidad(pesos) - utilidad_actual) <= 1e-15 * max(1, abs(utilidad_actual))) break
  }
  .limpiar(pesos)
}


## ---- getAlphaMV ----
# Inciso 1: max m - 30/2 v  <=>  min 1/2 w'(30 Sigma)w - mu'w
getAlphaMV <- function(mu, Sigma) {
  mu <- as.numeric(mu); Sigma <- as.matrix(Sigma)
  qp_simplex_exacto(30 * Sigma, -mu)
}


## ---- getAlphaLog ----
# Inciso 2: max log(1 + m) - 30 v / (2 (1 + m)^2), por SQP con gradiente y hessiano exactos.
# riqueza_media = 1 + m (m = w'mu), varianza_cartera = v = w'Sigma w.
getAlphaLog <- function(mu, Sigma) {
  aversion_riesgo <- 30
  mu <- as.numeric(mu); Sigma <- as.matrix(Sigma); Sigma <- (Sigma + t(Sigma)) / 2
  utilidad <- function(pesos) {
    riqueza_media <- 1 + sum(pesos * mu); if (riqueza_media <= 0) return(-Inf)
    log(riqueza_media) - aversion_riesgo * drop(crossprod(pesos, Sigma %*% pesos)) / (2 * riqueza_media^2)
  }
  gradiente <- function(pesos) {
    riqueza_media <- 1 + sum(pesos * mu); Sigma_pesos <- drop(Sigma %*% pesos); varianza_cartera <- sum(pesos * Sigma_pesos)
    mu / riqueza_media - aversion_riesgo * Sigma_pesos / riqueza_media^2 +
      aversion_riesgo * varianza_cartera * mu / riqueza_media^3
  }
  hessiano <- function(pesos) {
    riqueza_media <- 1 + sum(pesos * mu); Sigma_pesos <- drop(Sigma %*% pesos); varianza_cartera <- sum(pesos * Sigma_pesos)
    -tcrossprod(mu) / riqueza_media^2 - aversion_riesgo * Sigma / riqueza_media^2 +
      2 * aversion_riesgo * (tcrossprod(Sigma_pesos, mu) + tcrossprod(mu, Sigma_pesos)) / riqueza_media^3 -
      3 * aversion_riesgo * varianza_cartera * tcrossprod(mu) / riqueza_media^4
  }
  sqp_simplex(utilidad, getAlphaMV(mu, Sigma), gradiente, hessiano)
}


## ---- utilidadU ----
# Inciso 3: crecimiento logarítmico esperado (criterio de Kelly). Para R con media m y varianza
# v, E[log(1 + R)] ~ log(1 + m) - v / (2 (1 + m)^2) [enunciado, p. 2]. gamma_U = 1 es Kelly puro;
# gamma_U ligeramente mayor (Kelly fraccional) protege frente al error de estimación de mu,
# sobre todo en X4, cuya varianza es ~25 veces la de los demás. w = vector de pesos.
utilidadU <- function(w, mu, Sigma) {
  gamma_U <- 3
  riqueza_media <- 1 + sum(w * mu)
  if (riqueza_media <= 0) return(-Inf)
  varianza_cartera <- drop(crossprod(w, Sigma %*% w))
  log(riqueza_media) - gamma_U * varianza_cartera / (2 * riqueza_media^2)
}


## ---- getAlphaU ----
# Maximiza utilidadU por SQP (derivadas numéricas sobre utilidadU), desde la cartera MV, desde
# los pesos iguales y desde cada vértice del símplex; devuelve la mejor solución encontrada.
getAlphaU <- function(mu, Sigma) {
  mu <- as.numeric(mu); Sigma <- as.matrix(Sigma); Sigma <- (Sigma + t(Sigma)) / 2
  n_activos <- length(mu)
  utilidad <- function(pesos) utilidadU(pesos, mu, Sigma)
  puntos_iniciales <- c(list(getAlphaMV(mu, Sigma), rep(1 / n_activos, n_activos)),
                        lapply(1:n_activos, function(activo) diag(n_activos)[activo, ]))
  soluciones <- lapply(puntos_iniciales, function(inicio) sqp_simplex(utilidad, inicio))
  soluciones[[which.max(vapply(soluciones, utilidad, 0))]]
}
