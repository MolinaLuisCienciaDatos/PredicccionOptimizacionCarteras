.entorno_local_entrega5 <- function() {
  list(
    getPred_base = .getPred_base_base,
    getPred_ts = getPred_ts,
    extraer_residuos_e2 = extraer_residuos_e2,
    construir_covarianza_ewma_x4 = construir_covarianza_ewma_x4,
    getAlphaMV = getAlphaMV,
    getAlphaLog = getAlphaLog,
    getAlphaU = getAlphaU,
    getAlpha_ts = getAlpha_ts,
    getChecks = getChecks,
    getPredMetrics = getPredMetrics,
    resumenEstrategia = resumenEstrategia
  )
}

.metricas_covarianza_entrega5 <- function(pred, Y, modelo) {
  Y <- .eval_matrix(Y)
  errores <- Y - pred$mu_hat
  sigma_media <- apply(pred$Sigma_hat, c(1L, 2L), mean)
  segundo_momento <- crossprod(errores) / nrow(errores)
  correlacion_predicha <- Reduce(`+`, lapply(seq_len(nrow(Y)), function(t) {
    stats::cov2cor(pred$Sigma_hat[, , t])
  })) / nrow(Y)
  correlacion_observada <- stats::cov2cor(segundo_momento)
  ratios_varianza <- diag(segundo_momento) / diag(sigma_media)
  fila <- data.frame(
    modelo = modelo,
    NLL_gaussiana_multivariante = .nll_multivariante_entrega4(pred, Y),
    RMSE_segundo_momento_covarianza = sqrt(mean((sigma_media - segundo_momento)^2)),
    RMSE_correlacion = sqrt(mean((correlacion_predicha - correlacion_observada)^2)),
    stringsAsFactors = FALSE
  )
  for (i in seq_len(5L)) {
    fila[[paste0("ratio_varianza_observada_pronosticada_X", i)]] <- ratios_varianza[i]
  }
  fila
}

.evaluar_carteras_externas_entrega5 <- function(
    pred, Y, rent_adaptativa, entorno, modelo) {
  Y <- .eval_matrix(Y)
  optimizadores <- list(
    MV = entorno$getAlphaMV,
    LOG = entorno$getAlphaLog
  )
  pesos <- lapply(optimizadores, function(optimizador) {
    entorno$getAlpha_ts(pred$mu_hat, pred$Sigma_hat, optimizador)
  })
  activos <- paste0("X", 1:5)
  filas_rent <- rent_adaptativa$pesos_diarios[
    rent_adaptativa$pesos_diarios$ventana == "externa", , drop = FALSE
  ]
  if (!identical(filas_rent$observacion, seq.int(259L, 258L + nrow(Y)))) {
    stop("Los pesos RENT adaptativos no coinciden con la ventana externa.",
         call. = FALSE)
  }
  pesos$RENT <- as.matrix(filas_rent[paste0("peso_", activos)])
  colnames(pesos$RENT) <- activos
  observacion <- seq.int(259L, 258L + nrow(Y))
  resumen <- do.call(rbind, lapply(names(pesos), function(estrategia) {
    retornos <- rowSums(pesos[[estrategia]] * Y)
    data.frame(
      modelo = modelo,
      estrategia = estrategia,
      t(entorno$resumenEstrategia(as.numeric(retornos))),
      row.names = NULL,
      check.names = FALSE
    )
  }))
  pesos_largos <- do.call(rbind, lapply(names(pesos), function(estrategia) {
    w <- pesos[[estrategia]]
    if (is.null(colnames(w))) colnames(w) <- activos
    data.frame(
      modelo = modelo,
      estrategia = estrategia,
      observacion = observacion,
      w,
      row.names = NULL,
      check.names = FALSE
    )
  }))
  retornos_diarios <- do.call(rbind, lapply(names(pesos), function(estrategia) {
    data.frame(
      modelo = modelo,
      estrategia = estrategia,
      observacion = observacion,
      retorno = rowSums(pesos[[estrategia]] * Y),
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  }))
  list(resumen = resumen, pesos = pesos_largos, retornos = retornos_diarios)
}

.validar_predicciones_entrega5 <- function(pred, n, nombre) {
  if (!is.list(pred) || !is.matrix(pred$mu_hat) ||
      !identical(dim(pred$mu_hat), c(n, 5L)) ||
      !is.array(pred$Sigma_hat) ||
      !identical(dim(pred$Sigma_hat), c(5L, 5L, n)) ||
      any(!is.finite(pred$mu_hat)) || any(!is.finite(pred$Sigma_hat))) {
    stop("Predicciones ", nombre, " mal formadas.", call. = FALSE)
  }
  for (t in seq_len(n)) .eval_moments(pred$mu_hat[t, ], pred$Sigma_hat[, , t])
  p <- pred$prob_favorable_X3
  if (is.null(p)) p <- rep(NA_real_, n)
  if (!is.numeric(p) || !is.null(dim(p)) || length(p) != n ||
      any(is.nan(p)) || any(is.infinite(p)) ||
      any(is.finite(p) & (p < 0 | p > 1))) {
    stop("Probabilidades de estado X3 ", nombre, " mal formadas.",
         call. = FALSE)
  }
  as.numeric(p)
}

.calcular_pesos_rent_adaptativa_entrega5 <- function(pred, entorno, nombre) {
  n <- nrow(pred$mu_hat)
  probabilidad <- .validar_predicciones_entrega5(pred, n, nombre)
  gamma_U <- gamma_por_probabilidad_x3(probabilidad)
  pesos <- matrix(NA_real_, n, 5L,
                  dimnames = list(NULL, paste0("X", 1:5)))
  for (t in seq_len(n)) {
    w <- as.numeric(entorno$getAlphaU(
      pred$mu_hat[t, ], pred$Sigma_hat[, , t], gamma_U = gamma_U[t]
    ))
    if (!isTRUE(getChecks(w))) {
      stop("RENT adaptativa produjo pesos no factibles.", call. = FALSE)
    }
    pesos[t, ] <- w
  }
  list(prob_favorable_X3 = probabilidad, gamma_U = gamma_U, pesos = pesos)
}

.evaluar_rent_adaptativa_entrega5 <- function(
    pred_internas, pred_externas, Y, entorno) {
  Y <- .eval_matrix(Y)
  if (nrow(Y) != 172L) {
    stop("Y debe contener 172 retornos para la trayectoria RENT.",
         call. = FALSE)
  }
  rent_internas <- .calcular_pesos_rent_adaptativa_entrega5(
    pred_internas, entorno, "internas"
  )
  rent_externas <- .calcular_pesos_rent_adaptativa_entrega5(
    pred_externas, entorno, "externas"
  )

  observacion <- seq.int(207L, 378L)
  ventana <- ifelse(observacion <= 258L, "interna", "externa")
  probabilidad <- c(
    rent_internas$prob_favorable_X3,
    rent_externas$prob_favorable_X3
  )
  gamma_U <- c(rent_internas$gamma_U, rent_externas$gamma_U)
  pesos <- rbind(rent_internas$pesos, rent_externas$pesos)
  colnames(pesos) <- paste0("peso_X", 1:5)
  retornos <- rowSums(pesos * Y)

  gamma_diario <- data.frame(
    ventana = ventana,
    observacion = observacion,
    prob_favorable_X3 = probabilidad,
    gamma_U = gamma_U,
    probabilidad_disponible = is.finite(probabilidad),
    stringsAsFactors = FALSE
  )
  pesos_diarios <- data.frame(
    ventana = ventana, observacion = observacion, pesos,
    row.names = NULL, check.names = FALSE
  )
  retornos_diarios <- data.frame(
    ventana = ventana, observacion = observacion, retorno_bruto = retornos,
    stringsAsFactors = FALSE
  )
  ventanas <- c("interna", "externa", "completa")
  resumen <- do.call(rbind, lapply(ventanas, function(nombre_ventana) {
    idx <- if (nombre_ventana == "completa") {
      seq_along(retornos)
    } else {
      which(ventana == nombre_ventana)
    }
    metricas <- entorno$resumenEstrategia(retornos[idx])
    data.frame(
      ventana = nombre_ventana,
      retorno_acumulado = unname(metricas[["rendimiento_acumulado"]]),
      media = unname(metricas[["media"]]),
      volatilidad = unname(metricas[["desviacion"]]),
      log_crecimiento = unname(metricas[["log_crecimiento"]]),
      max_drawdown = unname(metricas[["max_drawdown"]]),
      stringsAsFactors = FALSE
    )
  }))
  list(
    resumen = resumen,
    retornos_diarios = retornos_diarios,
    pesos_diarios = pesos_diarios,
    gamma_diario = gamma_diario
  )
}

.imprimir_resumen_carteras_entrega5 <- function(resumen) {
  metricas <- c(
    "rendimiento_acumulado", "media", "desviacion",
    "log_crecimiento", "max_drawdown"
  )
  for (estrategia in c("MV", "LOG", "RENT")) {
    fila <- resumen[resumen$estrategia == estrategia, metricas, drop = FALSE]
    cat("\nInciso:", estrategia, "\n")
    print(unlist(fila, use.names = TRUE))
  }
}

.crear_resultado_entrega5 <- function(
    ajuste, pred, metricas_prediccion, metricas_covarianza,
    carteras, resumen_reglas, rent_adaptativa) {
  list(
    ajuste_lambda = ajuste,
    regla_elegida = ajuste$regla_elegida,
    predicciones = pred,
    metricas_prediccion = metricas_prediccion,
    metricas_covarianza = metricas_covarianza,
    resumen_cartera = carteras$resumen,
    pesos = carteras$pesos,
    retornos_diarios = carteras$retornos,
    resumen_reglas = resumen_reglas,
    rent_adaptativa = rent_adaptativa
  )
}

.getPred_base_calibrado_entrega5 <- crear_predictor_calibrado_entrega5(
  .entorno_local_entrega5()
)
getPred_base <- .getPred_base_calibrado_entrega5
