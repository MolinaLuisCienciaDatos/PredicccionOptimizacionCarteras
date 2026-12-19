crear_predictor_ewma_x4 <- function(ajuste, entorno) {
  lambda_var_X4 <- ajuste$lambda_var_X4
  lambda_cov_X4 <- ajuste$lambda_cov_X4
  force(lambda_var_X4)
  force(lambda_cov_X4)

  function(X_train, X_test_past = NULL) {
    pred_base <- entorno$getPred_base(X_train, X_test_past)
    Y <- X_train
    if (!is.null(X_test_past) && nrow(X_test_past) > 0L) {
      Y <- rbind(Y, X_test_past)
    }
    activos <- paste0("X", 1:5)
    if (is.data.frame(Y) && all(activos %in% names(Y))) Y <- Y[activos]
    Y <- as.matrix(Y)
    colnames(Y) <- activos

    Sigma_ewma <- entorno$construir_covarianza_ewma_x4(
      pred_base$Sigma_hat,
      entorno$extraer_residuos_e2(Y),
      lambda = lambda_cov_X4,
      lambda_var = lambda_var_X4
    )$Sigma
    list(
      mu_hat = pred_base$mu_hat,
      Sigma_hat = Sigma_ewma,
      prob_favorable_X3 = pred_base$prob_favorable_X3
    )
  }
}

.lambda_var_X4_rejilla <- seq(0.80, 0.999, length.out = 41L)
.lambda_cov_X4_intervalo <- c(0.80, 0.999)

.nll_multivariante_entrega4 <- function(pred, Y) {
  Y <- .eval_matrix(Y)
  if (!identical(dim(pred$mu_hat), dim(Y)) ||
      !identical(dim(pred$Sigma_hat), c(5L, 5L, nrow(Y)))) {
    stop("Las predicciones y Y deben tener dimensiones compatibles.",
         call. = FALSE)
  }
  nll <- numeric(nrow(Y))
  for (t in seq_len(nrow(Y))) {
    U <- chol(pred$Sigma_hat[, , t])
    error <- Y[t, ] - pred$mu_hat[t, ]
    error_blanco <- forwardsolve(t(U), error)
    nll[t] <- 0.5 * (
      5 * log(2 * pi) + 2 * sum(log(diag(U))) + sum(error_blanco^2)
    )
  }
  mean(nll)
}

.calcular_covarianzas_internas_entrega4 <- function(
    pred_base, residuos_historial, lambda_var_X4, lambda_cov_X4, entorno) {
  n <- length(residuos_historial)
  Sigma_hat <- array(NA_real_, c(5L, 5L, n))
  for (t in seq_len(n)) {
    Sigma_hat[, , t] <- entorno$construir_covarianza_ewma_x4(
      pred_base$Sigma_hat[, , t],
      residuos_historial[[t]],
      lambda = lambda_cov_X4,
      lambda_var = lambda_var_X4
    )$Sigma
  }
  list(
    mu_hat = pred_base$mu_hat,
    Sigma_hat = Sigma_hat,
    prob_favorable_X3 = pred_base$prob_favorable_X3
  )
}

.elegir_regla_cartera_entrega4 <- function(resumen_nll, resumen_rmse) {
  evaluar <- function(resumen) {
    requeridas <- c(
      "estrategia", "log_crecimiento", "max_drawdown", "NLL_interno"
    )
    if (!is.data.frame(resumen) || nrow(resumen) != 3L ||
        !all(requeridas %in% names(resumen)) ||
        !identical(sort(as.character(resumen$estrategia)),
                   c("LOG", "MV", "RENT")) ||
        any(!is.finite(resumen$log_crecimiento)) ||
        any(!is.finite(resumen$max_drawdown)) ||
        any(!is.finite(resumen$NLL_interno)) ||
        max(resumen$NLL_interno) - min(resumen$NLL_interno) > 1e-12) {
      stop("Cada resumen debe contener MV, LOG y RENT con métricas finitas.",
           call. = FALSE)
    }
    c(
      log_crecimiento = mean(resumen$log_crecimiento),
      max_drawdown = mean(resumen$max_drawdown),
      nll = mean(resumen$NLL_interno)
    )
  }
  nll <- evaluar(resumen_nll)
  rmse <- evaluar(resumen_rmse)
  if (nll[["log_crecimiento"]] > rmse[["log_crecimiento"]] + 1e-12) {
    return("NLL")
  }
  if (rmse[["log_crecimiento"]] > nll[["log_crecimiento"]] + 1e-12) {
    return("RMSE")
  }
  if (nll[["max_drawdown"]] < rmse[["max_drawdown"]] - 1e-12) {
    return("NLL")
  }
  if (rmse[["max_drawdown"]] < nll[["max_drawdown"]] - 1e-12) {
    return("RMSE")
  }
  if (nll[["nll"]] <= rmse[["nll"]]) "NLL" else "RMSE"
}

.evaluar_carteras_internas_entrega4 <- function(pred, Y, entorno) {
  Y <- .eval_matrix(Y)
  if (nrow(Y) != 52L) {
    stop("Y debe contener exactamente 52 filas de selección interna.",
         call. = FALSE)
  }
  optimizadores <- list(
    MV = entorno$getAlphaMV,
    LOG = entorno$getAlphaLog,
    RENT = entorno$getAlphaU
  )
  pesos <- lapply(optimizadores, function(optimizador) {
    entorno$getAlpha_ts(pred$mu_hat, pred$Sigma_hat, optimizador)
  })
  observacion <- seq.int(207L, 206L + nrow(Y))
  nll_interno <- .nll_multivariante_entrega4(pred, Y)
  resumen <- do.call(rbind, lapply(names(pesos), function(estrategia) {
    retornos <- rowSums(pesos[[estrategia]] * Y)
    estadisticas <- entorno$resumenEstrategia(as.numeric(retornos))
    data.frame(
      estrategia = estrategia,
      log_crecimiento = unname(estadisticas[["log_crecimiento"]]),
      max_drawdown = unname(estadisticas[["max_drawdown"]]),
      NLL_interno = nll_interno,
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  }))
  pesos_largos <- do.call(rbind, lapply(names(pesos), function(estrategia) {
    w <- pesos[[estrategia]]
    if (is.null(colnames(w))) colnames(w) <- paste0("X", 1:5)
    data.frame(
      estrategia = estrategia,
      observacion = observacion,
      w,
      row.names = NULL,
      check.names = FALSE
    )
  }))
  retornos_diarios <- do.call(rbind, lapply(names(pesos), function(estrategia) {
    data.frame(
      estrategia = estrategia,
      observacion = observacion,
      retorno = rowSums(pesos[[estrategia]] * Y),
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  }))
  list(resumen = resumen, pesos = pesos_largos, retornos = retornos_diarios)
}

calibrar_modelo_ewma_x4 <- function(X_train, entorno) {
  X_train <- .eval_matrix(X_train)
  if (nrow(X_train) != 258L) {
    stop("X_train debe contener exactamente 258 filas para la partición 206/52.",
         call. = FALSE)
  }
  X_fit <- X_train[1:206, , drop = FALSE]
  X_seleccion <- X_train[207:258, , drop = FALSE]
  pred_base <- entorno$getPred_ts(
    X_fit, X_seleccion, entorno$getPred_base
  )
  residuos_historial <- lapply(seq_len(nrow(X_seleccion)), function(t) {
    historial <- if (t == 1L) {
      X_fit
    } else {
      rbind(X_fit, X_seleccion[seq_len(t - 1L), , drop = FALSE])
    }
    entorno$extraer_residuos_e2(historial)
  })
  innovacion_x4 <- X_seleccion[, 4L] - pred_base$mu_hat[, 4L]
  perfil <- vector("list", length(.lambda_var_X4_rejilla))
  predicciones_perfil <- vector("list", length(.lambda_var_X4_rejilla))
  optimizar <- entorno$optimizar_lambda_cov
  if (is.null(optimizar)) optimizar <- stats::optimize

  for (i in seq_along(.lambda_var_X4_rejilla)) {
    lambda_var <- .lambda_var_X4_rejilla[[i]]
    nll_condicional <- function(lambda_cov) {
      pred <- .calcular_covarianzas_internas_entrega4(
        pred_base, residuos_historial, lambda_var, lambda_cov, entorno
      )
      .nll_multivariante_entrega4(pred, X_seleccion)
    }
    ajuste_cov <- optimizar(
      nll_condicional, interval = .lambda_cov_X4_intervalo
    )
    if (!is.finite(ajuste_cov$objective)) {
      stop("No se pudo ajustar lambda_cov_X4 para lambda_var_X4 = ",
           lambda_var, ".", call. = FALSE)
    }
    lambda_cov <- unname(ajuste_cov$minimum)
    pred <- .calcular_covarianzas_internas_entrega4(
      pred_base, residuos_historial, lambda_var, lambda_cov, entorno
    )
    h4 <- vapply(seq_len(nrow(X_seleccion)), function(t) {
      pred$Sigma_hat[4L, 4L, t]
    }, numeric(1L))
    perfil[[i]] <- data.frame(
      lambda_var_X4 = lambda_var,
      lambda_cov_X4 = lambda_cov,
      nll = unname(ajuste_cov$objective),
      RMSE_X4 = sqrt(mean((h4 - innovacion_x4^2)^2)),
      stringsAsFactors = FALSE
    )
    predicciones_perfil[[i]] <- pred
  }

  perfil <- do.call(rbind, perfil)
  i_nll <- which.min(perfil$nll)
  i_rmse <- which.min(perfil$RMSE_X4)
  crear_ajuste <- function(i, criterio) {
    c(perfil[i, , drop = FALSE], list(
      criterio = criterio,
      filas_ajuste = 206L,
      filas_seleccion = 52L,
      predicciones_internas = predicciones_perfil[[i]]
    ))
  }
  ajuste_nll <- crear_ajuste(i_nll, "NLL")
  ajuste_rmse <- crear_ajuste(i_rmse, "RMSE")
  cartera_nll <- .evaluar_carteras_internas_entrega4(
    ajuste_nll$predicciones_internas, X_seleccion, entorno
  )
  cartera_rmse <- .evaluar_carteras_internas_entrega4(
    ajuste_rmse$predicciones_internas, X_seleccion, entorno
  )
  regla_elegida <- .elegir_regla_cartera_entrega4(
    cartera_nll$resumen, cartera_rmse$resumen
  )
  elegido <- if (regla_elegida == "NLL") ajuste_nll else ajuste_rmse
  list(
    perfil = perfil,
    NLL = ajuste_nll,
    RMSE = ajuste_rmse,
    regla_elegida = regla_elegida,
    lambda_var_X4 = elegido$lambda_var_X4,
    lambda_cov_X4 = elegido$lambda_cov_X4,
    carteras_internas = list(NLL = cartera_nll, RMSE = cartera_rmse)
  )
}
