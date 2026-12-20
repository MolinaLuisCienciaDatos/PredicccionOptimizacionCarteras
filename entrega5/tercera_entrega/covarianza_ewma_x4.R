suavizar_producto_covarianza <- function(x, y, lambda) {
  if (!is.numeric(x) || !is.numeric(y) || length(x) != length(y) ||
      !length(x) || any(!is.finite(x)) || any(!is.finite(y))) {
    stop("x e y deben ser vectores numéricos finitos de igual longitud.",
         call. = FALSE)
  }
  if (!is.numeric(lambda) || length(lambda) != 1L ||
      !is.finite(lambda) || lambda < 0 || lambda >= 1) {
    stop("lambda debe pertenecer a [0, 1).", call. = FALSE)
  }
  productos <- x * y
  estado <- productos[[1L]]
  if (length(productos) > 1L) {
    for (i in 2:length(productos)) {
      estado <- lambda * estado + (1 - lambda) * productos[i]
    }
  }
  unname(estado)
}

.eigenvalue_min_ewma_x4 <- function(Sigma) {
  min(eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values)
}

.es_pd_ewma_x4 <- function(Sigma, eigenvalue_floor = 0) {
  Sigma <- as.matrix(Sigma)
  if (!identical(dim(Sigma), c(5L, 5L)) || any(!is.finite(Sigma)) ||
      max(abs(Sigma - t(Sigma))) > 1e-10) {
    return(FALSE)
  }
  scale <- max(abs(Sigma))
  eigen_min <- tryCatch(.eigenvalue_min_ewma_x4(Sigma),
                        error = function(e) -Inf)
  threshold <- max(eigenvalue_floor,
                   100 * .Machine$double.eps * scale)
  is.finite(eigen_min) && eigen_min >= threshold &&
    isTRUE(tryCatch({ chol(Sigma); TRUE }, error = function(e) FALSE))
}

construir_covarianza_ewma_x4 <- function(Sigma_base, E, lambda,
                                         lambda_var = lambda) {
  Sigma_base <- as.matrix(Sigma_base)
  E <- as.matrix(E)
  if (!identical(dim(Sigma_base), c(5L, 5L)) ||
      any(!is.finite(Sigma_base)) ||
      max(abs(Sigma_base - t(Sigma_base))) > 1e-10 ||
      !.es_pd_ewma_x4(Sigma_base)) {
    stop("Sigma_base debe ser simétrica, finita y definida positiva 5 x 5.",
         call. = FALSE)
  }
  if (!is.numeric(E) || ncol(E) != 5L || nrow(E) < 1L ||
      any(!is.finite(E))) {
    stop("E debe ser una matriz finita N x 5 de residuos.", call. = FALSE)
  }
  if (!is.numeric(lambda) || length(lambda) != 1L ||
      !is.finite(lambda) || lambda < 0 || lambda >= 1) {
    stop("lambda debe pertenecer a [0, 1).", call. = FALSE)
  }
  if (!is.numeric(lambda_var) || length(lambda_var) != 1L ||
      !is.finite(lambda_var) || lambda_var < 0 || lambda_var >= 1) {
    stop("lambda_var debe pertenecer a [0, 1).", call. = FALSE)
  }
  eigenvalue_min_base <- .eigenvalue_min_ewma_x4(Sigma_base)
  eigenvalue_floor <- max(
    0.01 * eigenvalue_min_base,
    100 * .Machine$double.eps * max(abs(Sigma_base))
  )

  Ec <- sweep(E, 2L, colMeans(E))
  covarianzas <- c(
    "X1-X4" = suavizar_producto_covarianza(Ec[, 1L], Ec[, 4L], lambda),
    "X2-X4" = suavizar_producto_covarianza(Ec[, 2L], Ec[, 4L], lambda),
    "X3-X4" = suavizar_producto_covarianza(Ec[, 3L], Ec[, 4L], lambda),
    "X4-X4" = suavizar_varianza(E[, 4L], lambda_var),
    "X4-X5" = suavizar_producto_covarianza(Ec[, 4L], Ec[, 5L], lambda)
  )
  Sigma_candidata <- Sigma_base
  Sigma_candidata[1L, 4L] <- Sigma_candidata[4L, 1L] <- covarianzas[["X1-X4"]]
  Sigma_candidata[2L, 4L] <- Sigma_candidata[4L, 2L] <- covarianzas[["X2-X4"]]
  Sigma_candidata[3L, 4L] <- Sigma_candidata[4L, 3L] <- covarianzas[["X3-X4"]]
  Sigma_candidata[4L, 4L] <- covarianzas[["X4-X4"]]
  Sigma_candidata[4L, 5L] <- Sigma_candidata[5L, 4L] <- covarianzas[["X4-X5"]]
  Sigma_candidata <- (Sigma_candidata + t(Sigma_candidata)) / 2

  if (.es_pd_ewma_x4(Sigma_candidata, eigenvalue_floor)) {
    return(list(
      Sigma = Sigma_candidata, gamma = 1,
      covarianzas_ewma = covarianzas,
      eigenvalue_min = .eigenvalue_min_ewma_x4(Sigma_candidata),
      eigenvalue_floor = eigenvalue_floor
    ))
  }
  gamma_factible <- 0
  gamma_no_factible <- 1
  diferencia <- Sigma_candidata - Sigma_base
  for (iteracion in seq_len(50L)) {
    gamma_medio <- (gamma_factible + gamma_no_factible) / 2
    Sigma_media <- Sigma_base + gamma_medio * diferencia
    if (.es_pd_ewma_x4(Sigma_media, eigenvalue_floor)) {
      gamma_factible <- gamma_medio
    } else {
      gamma_no_factible <- gamma_medio
    }
  }
  Sigma_ajustada <- Sigma_base + gamma_factible * diferencia
  Sigma_ajustada <- (Sigma_ajustada + t(Sigma_ajustada)) / 2
  if (!.es_pd_ewma_x4(Sigma_ajustada, eigenvalue_floor)) {
    stop("No se pudo construir una covarianza con margen espectral suficiente.",
         call. = FALSE)
  }
  list(
    Sigma = Sigma_ajustada, gamma = gamma_factible,
    covarianzas_ewma = covarianzas,
    eigenvalue_min = .eigenvalue_min_ewma_x4(Sigma_ajustada),
    eigenvalue_floor = eigenvalue_floor
  )
}


## ---- calibracion-ewma-x4 ----
.matriz_activos_entrega5 <- function(x, vacio = FALSE) {
  activos <- paste0("X", 1:5)
  if (all(activos %in% colnames(x))) x <- x[, activos, drop = FALSE]
  if (vacio && identical(dim(x), c(0L, 5L))) {
    return(matrix(numeric(), 0L, 5L, dimnames = list(NULL, activos)))
  }
  x <- as.matrix(x)
  if (!is.numeric(x) || ncol(x) != 5L || (!vacio && !nrow(x)) ||
      any(!is.finite(x))) {
    stop("Se requiere una matriz numérica finita con cinco activos.", call. = FALSE)
  }
  dimnames(x) <- list(NULL, activos)
  x
}

.prediccion_ewma_entrega5 <- function(Y, ajuste) {
  base <- .predecir_base_entrega5(Y)
  Sigma <- construir_covarianza_ewma_x4(
    base$Sigma_hat, base$residuos,
    lambda = ajuste$lambda_cov_X4, lambda_var = ajuste$lambda_var_X4
  )$Sigma
  list(mu_hat = base$mu_hat, Sigma_hat = Sigma)
}

.nll_multivariante_entrega5 <- function(Sigma, errores) {
  mean(vapply(seq_len(nrow(errores)), function(t) {
    U <- chol(Sigma[, , t])
    z <- backsolve(U, errores[t, ], transpose = TRUE)
    0.5 * (5 * log(2 * pi) + 2 * sum(log(diag(U))) + sum(z^2))
  }, numeric(1L)))
}

.calibrar_ewma_entrega5 <- function(Y, seleccion) {
  bases <- lapply(seleccion, function(t) {
    .predecir_base_entrega5(Y[seq_len(t - 1L), , drop = FALSE])
  })
  medias <- t(vapply(bases, `[[`, numeric(5L), "mu_hat"))
  observados <- Y[seleccion, , drop = FALSE]
  errores <- observados - medias
  covarianzas <- function(lambda_var, lambda_cov) {
    S <- array(NA_real_, c(5L, 5L, length(bases)))
    for (t in seq_along(bases)) {
      base <- bases[[t]]
      S[, , t] <- construir_covarianza_ewma_x4(
        base$Sigma_hat, base$residuos, lambda = lambda_cov, lambda_var = lambda_var
      )$Sigma
    }
    S
  }

  rejilla <- seq(0.80, 0.999, length.out = 41L)
  perfil <- lapply(rejilla, function(lambda_var) {
    ajuste_cov <- stats::optimize(function(lambda_cov) {
      .nll_multivariante_entrega5(covarianzas(lambda_var, lambda_cov), errores)
    }, interval = c(0.80, 0.999))
    S <- covarianzas(lambda_var, ajuste_cov$minimum)
    list(lambda_var_X4 = lambda_var, lambda_cov_X4 = ajuste_cov$minimum,
         nll = ajuste_cov$objective, rmse_X4 = sqrt(mean((S[4L, 4L, ] - errores[, 4L]^2)^2)),
         Sigma = S)
  })

  candidatos <- list(
    NLL = perfil[[which.min(vapply(perfil, `[[`, numeric(1L), "nll"))]],
    RMSE = perfil[[which.min(vapply(perfil, `[[`, numeric(1L), "rmse_X4"))]]
  )
  resumen <- do.call(rbind, lapply(candidatos, function(candidato) {
    r <- vapply(seq_along(seleccion), function(t) {
      sum(.optimizar_log_adaptativo_x3(medias[t, ], candidato$Sigma[, , t]) * observados[t, ])
    }, numeric(1L))
    riqueza <- c(1, cumprod(1 + r))
    data.frame(log_crecimiento = sum(log1p(r)),
               max_drawdown = max(1 - riqueza / cummax(riqueza)), nll = candidato$nll)
  }))
  i <- with(resumen, order(-log_crecimiento, max_drawdown, nll)[1L])
  elegido <- candidatos[[i]]
  elegido$Sigma <- NULL
  c(elegido, list(regla = names(candidatos)[i], candidatos = resumen,
                  filas_calibracion = seleccion))
}

.ajuste_ewma_entrega5 <- local({
  entrenamiento <- ajuste <- NULL
  function(X_train) {
    if (!identical(X_train, entrenamiento)) {
      n <- nrow(X_train)
      inicio <- n - as.integer(round(0.20 * n))
      # El ajuste inicial necesita al menos seis residuos conjuntos incluso
      # cuando X3 recurre al AR(2) y descarta sus primeros 20 residuos.
      if (inicio < 28L) {
        stop("Se requieren al menos 35 filas para calibrar Entrega 5.", call. = FALSE)
      }
      ajuste <<- .calibrar_ewma_entrega5(X_train, seq.int(inicio + 1L, n))
      entrenamiento <<- X_train
    }
    ajuste
  }
})
