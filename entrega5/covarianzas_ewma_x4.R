.activos_ewma_x4 <- paste0("X", 1:5)
.pares_ewma_x4 <- c("X1-X4", "X2-X4", "X3-X4", "X4-X4", "X4-X5")

extraer_residuos_e2 <- function(Y) {
  if (is.data.frame(Y) && all(.activos_ewma_x4 %in% names(Y))) {
    Y <- Y[.activos_ewma_x4]
  }
  Y <- as.matrix(Y)
  if (!is.numeric(Y) || ncol(Y) != 5L || nrow(Y) < 4L ||
      any(!is.finite(Y))) {
    stop("Y debe ser una matriz finita N x 5 de rendimientos.", call. = FALSE)
  }
  if (is.null(colnames(Y))) colnames(Y) <- .activos_ewma_x4
  if (!identical(colnames(Y), .activos_ewma_x4)) {
    if (!setequal(colnames(Y), .activos_ewma_x4)) {
      stop("Y debe tener las columnas X1-X5 en orden conocido.", call. = FALSE)
    }
    Y <- Y[, .activos_ewma_x4, drop = FALSE]
  }

  modelo <- ajustar_VAR(Y, p = 1L)
  E <- modelo$residuos
  r3 <- tryCatch(x3_markov(Y), error = function(e) NULL)
  if (!is.null(r3) &&
      !all(is.finite(c(r3$pred, r3$var_pred, r3$res)) & r3$var_pred > 0)) {
    r3 <- NULL
  }
  if (!is.null(r3)) {
    k <- min(nrow(E), length(r3$res))
    E[(nrow(E) - k + 1L):nrow(E), 3L] <- tail(r3$res, k)
  } else {
    x3 <- ajustar_X3_local(Y[, 3L], lambda = 0.93)
    k <- min(nrow(E), length(x3$residuos))
    E[(nrow(E) - k + 1L):nrow(E), 3L] <- tail(x3$residuos, k)
    E <- E[stats::complete.cases(E), , drop = FALSE]
  }
  E
}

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
