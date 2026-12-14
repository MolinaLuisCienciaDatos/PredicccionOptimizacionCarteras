# Infraestructura aislada para comparar predictores de series financieras.
# Solo usa R base/stats; no modifica la solución de entrega.

.validar_matriz <- function(x, nombre, aceptar_vacia = FALSE) {
  x <- as.matrix(x)
  if (!is.numeric(x) || ncol(x) != 5L ||
      (!aceptar_vacia && nrow(x) == 0L) || any(!is.finite(x))) {
    stop(nombre, " debe ser una matriz numérica finita con cinco columnas.")
  }
  x
}

normalizar_orden_activos <- function(x) {
  if (is.data.frame(x) && all(paste0("X", 1:5) %in% names(x))) {
    x <- x[paste0("X", 1:5)]
  }
  x <- .validar_matriz(x, "Rendimientos")
  colnames(x) <- paste0("X", 1:5)
  x
}

validar_prediccion <- function(pred) {
  mu <- pred$mu_hat
  Sigma <- pred$Sigma_hat
  if (!is.numeric(mu) || length(mu) != 5L || any(!is.finite(mu))) {
    stop("mu_hat debe contener cinco valores numéricos finitos.")
  }
  if (!is.matrix(Sigma) || !is.numeric(Sigma) ||
      !identical(dim(Sigma), c(5L, 5L)) || any(!is.finite(Sigma))) {
    stop("Sigma_hat debe ser una matriz numérica finita de 5 x 5.")
  }
  tol <- 1e-10 * max(1, max(abs(Sigma)))
  if (max(abs(Sigma - t(Sigma))) > tol) {
    stop("Sigma_hat debe ser simétrica.")
  }
  Sigma_sim <- (Sigma + t(Sigma)) / 2
  if (min(eigen(Sigma_sim, symmetric = TRUE, only.values = TRUE)$values) < -tol) {
    stop("Sigma_hat debe ser semidefinida positiva.")
  }
  invisible(TRUE)
}

# Predice cada fila de test antes de revelarla. El callback recibe la historia
# completa disponible hasta ese momento, incluyendo train y test ya observados.
evaluar_walk_forward <- function(predictor, train, test) {
  train <- normalizar_orden_activos(train)
  test <- normalizar_orden_activos(test)
  H <- nrow(test)
  mu <- matrix(NA_real_, H, 5L, dimnames = list(NULL, colnames(train)))
  Sigma <- array(NA_real_, c(5L, 5L, H),
                 dimnames = list(colnames(train), colnames(train), NULL))

  for (h in seq_len(H)) {
    historia <- if (h == 1L) train else rbind(train, test[seq_len(h - 1L), , drop = FALSE])
    pred <- predictor(historia)
    validar_prediccion(pred)
    mu[h, ] <- pred$mu_hat
    Sigma[, , h] <- (pred$Sigma_hat + t(pred$Sigma_hat)) / 2
  }

  errores <- test - mu
  varianzas <- t(vapply(seq_len(H), function(h) diag(Sigma[, , h]), numeric(5)))
  if (any(varianzas <= 0)) stop("Se requieren varianzas marginales positivas para las métricas.")

  metricas <- data.frame(
    activo = colnames(train),
    RMSE = sqrt(colMeans(errores^2)),
    MAE = colMeans(abs(errores)),
    sesgo = colMeans(errores),
    cobertura_95 = colMeans(abs(errores) <= qnorm(0.975) * sqrt(varianzas)),
    NLL_normal = colMeans(0.5 * (log(2 * pi * varianzas) + errores^2 / varianzas))
  )

  nll_dia <- vapply(seq_len(H), function(h) {
    S <- Sigma[, , h]
    e <- errores[h, ]
    0.5 * (5 * log(2 * pi) + as.numeric(determinant(S)$modulus) +
             drop(crossprod(e, solve(S, e))))
  }, numeric(1))

  list(mu_hat = mu, Sigma_hat = Sigma, errores = errores,
       metricas_por_activo = metricas,
       NLL_multivariante_diaria = nll_dia,
       NLL_multivariante_media = mean(nll_dia))
}

# Baseline: VAR(p) por OLS ecuación a ecuación, con intercepto.
predictor_VAR <- function(p = 1L) {
  force(p)
  if (length(p) != 1L || is.na(p) || p < 1L || p != as.integer(p)) {
    stop("p debe ser un entero positivo.")
  }
  function(historia) {
    Y <- normalizar_orden_activos(historia)
    n <- nrow(Y)
    if (n <= p + 5L) stop("No hay suficientes observaciones para estimar VAR(p).")
    Z <- cbind(1, do.call(cbind, lapply(seq_len(p), function(k) {
      Y[(p + 1L - k):(n - k), , drop = FALSE]
    })))
    Yt <- Y[(p + 1L):n, , drop = FALSE]
    B <- qr.solve(Z, Yt)
    z_sig <- c(1, as.vector(t(Y[n:(n - p + 1L), , drop = FALSE])))
    mu <- drop(z_sig %*% B)
    residuos <- Yt - Z %*% B
    Sigma <- crossprod(sweep(residuos, 2, colMeans(residuos))) / nrow(residuos)
    list(mu_hat = mu, Sigma_hat = Sigma)
  }
}

# Baseline comparativo: cinco AR(p) independientes; covarianza residual
# contemporánea conserva covarianzas cruzadas, pero no dinámica cruzada.
predictor_AR_independiente <- function(p = 1L) {
  force(p)
  if (length(p) != 1L || is.na(p) || p < 1L || p != as.integer(p)) {
    stop("p debe ser un entero positivo.")
  }
  function(historia) {
    Y <- normalizar_orden_activos(historia)
    n <- nrow(Y)
    if (n <= p + 5L) stop("No hay suficientes observaciones para estimar AR(p).")
    preds <- numeric(5L)
    residuos <- matrix(NA_real_, n - p, 5L)
    for (j in seq_len(5L)) {
      Z <- cbind(1, do.call(cbind, lapply(seq_len(p), function(k) {
        Y[(p + 1L - k):(n - k), j]
      })))
      y <- Y[(p + 1L):n, j]
      beta <- qr.solve(Z, y)
      preds[j] <- sum(c(1, Y[n:(n - p + 1L), j]) * beta)
      residuos[, j] <- y - drop(Z %*% beta)
    }
    Sigma <- cov(residuos) * (nrow(residuos) - 1) / nrow(residuos)
    list(mu_hat = preds, Sigma_hat = Sigma)
  }
}
