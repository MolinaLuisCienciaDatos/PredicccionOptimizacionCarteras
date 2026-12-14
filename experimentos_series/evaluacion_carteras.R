# Adaptadores de evaluación alineados con el contrato de la entrega.
# Se cargan después de entrega/eval_funcs.R y entrega/funciones_entrega.R.

predecir_modelo_proyecto <- function(predictor, X_train, X_test) {
  X_train <- .eval_matrix(X_train)
  X_test <- .eval_matrix(X_test)
  H <- nrow(X_test)
  mu <- matrix(NA_real_, H, 5L, dimnames = list(NULL, colnames(X_train)))
  Sigma <- array(NA_real_, c(5L, 5L, H))

  for (h in seq_len(H)) {
    test_past <- X_test[seq_len(h - 1L), , drop = FALSE]
    pr <- predictor(X_train, test_past)
    .eval_moments(pr$mu_hat, pr$Sigma_hat)
    mu[h, ] <- pr$mu_hat
    Sigma[, , h] <- pr$Sigma_hat
  }

  list(mu_hat = mu, Sigma_hat = Sigma)
}

evaluar_carteras_proyecto <- function(pred, X_train, X_test,
                                      optimizadores = list(
                                        MV = getAlphaMV,
                                        LOG = getAlphaLog,
                                        U = getAlphaU
                                      )) {
  X_train <- .eval_matrix(X_train)
  X_test <- .eval_matrix(X_test)
  if (!identical(dim(pred$mu_hat), dim(X_test)) ||
      !identical(dim(pred$Sigma_hat), c(5L, 5L, nrow(X_test)))) {
    stop("Dimensiones de predicción y prueba incompatibles.")
  }

  pesos <- lapply(optimizadores, function(opt) {
    getAlpha_ts(pred$mu_hat, pred$Sigma_hat, opt)
  })
  retornos_diarios <- lapply(pesos, function(w) rowSums(w * X_test))
  retornos_acumulados <- vapply(pesos, function(w) getRet(w, X_test), numeric(1))
  resumenes <- lapply(retornos_diarios, resumenEstrategia)
  nll_multivariante <- vapply(seq_len(nrow(X_test)), function(h) {
    S <- pred$Sigma_hat[, , h]
    e <- X_test[h, ] - pred$mu_hat[h, ]
    0.5 * (5 * log(2 * pi) + as.numeric(determinant(S)$modulus) +
             drop(crossprod(e, solve(S, e))))
  }, numeric(1))

  list(
    predicciones = pred,
    metricas_prediccion = getPredMetrics(X_train, X_test, pred),
    pesos = pesos,
    retornos_diarios = retornos_diarios,
    retornos_acumulados = retornos_acumulados,
    resumenes = resumenes,
    NLL_multivariante_diaria = nll_multivariante,
    NLL_multivariante_media = mean(nll_multivariante)
  )
}


