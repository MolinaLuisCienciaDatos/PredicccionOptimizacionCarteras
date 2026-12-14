# Experimentación de un modelo híbrido VAR + AR univariante en X3.
# El ajuste VAR se mantiene para estimar la covarianza residual conjunta.

predictor_VAR1_AR_X3 <- function(p_X3 = 2L) {
  force(p_X3)
  if (length(p_X3) != 1L || is.na(p_X3) || p_X3 < 1L ||
      p_X3 != as.integer(p_X3)) {
    stop("p_X3 debe ser un entero positivo.")
  }

  function(historia) {
    Y <- normalizar_orden_activos(historia)
    n <- nrow(Y)
    if (n <= max(6L, p_X3 + 2L)) {
      stop("No hay suficientes observaciones para el predictor híbrido.")
    }

    pred_var <- predictor_VAR(1L)(Y)
    j <- 3L
    Z <- cbind(1, do.call(cbind, lapply(seq_len(p_X3), function(k) {
      Y[(p_X3 + 1L - k):(n - k), j]
    })))
    y <- Y[(p_X3 + 1L):n, j]
    beta <- qr.solve(Z, y)
    x3_pred <- sum(c(1, Y[n:(n - p_X3 + 1L), j]) * beta)

    pred_var$mu_hat[j] <- x3_pred
    pred_var
  }
}
