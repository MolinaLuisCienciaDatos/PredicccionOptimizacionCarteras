# =============================================================================
# 01_calculos.R — Cálculos que alimentan las figuras y las cifras del informe
# de entrega6.
#
# Todo se calcula con las funciones entregadas (entrega6) y el evaluador oficial.
# Esquema de validación del enunciado: ajuste con las filas 1-258 y predicción a
# un paso de las filas 259-378, revelando cada día el rendimiento observado.
# Resultado: cache/resultados.rds
# =============================================================================
source("00_comun.R")

# Predicción a un paso de un bloque con una función de predicción cualquiera
predecir_bloque <- function(f, filas_aj = 1:n_aj, filas_pr = dias_val) {
  getPred_ts(Y[filas_aj, , drop = FALSE], Y[filas_pr, , drop = FALSE], f)
}

# ---- 1. Evaluación de la entrega (validación 259-378) -----------------------
val <- con_cache("eval_validacion", {
  pr <- Y[dias_val, ]
  pred <- predecir_bloque(getPred)
  pesos <- list(
    MV   = getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaMV),
    Log  = getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaLog),
    RENT = getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaU),
    `Pesos iguales` = getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaEqual))
  ret <- sapply(pesos, function(w) rowSums(w * pr))
  list(pred = pred, pesos = pesos, ret = ret,
       resumen = t(sapply(as.data.frame(ret), resumenEstrategia)),
       metricas = getPredMetrics(Y[1:n_aj, ], pr, pred))
})

# ---- 2. Alternativas para la media de X3 (mismo esquema a un paso) ----------
x3_markov_sin_duracion <- function(Y) {
  # Igual que x3_markov (entrega6) pero propagando con la matriz de Markov
  # estimada, sin la corrección por duración de los regímenes.
  n <- nrow(Y)
  Z <- cbind(1, Y[1:(n - 1), , drop = FALSE]); y <- Y[2:n, 3]; z_sig <- c(1, Y[n, ])
  cambia <- c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE)
  m <- length(y)
  sm <- stats::filter(y * Z[, 4], rep(1 / 21, 21), sides = 2); sm[is.na(sm)] <- 0
  arr <- list(cbind(sm < 0, sm >= 0) + 0.05,
              cbind(seq_len(m) <= m / 2, seq_len(m) > m / 2) + 0.05)
  fit <- ms_em(y, Z, cambia, arr)
  pn <- drop(fit$filt[m, ] %*% fit$P)
  sum(pn * drop(z_sig %*% fit$B))
}
nombres_x3 <- c("Media histórica", "VAR(1)", "AR(2) con φ1 local", "Markov",
                "Markov + duración")
x3_val <- con_cache("x3_alternativas_val", t(vapply(dias_val, function(t) {
  H <- Y[seq_len(t - 1L), , drop = FALSE]
  c(mean(H[, 3]), ajustar_VAR(H)$pred[3], ajustar_X3_local(H[, 3])$pred,
    x3_markov_sin_duracion(H), x3_markov(H)$pred)
}, numeric(5))))
colnames(x3_val) <- nombres_x3
rmse_x3 <- rbind(validacion = sqrt(colMeans((x3_val - Y[dias_val, 3])^2)))

# ---- 3. Ajuste de regímenes de X3 (para la figura) --------------------------
ajuste_x3_completo <- function(Y) {
  n <- nrow(Y)
  Z <- cbind(1, Y[1:(n - 1), , drop = FALSE]); y <- Y[2:n, 3]
  cambia <- c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE)
  m <- length(y)
  sm <- stats::filter(y * Z[, 4], rep(1 / 21, 21), sides = 2); sm[is.na(sm)] <- 0
  arr <- list(cbind(sm < 0, sm >= 0) + 0.05,
              cbind(seq_len(m) <= m / 2, seq_len(m) > m / 2) + 0.05)
  fit <- ms_em(y, Z, cambia, arr)
  reg <- max.col(fit$G, ties.method = "first")
  ini <- which(diff(reg) != 0) + 1
  list(fit = fit, reg = reg, ini = ini, dur = diff(ini), dia = 2:n)
}
x3_total  <- con_cache("x3_regimenes_378", ajuste_x3_completo(Y))
x3_ajuste <- con_cache("x3_regimenes_258", ajuste_x3_completo(Y[1:n_aj, ]))

# ---- 4. Varianza de X4: suavizado exponencial con distintos lambda ----------
# prediccion_cartera() es la versión parametrizada de getPred en entrega6;
# lambda_X4 = NA deja la varianza de X4 constante.
nll_dia <- function(pred, obs) vapply(seq_len(nrow(obs)), function(h) {
  S <- pred$Sigma_hat[, , h]; e <- obs[h, ] - pred$mu_hat[h, ]
  U <- chol(S); z <- backsolve(U, e, transpose = TRUE)
  0.5 * (5 * log(2 * pi) + 2 * sum(log(diag(U))) + sum(z^2))
}, numeric(1))
lambdas_x4 <- c(NA, 0.85, 0.90, 0.93, 0.95, 0.97, 0.99)
barrido_x4 <- con_cache("barrido_lambda_x4", do.call(rbind, lapply(lambdas_x4, function(l) {
  pred <- predecir_bloque(function(a, b) prediccion_cartera(a, b, lambda_X4 = l))
  obs <- Y[dias_val, ]
  v4 <- pred$Sigma_hat[4, 4, ]; e4 <- obs[, 4] - pred$mu_hat[, 4]
  w <- getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaMV)
  data.frame(lambda = l, nll = mean(nll_dia(pred, obs)),
             nll_x4 = mean(0.5 * (log(2 * pi * v4) + e4^2 / v4)),
             cobertura_x4 = mean(abs(e4) <= qnorm(0.975) * sqrt(v4)),
             rent_mv = prod(1 + rowSums(w * obs)) - 1)
})))

# Trayectoria de la varianza suavizada de X4 sobre los residuos de todo el
# historial (misma recursión que suavizar_varianza: arranca en la media de e^2)
trayectoria_x4 <- con_cache("trayectoria_x4", {
  n <- nrow(Y)
  E <- ajustar_VAR(Y)$residuos
  e4 <- E[, 4]
  s2 <- numeric(length(e4)); prev <- mean(e4^2)
  for (i in seq_along(e4)) { prev <- 0.95 * prev + 0.05 * e4[i]^2; s2[i] <- prev }
  data.frame(dia = 2:n, e4 = e4, sigma_ewma = sqrt(s2),
             sigma_const = sqrt(mean((e4 - mean(e4))^2)))
})

# ---- 5. Criterios alternativos para el inciso 3 (mismas predicciones) -------
log_gamma <- function(g) function(mu, Sigma) {
  Sigma <- (Sigma + t(Sigma)) / 2
  sqp_simplex(function(w) -U_log(w, mu, Sigma, g),
              function(w) -grad_U_log(w, mu, Sigma, g),
              function(w) -hess_U_log(w, mu, Sigma, g),
              w0 = getAlphaMV(mu, Sigma))$w
}
max_media <- function(mu, Sigma) { w <- numeric(5); w[which.max(mu)] <- 1; w }
e5 <- new.env()
sys.source(file.path(dir_entrega, "..", "entrega5", "funciones_entrega.R"), envir = e5,
           chdir = TRUE)
criterios <- c(
  list(`Máxima media` = max_media),
  setNames(lapply(c(1, 5, 10, 30, 100), log_gamma), paste0("Log γ = ", c(1, 5, 10, 30, 100))),
  list(`Log γ = 50 (entregado)` = getAlphaU,
       `Sharpe, tope 95 %` = function(mu, Sigma) e5$getAlphaU(mu, Sigma)))
crit_val <- con_cache("criterios_val", do.call(rbind, lapply(names(criterios), function(k) {
  w <- getAlpha_ts(val$pred$mu_hat, val$pred$Sigma_hat, criterios[[k]])
  s <- resumenEstrategia(rowSums(w * Y[dias_val, ]))
  data.frame(criterio = k, rent = s[["rendimiento_acumulado"]], caida = s[["max_drawdown"]],
             vol = s[["desviacion"]], peso_max_medio = mean(apply(w, 1, max)))
})))

# ---- 6. Orden del VAR por criterios de información (ajuste 1-258) ----------
orden_var <- con_cache("orden_var", {
  X <- Y[1:n_aj, ]; pmax <- 4; n <- nrow(X); k <- ncol(X)
  do.call(rbind, lapply(0:pmax, function(p) {
    Yt <- X[(pmax + 1):n, ]
    Z <- if (p == 0) matrix(1, nrow(Yt), 1) else
      cbind(1, do.call(cbind, lapply(1:p, function(j) X[(pmax + 1 - j):(n - j), ])))
    E <- Yt - Z %*% solve(crossprod(Z), crossprod(Z, Yt))
    ld <- as.numeric(determinant(crossprod(E) / nrow(E))$modulus)
    npar <- k * ncol(Z)
    data.frame(p = p, AIC = ld + 2 * npar / nrow(E), BIC = ld + log(nrow(E)) * npar / nrow(E))
  }))
})

resultados <- list(val = val, rmse_x3 = rmse_x3, x3_val = x3_val, x3_total = x3_total,
                   x3_ajuste = x3_ajuste, barrido_x4 = barrido_x4,
                   trayectoria_x4 = trayectoria_x4, crit_val = crit_val,
                   orden_var = orden_var)
saveRDS(resultados, file.path(dir_cache, "resultados.rds"))

if (sys.nframe() == 0L || interactive()) {
  print(val$resumen); print(val$metricas)
  print(round(100 * rmse_x3, 3))
  print(barrido_x4)
  print(crit_val)
}
