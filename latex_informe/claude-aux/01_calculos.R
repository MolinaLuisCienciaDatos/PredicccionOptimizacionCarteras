# =============================================================================
# 01_calculos.R — Cálculos que alimentan las figuras y las cifras del informe.
#
# Todo se calcula con las funciones entregadas (entrega5) y el evaluador oficial.
# Esquema de validación del enunciado: ajuste con las filas 1-258 y predicción a
# un paso de las filas 259-378, revelando cada día el rendimiento observado.
# Como comprobación de robustez se repite con ajuste 1-138 y prueba 139-258.
# Resultado: cache/resultados.rds
# =============================================================================
source("00_comun.R")

# ---- 1. Evaluación de la entrega (validación 259-378) -----------------------
evaluar_bloque <- function(filas_aj, filas_pr) {
  aj <- Y[filas_aj, , drop = FALSE]
  pr <- Y[filas_pr, , drop = FALSE]
  pred <- getPred_ts(aj, pr, getPred)
  pesos <- list(
    MV   = getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaMV),
    Log  = getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaLog),
    RENT = getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaU),
    `Pesos iguales` = getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaEqual)
  )
  ret <- sapply(pesos, function(w) rowSums(w * pr))
  list(pred = pred, pesos = pesos, ret = ret,
       resumen = t(sapply(as.data.frame(ret), resumenEstrategia)),
       metricas = getPredMetrics(aj, pr, pred),
       calibracion = .ajuste_ewma_entrega5(aj))
}

val  <- con_cache("eval_validacion", evaluar_bloque(1:n_aj, dias_val))
foldA <- con_cache("eval_foldA", evaluar_bloque(1:138, 139:258))

# ---- 2. Alternativas para la media de X3 (mismo esquema a un paso) ----------
x3_markov_sin_duracion <- function(Y) {
  # Igual que x3_markov (entrega5) pero propagando con la matriz de Markov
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

predicciones_x3 <- function(filas_pr) {
  t(vapply(filas_pr, function(t) {
    H <- Y[seq_len(t - 1L), , drop = FALSE]
    c(`Media histórica`       = mean(H[, 3]),
      `VAR(1)`                = ajustar_VAR(H)$pred[3],
      `AR(2) con φ1 local`    = ajustar_X3_local(H[, 3])$pred,
      `Markov`                = x3_markov_sin_duracion(H),
      `Markov + duración`     = x3_markov(H)$pred)
  }, numeric(5)))
}
x3_val   <- con_cache("x3_alternativas_val", predicciones_x3(dias_val))
x3_foldA <- con_cache("x3_alternativas_foldA", predicciones_x3(139:258))
nombres_x3 <- c("Media histórica", "VAR(1)", "AR(2) con φ1 local", "Markov",
                "Markov + duración")
colnames(x3_val) <- colnames(x3_foldA) <- nombres_x3
rmse <- function(P, obs) sqrt(colMeans((P - obs)^2))
rmse_x3 <- rbind(validacion = rmse(x3_val, Y[dias_val, 3]),
                 foldA      = rmse(x3_foldA, Y[139:258, 3]))

# ---- 3. Ajuste de regímenes de X3 con toda la muestra (para la figura) ------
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
x3_total <- con_cache("x3_regimenes_378", ajuste_x3_completo(Y))
x3_ajuste <- con_cache("x3_regimenes_258", ajuste_x3_completo(Y[1:n_aj, ]))

# ---- 4. Covarianza de X4: base frente a EWMA en validación ------------------
lam <- val$calibracion
cov_x4 <- con_cache("cov_x4_validacion", t(vapply(dias_val, function(t) {
  b <- .predecir_base_entrega5(Y[seq_len(t - 1L), , drop = FALSE])
  r <- construir_covarianza_ewma_x4(b$Sigma_hat, b$residuos,
                                    lambda = lam$lambda_cov_X4,
                                    lambda_var = lam$lambda_var_X4)
  nll <- function(S, e) {
    U <- chol(S); z <- backsolve(U, e, transpose = TRUE)
    0.5 * (5 * log(2 * pi) + 2 * sum(log(diag(U))) + sum(z^2))
  }
  e <- Y[t, ] - b$mu_hat
  c(var_base = b$Sigma_hat[4, 4], var_ewma = r$Sigma[4, 4], alpha = r$gamma,
    nll_base = nll(b$Sigma_hat, e), nll_ewma = nll(r$Sigma, e), e4 = e[[4]])
}, numeric(6))))

# Trayectoria de la varianza EWMA de X4 sobre los residuos de todo el historial
trayectoria_x4 <- con_cache("trayectoria_x4", {
  b <- .predecir_base_entrega5(Y)
  e4 <- b$residuos[, 4]
  s2 <- numeric(length(e4)); s2[1] <- e4[1]^2
  for (i in 2:length(e4)) s2[i] <- lam$lambda_var_X4 * s2[i - 1] +
    (1 - lam$lambda_var_X4) * e4[i]^2
  data.frame(dia = 2:nrow(Y), e4 = e4, sigma_ewma = sqrt(s2),
             sigma_const = sqrt(mean((e4 - mean(e4))^2)))
})

# ---- 5. Perfil de calibración de la EWMA (réplica de .calibrar_ewma_entrega5) -
perfil_calibracion <- con_cache("perfil_calibracion", {
  seleccion <- lam$filas_calibracion
  bases <- lapply(seleccion, function(t) .predecir_base_entrega5(Y[seq_len(t - 1L), ]))
  medias <- t(vapply(bases, `[[`, numeric(5L), "mu_hat"))
  errores <- Y[seleccion, ] - medias
  covs <- function(lv, lc) {
    S <- array(NA_real_, c(5L, 5L, length(bases)))
    for (t in seq_along(bases)) S[, , t] <- construir_covarianza_ewma_x4(
      bases[[t]]$Sigma_hat, bases[[t]]$residuos, lambda = lc, lambda_var = lv)$Sigma
    S
  }
  base_S <- array(vapply(bases, `[[`, matrix(0, 5, 5), "Sigma_hat"), c(5, 5, length(bases)))
  rejilla <- seq(0.80, 0.999, length.out = 41L)
  perfil <- do.call(rbind, lapply(rejilla, function(lv) {
    o <- stats::optimize(function(lc) .nll_multivariante_entrega5(covs(lv, lc), errores),
                         interval = c(0.80, 0.999))
    S <- covs(lv, o$minimum)
    data.frame(lambda_var = lv, lambda_cov = o$minimum, nll = o$objective,
               rmse_x4 = sqrt(mean((S[4, 4, ] - errores[, 4]^2)^2)))
  }))
  list(perfil = perfil, nll_base = .nll_multivariante_entrega5(base_S, errores),
       rmse_base = sqrt(mean((base_S[4, 4, ] - errores[, 4]^2)^2)))
})

# ---- 6. Criterios alternativos para el inciso 3 (mismas predicciones) -------
mv_gamma <- function(g) function(mu, Sigma) {
  Q <- g * (Sigma + t(Sigma)) / 2
  Q <- Q + diag(1e-12 * max(abs(Q), abs(mu)), 5)
  limpiar_pesos(qp_simplex(Q, -mu)$x)
}
max_media <- function(mu, Sigma) { w <- numeric(5); w[which.max(mu)] <- 1; w }
criterios <- c(
  list(`Máxima media` = max_media),
  setNames(lapply(c(2, 5, 10, 30), mv_gamma), paste0("MV γ = ", c(2, 5, 10, 30))),
  list(`Sharpe sin tope` = optimizar_sharpe_rent,
       `Sharpe, tope 60 %` = crear_optimizador_sharpe_con_tope(0.60),
       `Sharpe, tope 95 %` = getAlphaU)
)
comparar_criterios <- function(ev, filas_pr) {
  do.call(rbind, lapply(names(criterios), function(k) {
    w <- getAlpha_ts(ev$pred$mu_hat, ev$pred$Sigma_hat, criterios[[k]])
    r <- rowSums(w * Y[filas_pr, ])
    s <- resumenEstrategia(r)
    data.frame(criterio = k, rent = s[["rendimiento_acumulado"]],
               caida = s[["max_drawdown"]], vol = s[["desviacion"]],
               peso_max_medio = mean(apply(w, 1, max)))
  }))
}
crit_val   <- con_cache("criterios_val", comparar_criterios(val, dias_val))
crit_foldA <- con_cache("criterios_foldA", comparar_criterios(foldA, 139:258))

# ---- 7. Orden del VAR por criterios de información (ajuste 1-258) ----------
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

resultados <- list(val = val, foldA = foldA, rmse_x3 = rmse_x3, x3_val = x3_val,
                   x3_total = x3_total, x3_ajuste = x3_ajuste, cov_x4 = cov_x4,
                   trayectoria_x4 = trayectoria_x4, perfil = perfil_calibracion,
                   crit_val = crit_val, crit_foldA = crit_foldA, orden_var = orden_var)
saveRDS(resultados, file.path(dir_cache, "resultados.rds"))

if (sys.nframe() == 0L || interactive()) {
  print(val$resumen); print(val$metricas)
  print(foldA$resumen); print(foldA$metricas)
  print(round(100 * rmse_x3, 3))
  print(crit_val); print(crit_foldA)
  print(orden_var)
  print(summary(cov_x4[, "alpha"]))
  print(colMeans(cov_x4))
  print(perfil_calibracion$perfil[which.min(perfil_calibracion$perfil$nll), ])
  print(c(nll_base = perfil_calibracion$nll_base, rmse_base = perfil_calibracion$rmse_base))
  print(lapply(list(total = x3_total, ajuste = x3_ajuste), function(a)
    list(B = a$fit$B, P = a$fit$P, sig = a$fit$sig, ini = a$ini, dur = a$dur)))
}
