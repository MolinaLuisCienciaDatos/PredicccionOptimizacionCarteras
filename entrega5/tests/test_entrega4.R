if (file.exists("funciones_entrega.R")) source("funciones_entrega.R")
if (file.exists("eval_funcs.R")) source("eval_funcs.R")
if (file.exists("modelo_ewma_x4.R")) source("modelo_ewma_x4.R")
if (file.exists("funciones_gamma_x3.R")) source("funciones_gamma_x3.R")
if (file.exists("soporte_evaluacion_entrega5.R")) {
  source("soporte_evaluacion_entrega5.R")
}
stopifnot(
  exists(".evaluar_rent_adaptativa_entrega5", mode = "function"),
  exists(".crear_resultado_entrega5", mode = "function")
)
error_gamma_invalido <- try(
  gamma_por_probabilidad_x3(1.01), silent = TRUE
)
stopifnot(
  identical(gamma_por_probabilidad_x3(c(0, 0.25, 1, NA_real_)),
            c(30, 38.5, 64, 50)),
  inherits(error_gamma_invalido, "try-error")
)

stopifnot(
  exists("getPred_base", mode = "function"),
  exists("getPred_ts", mode = "function"),
  exists("crear_predictor_ewma_x4", mode = "function")
)

productos_ewma <- suavizar_producto_covarianza(
  c(1, 2, -1), c(2, -1, 3), lambda = 0.5
)
varianza_ewma <- suavizar_varianza(c(2, 1, -2), lambda = 0.5)
stopifnot(
  isTRUE(all.equal(productos_ewma, -1.5, tolerance = 0)),
  isTRUE(all.equal(varianza_ewma, 3.25, tolerance = 0)),
  isTRUE(all.equal(
    suavizar_producto_covarianza(2, -3, lambda = 0.5), -6,
    tolerance = 0
  )),
  isTRUE(all.equal(suavizar_varianza(-3, lambda = 0.5), 9, tolerance = 0))
)

sigma_base_ewma <- diag(5L)
productos_no_pd <- c(-1, 1, -1, 1)
residuos_no_pd <- cbind(
  X1 = 10 * productos_no_pd,
  X2 = 0,
  X3 = 0,
  X4 = productos_no_pd,
  X5 = 0
)
rownames(residuos_no_pd) <- paste0("t", seq_len(nrow(residuos_no_pd)))
ajuste_pd <- construir_covarianza_ewma_x4(
  sigma_base_ewma, residuos_no_pd, lambda = 0.5
)
stopifnot(
  ajuste_pd$gamma > 0,
  ajuste_pd$gamma < 1,
  max(abs(ajuste_pd$Sigma - t(ajuste_pd$Sigma))) < 1e-14,
  min(eigen(ajuste_pd$Sigma, symmetric = TRUE, only.values = TRUE)$values) >=
    ajuste_pd$eigenvalue_floor * (1 - 1e-10),
  isTRUE(tryCatch({ chol(ajuste_pd$Sigma); TRUE }, error = function(e) FALSE))
)

set.seed(20261218)
activos <- paste0("X", 1:5)
escalas <- c(0.012, 0.016, 0.010, 0.035, 0.018)
X_train <- as.data.frame(
  matrix(stats::rnorm(160L * 5L), ncol = 5L) %*% diag(escalas),
  check.names = FALSE
)
names(X_train) <- activos
X_eval <- as.data.frame(
  matrix(stats::rnorm(2L * 5L), ncol = 5L) %*% diag(escalas),
  check.names = FALSE
)
names(X_eval) <- activos
base_entrega <- .getPred_base_base(X_train, X_eval)
base_sin_ewma_esperada <- prediccion_cartera(
  X_train, X_eval, p = 1, lambda_X3 = 0.93,
  lambda_X4 = NA_real_, x3 = "markov"
)
stopifnot(isTRUE(all.equal(base_entrega, base_sin_ewma_esperada)))

cache_calls <- new.env(parent = emptyenv())
cache_calls$calibration_rows <- integer()
cache_calls$base_train_rows <- integer()
cache_calls$base_past_rows <- integer()
cache_calls$residual_history_rows <- integer()
cache_calls$lambda_var <- numeric()
cache_calls$lambda_cov <- numeric()
entorno_cache <- list(
  getPred_base = function(X_train, X_test_past = NULL) {
    cache_calls$base_train_rows <- c(cache_calls$base_train_rows,
                                     nrow(X_train))
    cache_calls$base_past_rows <- c(
      cache_calls$base_past_rows,
      if (is.null(X_test_past)) 0L else nrow(X_test_past)
    )
    list(
      mu_hat = setNames(rep(0, 5L), activos),
      Sigma_hat = diag(5L),
      prob_favorable_X3 = 0.4
    )
  },
  extraer_residuos_e2 = function(Y) as.matrix(Y),
  construir_covarianza_ewma_x4 = function(
      Sigma_base, E, lambda, lambda_var = lambda) {
    cache_calls$residual_history_rows <- c(
      cache_calls$residual_history_rows, nrow(E)
    )
    cache_calls$lambda_var <- c(cache_calls$lambda_var, lambda_var)
    cache_calls$lambda_cov <- c(cache_calls$lambda_cov, lambda)
    list(Sigma = Sigma_base)
  }
)
calibrador_cache <- function(X_train, entorno) {
  cache_calls$calibration_rows <- c(cache_calls$calibration_rows,
                                    nrow(X_train))
  list(lambda_var_X4 = 0.8123, lambda_cov_X4 = 0.8765)
}
X_cache <- as.data.frame(matrix(seq_len(258L * 5L) / 10000, ncol = 5L))
names(X_cache) <- activos
X_cache_past <- as.data.frame(matrix(seq_len(2L * 5L) / 1000, ncol = 5L))
names(X_cache_past) <- activos
predictor_cache <- crear_predictor_calibrado_entrega5(
  entorno_cache, calibrador = calibrador_cache
)
error_cache_corto <- try(
  predictor_cache(X_cache[1:257, , drop = FALSE]), silent = TRUE
)
stopifnot(inherits(error_cache_corto, "try-error"))
pred_cache <- predictor_cache(X_cache, X_cache_past)
stopifnot(
  identical(cache_calls$calibration_rows, 258L),
  identical(cache_calls$residual_history_rows, 260L),
  identical(tail(cache_calls$lambda_var, 1L), 0.8123),
  identical(tail(cache_calls$lambda_cov, 1L), 0.8765)
)
pred_cache_past3 <- predictor_cache(
  X_cache, rbind(X_cache_past, X_cache_past[1L, ])
)
X_cache_append <- rbind(X_cache, X_cache_past)
pred_cache_append <- predictor_cache(X_cache_append)
stopifnot(
  identical(cache_calls$calibration_rows, 258L),
  identical(tail(cache_calls$residual_history_rows, 2L), c(261L, 260L)),
  identical(cache_calls$base_train_rows, c(258L, 258L, 260L)),
  identical(cache_calls$base_past_rows, c(2L, 3L, 0L))
)
X_cache_changed <- X_cache
X_cache_changed[1L, 1L] <- X_cache_changed[1L, 1L] + 0.1
pred_cache_changed <- predictor_cache(X_cache_changed)
stopifnot(identical(cache_calls$calibration_rows, c(258L, 258L)))
error_getPred_corto <- try(
  getPred_base(X_cache[1:257, , drop = FALSE]), silent = TRUE
)
stopifnot(inherits(error_getPred_corto, "try-error"))

entorno <- list(
  getPred_base = .getPred_base_base,
  extraer_residuos_e2 = extraer_residuos_e2,
  construir_covarianza_ewma_x4 = construir_covarianza_ewma_x4
)
predictor <- crear_predictor_ewma_x4(
  list(lambda_var_X4 = 0.9791, lambda_cov_X4 = 0.9841139),
  entorno
)

pred <- getPred_ts(X_train, X_eval, predictor)
X_eval_alterado <- X_eval
X_eval_alterado[1L, ] <- X_eval_alterado[1L, ] + c(0.003, -0.002, 0.001, 0.006, -0.004)
pred_alterado <- getPred_ts(X_train, X_eval_alterado, predictor)

stopifnot(
  .prob_favorable_x3(c(0.25, 0.75), c(0.01, 0.02)) == 0.75,
  .prob_favorable_x3(c(0.75, 0.25), c(0.02, 0.01)) == 0.75,
  .prob_favorable_x3(c(0.25, 0.75), c(0.01, 0.01)) == 0.5
)
state_fit_test <- x3_markov(as.matrix(X_train))
stopifnot(
  is.finite(state_fit_test$prob_favorable_X3),
  state_fit_test$prob_favorable_X3 >= 0,
  state_fit_test$prob_favorable_X3 <= 1,
  length(pred$prob_favorable_X3) == nrow(X_eval),
  identical(pred$prob_favorable_X3[1L],
            pred_alterado$prob_favorable_X3[1L])
)

pred_con_probabilidad <- getPred_ts(
  X_train, X_eval,
  function(X_train, X_test_past = NULL) {
    n_past <- if (is.null(X_test_past)) 0L else nrow(X_test_past)
    list(
      mu_hat = setNames(rep(0, 5L), activos),
      Sigma_hat = diag(5L),
      prob_favorable_X3 = if (n_past == 0L) 0.25 else 0.75
    )
  }
)
pred_sin_probabilidad <- getPred_ts(
  X_train, X_eval,
  function(X_train, X_test_past = NULL) {
    list(mu_hat = setNames(rep(0, 5L), activos), Sigma_hat = diag(5L))
  }
)
stopifnot(
  identical(pred_con_probabilidad$prob_favorable_X3, c(0.25, 0.75)),
  identical(pred_sin_probabilidad$prob_favorable_X3, c(NA_real_, NA_real_))
)
stopifnot(
  max(abs(pred$mu_hat[1L, ] - pred_alterado$mu_hat[1L, ])) < 1e-14,
  max(abs(pred$Sigma_hat[, , 1L] - pred_alterado$Sigma_hat[, , 1L])) < 1e-14,
  max(abs(pred$Sigma_hat[, , 2L] - pred_alterado$Sigma_hat[, , 2L])) > 1e-10
)

no_x4 <- c(1L, 2L, 3L, 5L)
for (i in seq_len(nrow(X_eval))) {
  past <- if (i == 1L) NULL else X_eval[seq_len(i - 1L), , drop = FALSE]
  base <- .getPred_base_base(X_train, past)
  adaptada <- predictor(X_train, past)
  stopifnot(
    identical(adaptada$mu_hat, base$mu_hat),
    max(abs(adaptada$Sigma_hat[no_x4, no_x4, drop = FALSE] -
              base$Sigma_hat[no_x4, no_x4, drop = FALSE])) == 0,
    max(abs(adaptada$Sigma_hat - t(adaptada$Sigma_hat))) < 1e-14
  )
}
crear_resumen_regla <- function(log_crecimiento, max_drawdown, nll) {
  data.frame(
    estrategia = "RENT",
    log_crecimiento = log_crecimiento,
    max_drawdown = max_drawdown,
    NLL_interno = nll
  )
}
resumen_nll_solo_rent <- crear_resumen_regla(1, 0.3, 9)
resumen_rmse_solo_rent <- crear_resumen_regla(0.9, 0.1, 1)
stopifnot(
  nrow(resumen_nll_solo_rent) == 1L,
  identical(resumen_nll_solo_rent$estrategia, "RENT"),
  identical(.elegir_regla_cartera_entrega4(
    resumen_nll_solo_rent, resumen_rmse_solo_rent
  ), "NLL"),
  identical(.elegir_regla_cartera_entrega4(
    crear_resumen_regla(1, 0.3, 9),
    crear_resumen_regla(1, 0.1, 1)
  ), "RMSE"),
  identical(.elegir_regla_cartera_entrega4(
    crear_resumen_regla(1, 0.1, 1),
    crear_resumen_regla(1, 0.1, 2)
  ), "NLL")
)

crear_entorno_calibracion <- function() {
  llamadas <- new.env(parent = emptyenv())
  llamadas$optimizaciones <- 0L
  llamadas$lambda_var <- numeric()
  llamadas$gamma <- numeric()
  llamadas$lambda_cov <- numeric()
  sigma_base <- diag(c(0.010, 0.012, 0.014, 0.022, 0.018)^2)
  dimnames(sigma_base) <- list(activos, activos)
  entorno <- list(
    getPred_base = function(X_train, X_test_past = NULL) {
      list(
        mu_hat = setNames(rep(0, 5L), activos),
        Sigma_hat = sigma_base
      )
    },
    getPred_ts = function(Xtrain, Xtest, getPredFunc) {
      Xtest <- as.matrix(Xtest)
      H <- nrow(Xtest)
      mu_hat <- matrix(NA_real_, H, 5L)
      Sigma_hat <- array(NA_real_, c(5L, 5L, H))
      for (t in seq_len(H)) {
        past <- if (t == 1L) NULL else Xtest[seq_len(t - 1L), , drop = FALSE]
        pred_t <- getPredFunc(Xtrain, past)
        mu_hat[t, ] <- pred_t$mu_hat
        Sigma_hat[, , t] <- pred_t$Sigma_hat
      }
      list(
        mu_hat = mu_hat,
        Sigma_hat = Sigma_hat,
        prob_favorable_X3 = seq(0, 1, length.out = H)
      )
    },
    extraer_residuos_e2 = function(Y) tail(as.matrix(Y), 16L),
    construir_covarianza_ewma_x4 = function(
        Sigma_base, E, lambda, lambda_var = lambda) {
      llamadas$lambda_var <- c(llamadas$lambda_var, lambda_var)
      llamadas$lambda_cov <- c(llamadas$lambda_cov, lambda)
      Sigma <- Sigma_base
      Sigma[4L, 4L] <- 0.0003 + 0.0002 * lambda_var + 0.0002 * lambda
      Sigma[1L, 4L] <- Sigma[4L, 1L] <- 0.00005 * (lambda - 0.8)
      list(Sigma = Sigma)
    },
    optimizar_lambda_cov = function(f, interval) {
      llamadas$optimizaciones <- llamadas$optimizaciones + 1L
      stats::optimize(f, interval = interval)
    },
    getAlphaMV = function(mu, Sigma) rep(0.2, 5L),
    getAlphaLog = function(mu, Sigma) rep(0.2, 5L),
    getAlphaU = function(mu, Sigma, gamma_U = 50) {
      llamadas$gamma <- c(llamadas$gamma, gamma_U)
      rep(0.2, 5L)
    },
    getAlpha_ts = function(mus, Sigmas, optimizador) {
      matrix(0.2, nrow(mus), 5L)
    },
    resumenEstrategia = function(r) {
      riqueza <- c(1, cumprod(1 + r))
      c(
        rendimiento_acumulado = tail(riqueza, 1L) - 1,
        media = mean(r),
        desviacion = stats::sd(r),
        log_crecimiento = sum(log1p(r)),
        max_drawdown = max(1 - riqueza / cummax(riqueza))
      )
    }
  )
  attr(entorno, "llamadas") <- llamadas
  entorno
}

X_calibracion <- outer(seq_len(258L), 1:5, function(t, j) {
  0.01 * sin(t / (3 + j)) + 0.005 * cos(t / (2 + 2 * j))
})
colnames(X_calibracion) <- activos
entorno_calibracion <- crear_entorno_calibracion()
ajuste_calibrado <- calibrar_modelo_ewma_x4(X_calibracion, entorno_calibracion)
llamadas_calibracion <- attr(entorno_calibracion, "llamadas")
rejilla_var <- seq(0.80, 0.999, length.out = 41L)
stopifnot(
  nrow(ajuste_calibrado$perfil) == 41L,
  max(abs(ajuste_calibrado$perfil$lambda_var_X4 - rejilla_var)) < 1e-14,
  llamadas_calibracion$optimizaciones == 41L,
  identical(sort(unique(llamadas_calibracion$lambda_var)), rejilla_var),
  ajuste_calibrado$lambda_var_X4 ==
    ajuste_calibrado[[ajuste_calibrado$regla_elegida]]$lambda_var_X4,
  ajuste_calibrado$lambda_cov_X4 ==
    ajuste_calibrado[[ajuste_calibrado$regla_elegida]]$lambda_cov_X4
)

pred_base_interna <- entorno_calibracion$getPred_ts(
  X_calibracion[1:206, , drop = FALSE],
  X_calibracion[207:258, , drop = FALSE],
  entorno_calibracion$getPred_base
)
innovacion_x4 <- X_calibracion[207:258, 4L] - pred_base_interna$mu_hat[, 4L]
for (criterio in c("NLL", "RMSE")) {
  candidato <- ajuste_calibrado[[criterio]]
  i_perfil <- if (criterio == "NLL") {
    which.min(ajuste_calibrado$perfil$nll)
  } else {
    which.min(ajuste_calibrado$perfil$RMSE_X4)
  }
  h4 <- vapply(seq_len(52L), function(t) {
    candidato$predicciones_internas$Sigma_hat[4L, 4L, t]
  }, numeric(1L))
  rmse_esperado <- sqrt(mean((h4 - innovacion_x4^2)^2))
  stopifnot(
    candidato$lambda_var_X4 == ajuste_calibrado$perfil$lambda_var_X4[i_perfil],
    abs(candidato$RMSE_X4 - rmse_esperado) < 1e-14
  )
}
stopifnot(inherits(
  try(calibrar_modelo_ewma_x4(matrix(0, 378L, 5L), entorno_calibracion),
      silent = TRUE),
  "try-error"
))

pred_interna_fixture <- list(
  mu_hat = matrix(0, 52L, 5L),
  Sigma_hat = array(rep(diag(5L), 52L), c(5L, 5L, 52L)),
  prob_favorable_X3 = seq(0, 1, length.out = 52L)
)
llamadas_calibracion$gamma <- numeric()
cartera_interna <- .evaluar_carteras_internas_entrega4(
  pred_interna_fixture, matrix(0.001, 52L, 5L), entorno_calibracion
)
gamma_interna_esperada <- 30 + 34 * pred_interna_fixture$prob_favorable_X3
stopifnot(
  identical(cartera_interna$resumen$estrategia, "RENT"),
  identical(cartera_interna$retornos$observacion, 207:258),
  identical(cartera_interna$pesos$observacion, 207:258),
  isTRUE(all.equal(llamadas_calibracion$gamma, gamma_interna_esperada,
                   tolerance = 0))
)

pred_externa_fixture <- list(
  mu_hat = matrix(0.001, 120L, 5L),
  Sigma_hat = array(rep(diag(5L), 120L), c(5L, 5L, 120L)),
  prob_favorable_X3 = seq(0, 1, length.out = 120L)
)
datos_evaluacion <- as.data.frame(outer(seq_len(378L), 1:5, function(t, j) {
  0.003 * sin(t / (j + 1)) + 0.001 * cos(t * j)
}))
names(datos_evaluacion) <- activos
llamadas_calibracion$gamma <- numeric()
rent_adaptativa <- .evaluar_rent_adaptativa_entrega5(
  pred_interna_fixture,
  pred_externa_fixture,
  datos_evaluacion[207:378, activos, drop = FALSE],
  entorno_calibracion
)
probabilidades_esperadas <- c(
  pred_interna_fixture$prob_favorable_X3,
  pred_externa_fixture$prob_favorable_X3
)
gamma_esperado <- 30 + 34 * probabilidades_esperadas
stopifnot(
  identical(rent_adaptativa$gamma_diario$observacion, 207:378),
  identical(rent_adaptativa$gamma_diario$prob_favorable_X3,
            probabilidades_esperadas),
  identical(rent_adaptativa$gamma_diario$gamma_U, gamma_esperado),
  identical(rent_adaptativa$pesos_diarios$observacion, 207:378),
  identical(rent_adaptativa$retornos_diarios$observacion, 207:378),
  isTRUE(getChecks(as.matrix(
    rent_adaptativa$pesos_diarios[, paste0("peso_", activos)]
  ))),
  isTRUE(all.equal(
    llamadas_calibracion$gamma, gamma_esperado, tolerance = 0
  ))
)
retorno_reconstruido <- rowSums(
  as.matrix(rent_adaptativa$pesos_diarios[, paste0("peso_", activos)]) *
    as.matrix(datos_evaluacion[207:378, activos, drop = FALSE])
)
stopifnot(isTRUE(all.equal(
  unname(retorno_reconstruido),
  unname(rent_adaptativa$retornos_diarios$retorno_bruto),
  tolerance = 0
)))
carteras_externas <- .evaluar_carteras_externas_entrega5(
  pred_externa_fixture,
  datos_evaluacion[259:378, activos, drop = FALSE],
  rent_adaptativa,
  entorno_calibracion,
  "EWMA_X4_adaptativo"
)
stopifnot(exists(".imprimir_resumen_carteras_entrega5", mode = "function"))
salida_resumen <- paste(capture.output(
  .imprimir_resumen_carteras_entrega5(carteras_externas$resumen)
), collapse = "\n")
stopifnot(all(vapply(
  c("Inciso: MV", "Inciso: LOG", "Inciso: RENT"),
  function(texto) grepl(texto, salida_resumen, fixed = TRUE),
  logical(1L)
)))
peso_rent <- rent_adaptativa$pesos_diarios[
  rent_adaptativa$pesos_diarios$ventana == "externa",
  paste0("peso_", activos), drop = FALSE
]
peso_resumen <- carteras_externas$pesos[
  carteras_externas$pesos$estrategia == "RENT", activos, drop = FALSE
]
stopifnot(
  identical(carteras_externas$pesos$observacion, rep(259:378, 3L)),
  setequal(carteras_externas$pesos$estrategia, c("MV", "LOG", "RENT")),
  isTRUE(all.equal(unname(as.matrix(peso_rent)),
                   unname(as.matrix(peso_resumen)), tolerance = 0))
)
resumen_falso <- data.frame(
  regla = c("NLL", "RMSE"),
  log_crecimiento_medio = c(0.1, 0.2),
  max_drawdown_medio = c(0.02, 0.03),
  NLL_interno = c(-1, -0.5),
  elegida = c(TRUE, FALSE)
)
ajuste_falso <- list(regla_elegida = "NLL")
metricas_pred_falsas <- data.frame(modelo = "EWMA_X4_adaptativo")
metricas_cov_falsas <- data.frame(modelo = "EWMA_X4_adaptativo")
resultado_evaluacion <- .crear_resultado_entrega5(
  ajuste_falso,
  pred_externa_fixture,
  metricas_pred_falsas,
  metricas_cov_falsas,
  carteras_externas,
  resumen_falso,
  rent_adaptativa
)
stopifnot(
  identical(resultado_evaluacion$regla_elegida, "NLL"),
  identical(resultado_evaluacion$predicciones, pred_externa_fixture),
  identical(resultado_evaluacion$pesos, carteras_externas$pesos),
  identical(resultado_evaluacion$retornos_diarios,
            carteras_externas$retornos),
  identical(resultado_evaluacion$rent_adaptativa, rent_adaptativa),
  !any(c("comparacion_semivarianza", "comparacion_gamma_x3") %in%
         names(resultado_evaluacion))
)
ajuste_malformado <- pred_interna_fixture
ajuste_malformado$prob_favorable_X3 <- rep(0.5, 51L)
error_malformado <- try(
  .evaluar_rent_adaptativa_entrega5(
    ajuste_malformado,
    pred_externa_fixture,
    datos_evaluacion[207:378, activos, drop = FALSE],
    entorno_calibracion
  ),
  silent = TRUE
)
stopifnot(inherits(error_malformado, "try-error"))



gamma_mu <- c(0.01, 0.02)
gamma_sigma <- matrix(c(0.0001, 0.00002, 0.00002, 0.0004), nrow = 2L)
gamma_weights <- c(0.4, 0.6)
gamma_a <- 1 + sum(gamma_weights * gamma_mu)
gamma_v <- drop(crossprod(gamma_weights, gamma_sigma %*% gamma_weights))
utilidad_gamma_esperada <- function(gamma) {
  log(gamma_a) - gamma * gamma_v / (2 * gamma_a^2)
}
stopifnot(
  isTRUE(all.equal(
    utilidadU(gamma_weights, gamma_mu, gamma_sigma),
    utilidad_gamma_esperada(50), tolerance = 1e-14
  )),
  isTRUE(all.equal(
    utilidadU(gamma_weights, gamma_mu, gamma_sigma, gamma_U = 0),
    utilidad_gamma_esperada(0), tolerance = 1e-14
  )),
  isTRUE(all.equal(
    utilidadU(gamma_weights, gamma_mu, gamma_sigma, gamma_U = 100),
    utilidad_gamma_esperada(100), tolerance = 1e-14
  ))
)
gamma_default <- getAlphaU(gamma_mu, gamma_sigma)
gamma_50 <- getAlphaU(gamma_mu, gamma_sigma, gamma_U = 50)
gamma_0 <- getAlphaU(gamma_mu, gamma_sigma, gamma_U = 0)
gamma_100 <- getAlphaU(gamma_mu, gamma_sigma, gamma_U = 100)
stopifnot(
  isTRUE(all.equal(gamma_default, gamma_50, tolerance = 1e-12)),
  all(vapply(
    list(gamma_0, gamma_50, gamma_100),
    function(w) all(w >= -1e-10) && abs(sum(w) - 1) <= 1e-10,
    logical(1)
  ))
)


cat("Entrega 5 adaptive EWMA-X4, calibration, and evaluation tests passed.\n")

