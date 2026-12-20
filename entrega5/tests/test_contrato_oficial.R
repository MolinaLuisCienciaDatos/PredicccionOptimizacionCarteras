# Ejecutar desde la raíz del repositorio.
source("source/eval_funcs.R")
codigo <- commandArgs(trailingOnly = TRUE)
source(if (length(codigo)) codigo[[1L]] else "entrega5/funciones_entrega.R", chdir = TRUE)

datos <- read.csv("entrega5/stock_returns_train.csv")
activos <- paste0("X", 1:5)
entrenamiento <- .matriz_activos_entrega5(datos[, activos, drop = FALSE])
corto <- entrenamiento[1:35, , drop = FALSE]
stopifnot(grepl("al menos 35 filas", tryCatch(
  getPred(corto[1:34, , drop = FALSE]), error = conditionMessage
), fixed = TRUE),
          identical(.ajuste_ewma_entrega5(corto)$filas_calibracion, 29:35))
ajuste <- datos[1:258, activos, drop = FALSE]
validacion <- datos[259:261, activos, drop = FALSE]
resultado <- evaluarSolucion(ajuste, validacion, getPred, getAlphaMV, getAlphaLog)
pred <- resultado$predicciones
rent <- getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaU)
stopifnot(getChecks(rent), all(rent <= 0.95 + 1e-12),
          is.finite(getRet(rent, validacion)))

# Cambiar el retorno de hoy no altera la decisión de hoy.
validacion[1L, ] <- validacion[1L, ] + c(0.01, -0.02, 0.015, 0.03, -0.01)
causal <- getPred_ts(ajuste, validacion, getPred)
stopifnot(identical(causal$mu_hat[1L, ], pred$mu_hat[1L, ]),
          identical(causal$Sigma_hat[, , 1L], pred$Sigma_hat[, , 1L]),
          !isTRUE(all.equal(causal$mu_hat[2L, ], pred$mu_hat[2L, ])))

# NULL, el pasado vacío del evaluador y las matrices con nombres reordenados.
orden <- c(5, 2, 1, 4, 3)
stopifnot(isTRUE(all.equal(getPred(ajuste), getPred(ajuste, ajuste[FALSE, ]))),
          isTRUE(all.equal(getPred(ajuste, validacion[1, ]),
                           getPred(as.matrix(ajuste[, orden]),
                                   as.matrix(validacion[1, orden])))))

# El tamaño de calibración sigue al entrenamiento, no al pasado de prueba.
stopifnot(identical(.ajuste_ewma_entrega5(.matriz_activos_entrega5(ajuste))$filas_calibracion, 207:258))
calibracion <- .ajuste_ewma_entrega5(entrenamiento)
stopifnot(identical(calibracion$filas_calibracion, 303:378))

primera <- getPred_ts(entrenamiento, validacion, getPred)
validacion[2L, "X4"] <- validacion[2L, "X4"] - 0.08
segunda <- getPred_ts(entrenamiento, validacion, getPred)
stopifnot(identical(primera$mu_hat[1:2, ], segunda$mu_hat[1:2, ]),
          identical(primera$Sigma_hat[, , 1:2], segunda$Sigma_hat[, , 1:2]),
          !isTRUE(all.equal(primera$Sigma_hat[, , 3L], segunda$Sigma_hat[, , 3L])),
          identical(calibracion, .ajuste_ewma_entrega5(entrenamiento)))
for (optimizador in list(getAlphaMV, getAlphaLog, getAlphaU)) {
  pesos <- function(p) getAlpha_ts(p$mu_hat, p$Sigma_hat, optimizador)
  w <- pesos(primera)
  stopifnot(getChecks(w), identical(w[1:2, ], pesos(segunda)[1:2, ]))
}

# El contrato acepta covarianzas semidefinidas, incluida la matriz nula.
mu <- c(0.01, 0.02, -0.01, 0, 0.001)
sigma <- matrix(0, 5L, 5L)
for (optimizador in list(getAlphaMV, getAlphaLog)) {
  stopifnot(isTRUE(all.equal(getAlpha(mu, sigma, optimizador), c(0, 1, 0, 0, 0))),
            getChecks(getAlpha(rep(0, 5), sigma, optimizador)))
}
stopifnot(isTRUE(all.equal(getAlpha(mu, sigma, getAlphaU), c(0.05, 0.95, 0, 0, 0))),
          isTRUE(all.equal(utilidadU(c(0.05, 0.95, 0, 0, 0), mu, sigma), 0.0195)),
          max(getAlpha(rep(0, 5), sigma, getAlphaU)) <= 0.95)
cat("Contrato oficial: predicciones causales, momentos y tres optimizadores válidos.\n")
