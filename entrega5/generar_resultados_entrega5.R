# Rscript --vanilla entrega5/generar_resultados_entrega5.R
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
directorio <- dirname(script)
source(file.path(directorio, "eval_funcs.R"), encoding = "UTF-8")
source(file.path(directorio, "funciones_entrega.R"), chdir = TRUE, encoding = "UTF-8")
source(file.path(directorio, "generar_informe_entrega5.R"), encoding = "UTF-8")

activos <- paste0("X", 1:5)
datos <- read.csv(file.path(directorio, "stock_returns_train.csv"), check.names = FALSE)
stopifnot(nrow(datos) == 378L, all(activos %in% names(datos)))
ajuste <- .matriz_activos_entrega5(datos[1:258, activos])
validacion <- .matriz_activos_entrega5(datos[259:378, activos])

resultado <- evaluarSolucion(ajuste, validacion, getPred, getAlphaMV, getAlphaLog)
pred <- resultado$predicciones
rent <- getAlpha_ts(pred$mu_hat, pred$Sigma_hat, getAlphaU)
retorno_rent <- getRet(rent, validacion)
resultado$pesos$RENT <- rent
resultado$retornos <- cbind(resultado$retornos, RENT = rowSums(rent * validacion))
resultado$resumen_estrategias <- rbind(resultado$resumen_estrategias, data.frame(
  estrategia = "RENT", t(resumenEstrategia(resultado$retornos[, "RENT"]))
))
resultado$calibracion <- .ajuste_ewma_entrega5(ajuste)
resultado$tope_rent <- .tope_peso_rent
# Comparación que justifica el límite: mismos momentos, solo varía el tope.
pesos_topes <- list(
  `60 %` = getAlpha_ts(pred$mu_hat, pred$Sigma_hat, crear_optimizador_sharpe_con_tope(0.60)),
  `95 %` = rent,
  `Sin tope` = getAlpha_ts(pred$mu_hat, pred$Sigma_hat, optimizar_sharpe_rent)
)
resultado$comparacion_topes_rent <- do.call(rbind, lapply(names(pesos_topes), function(tope) {
  w <- pesos_topes[[tope]]
  drawdown <- resumenEstrategia(rowSums(w * validacion))[["max_drawdown"]]
  data.frame(tope = tope, retorno = getRet(w, validacion), max_drawdown = drawdown)
}))
resultado$utilidad_pronosticada <- list(
  MV = getUEval(resultado$pesos$MV, pred$mu_hat, pred$Sigma_hat, Umv),
  LOG = getUEval(resultado$pesos$LOG, pred$mu_hat, pred$Sigma_hat, Ulog),
  RENT = getUEval(rent, pred$mu_hat, pred$Sigma_hat, utilidadU)
)
stopifnot(all(vapply(resultado$pesos, getChecks, logical(1L))),
          all(rent <= resultado$tope_rent + 1e-12),
          all(is.finite(as.matrix(resultado$metricas[-1L]))),
          all(vapply(resultado$utilidad_pronosticada, function(u) {
            all(is.finite(u$ganancia) & u$ganancia >= -1e-10)
          }, logical(1L))),
          isTRUE(all.equal(retorno_rent, tail(resultado$resumen_estrategias[["rendimiento_acumulado"]], 1L))))

salida <- file.path(directorio, "resultados")
dir.create(salida, showWarnings = FALSE)
saveRDS(resultado, file.path(salida, "resultado_completo.rds"))
generar_informe_entrega5(resultado, validacion, file.path(directorio, "informe_entrega5.pdf"))
print(resultado$resumen_estrategias, row.names = FALSE)
print(resultado$metricas, row.names = FALSE)
cat(sprintf("\nCalibración: %s; lambda varianza = %.6f; lambda covarianzas = %.6f\n",
            resultado$calibracion$regla, resultado$calibracion$lambda_var_X4,
            resultado$calibracion$lambda_cov_X4))
