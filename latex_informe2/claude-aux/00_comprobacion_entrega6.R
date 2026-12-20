# =============================================================================
# 00_comprobacion_entrega6.R — Compara entrega2 y entrega6 en la validación local.
#
# entrega6 = entrega2 con el optimizador MV (asm_qp reescalado y getAlphaMV) de
# entrega5. Se ejecutan las tres carteras de ambas entregas con el esquema del
# evaluador (ajuste 1-258, predicción a un paso de 259-378) y se comparan sus
# pesos y rentabilidades. Además se prueban casos degenerados que acepta el
# contrato oficial (covarianza nula o singular).
#
#   cd latex_informe2/claude-aux && Rscript 00_comprobacion_entrega6.R
# =============================================================================
raiz <- normalizePath(file.path("..", ".."))

cargar <- function(carpeta) {
  e <- new.env()
  sys.source(file.path(raiz, carpeta, "eval_funcs.R"), envir = e)
  sys.source(file.path(raiz, carpeta, "funciones_entrega.R"), envir = e, chdir = TRUE)
  e
}
e2 <- cargar("entrega2")
e6 <- cargar("entrega6")

datos <- read.csv(file.path(raiz, "entrega6", "stock_returns_train.csv"))
activos <- paste0("X", 1:5)
ajuste <- datos[1:258, activos]
validacion <- as.matrix(datos[259:378, activos])

evaluar <- function(e) {
  pred <- e$getPred_ts(ajuste, validacion, e$getPred)
  pesos <- list(MV = e$getAlpha_ts(pred$mu_hat, pred$Sigma_hat, e$getAlphaMV),
                LOG = e$getAlpha_ts(pred$mu_hat, pred$Sigma_hat, e$getAlphaLog),
                RENT = e$getAlpha_ts(pred$mu_hat, pred$Sigma_hat, e$getAlphaU))
  list(pred = pred, pesos = pesos,
       resumen = t(sapply(pesos, function(w) unname(e$resumenEstrategia(rowSums(w * validacion))) |> setNames(c("rendimiento_acumulado", "media", "desviacion", "log_crecimiento", "max_drawdown")))),
       metricas = e$getPredMetrics(ajuste, validacion, pred))
}
r2 <- evaluar(e2)
r6 <- evaluar(e6)

cat("== Predicciones idénticas (mismo getPred):",
    identical(r2$pred, r6$pred), "\n")
cat("\n== Resumen en validación, entrega2 ==\n"); print(signif(r2$resumen, 6))
cat("\n== Resumen en validación, entrega6 ==\n"); print(signif(r6$resumen, 6))
cat("\n== Diferencia máxima de pesos (entrega6 - entrega2) ==\n")
print(sapply(names(r2$pesos), function(k) max(abs(r6$pesos[[k]] - r2$pesos[[k]]))))
cat("\n== Diferencia de rentabilidad acumulada (entrega6 - entrega2) ==\n")
print(r6$resumen[, "rendimiento_acumulado"] - r2$resumen[, "rendimiento_acumulado"])
cat("\n== Utilidad MV prevista media (gamma = 30) ==\n")
umv <- function(e, w) mean(e$getUEval(w, r2$pred$mu_hat, r2$pred$Sigma_hat, e$Umv)$utilidad)
print(c(entrega2 = umv(e2, r2$pesos$MV), entrega6 = umv(e6, r6$pesos$MV)))

# Casos degenerados que admite el contrato (Sigma semidefinida o nula)
cat("\n== Casos degenerados ==\n")
mu <- c(0.01, 0.02, -0.01, 0, 0.001)
casos <- list(nula = matrix(0, 5, 5),
              singular = diag(c(1e-6, 0, 0, 0, 0)),
              escala_pequena = diag(5) * 1e-10)
for (k in names(casos)) for (ent in c("entrega2", "entrega6")) {
  e <- if (ent == "entrega2") e2 else e6
  res <- tryCatch({
    w <- e$getAlpha(mu, casos[[k]], e$getAlphaMV)
    paste(round(w, 4), collapse = " ")
  }, error = function(err) paste("ERROR:", conditionMessage(err)))
  cat(sprintf("%-15s %-9s MV: %s\n", k, ent, res))
}

saveRDS(list(entrega2 = r2, entrega6 = r6), file.path("cache", "comprobacion_entrega6.rds"))
