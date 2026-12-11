# Comprobación de la entrega con el esquema de evaluar_ejemplo.R:
# ajuste con las 258 primeras observaciones y validación con las 120 siguientes.
source("eval_funcs.R")
source("funciones_entrega.R")


Xv   <- as.matrix(validacion)
sig  <- t(sapply(1:nrow(Xv), function(h) sqrt(diag(pred$Sigma_hat[, , h]))))  # sigma prevista
dias <- 259:378

par(mfrow = c(3, 2), mar = c(3.5, 3.5, 2, 1), mgp = c(2, 0.6, 0))
for (j in 1:5) {
  inf   <- pred$mu_hat[, j] - 1.96 * sig[, j]
  sup   <- pred$mu_hat[, j] + 1.96 * sig[, j]
  fuera <- Xv[, j] < inf | Xv[, j] > sup
  plot(dias, 100 * Xv[, j], type = "n", ylim = 100 * range(inf, sup, Xv[, j]),
       xlab = "Día", ylab = "Rendimiento (%)",
       main = sprintf("X%d: cobertura %.1f %%", j, 100 * mean(!fuera)))
  polygon(c(dias, rev(dias)), 100 * c(inf, rev(sup)),
          col = adjustcolor("steelblue", 0.25), border = NA)            # banda del 95 %
  lines(dias, 100 * pred$mu_hat[, j], col = "steelblue", lwd = 2)       # media prevista
  points(dias, 100 * Xv[, j], pch = 16, cex = 0.6,
         col = ifelse(fuera, "red", "grey30"))                          # observados
}
plot.new()
legend("center", c("rendimiento observado", "fuera de la banda", "media prevista", "banda del 95 %"),
       pch = c(16, 16, NA, 15), lty = c(NA, NA, 1, NA), lwd = c(NA, NA, 2, NA),
       col = c("grey30", "red", "steelblue", adjustcolor("steelblue", 0.25)),
       pt.cex = c(1, 1, 1, 2), bty = "n")









Xv    <- as.matrix(validacion)
E     <- Xv - pred$mu_hat                    # errores: observado - previsto
dias  <- 259:378
tramo <- rep(1:6, each = 20)                 # 6 tramos de 20 días, fijados de antemano

par(mfrow = c(3, 2), mar = c(3.5, 3.5, 2, 1), mgp = c(2, 0.6, 0))
for (j in 1:5) {
  e  <- 100 * E[, j]
  mt <- tapply(e, tramo, mean)               # media de los errores en cada tramo
  et <- sd(e) / sqrt(nrow(E))                # error típico de la media global
  plot(dias, e, pch = 16, cex = 0.5, col = "grey50",
       xlab = "Día", ylab = "Error (%)",
       main = sprintf("X%d: sesgo %.2f %% (%.1f errores típicos)", j, mean(e), mean(e) / et))
  abline(h = 0, col = "black")
  abline(h = mean(e), col = "red", lty = 2)  # sesgo global
  segments(dias[seq(1, 120, by = 20)], mt, dias[seq(20, 120, by = 20)], mt,
           col = "steelblue", lwd = 3)       # media por tramo
}
plot.new()
legend("center", c("error diario", "media por tramo de 20 días", "sesgo global", "cero"),
       pch = c(16, NA, NA, NA), lty = c(NA, 1, 2, 1), lwd = c(NA, 3, 1, 1),
       col = c("grey50", "steelblue", "red", "black"), bty = "n")

# Contraste de Welch: ¿cambia la media del error entre la 1.ª y la 2.ª mitad?
welch <- t(sapply(1:5, function(j) {
  tt <- t.test(E[1:60, j], E[61:120, j])
  c(media_1a_mitad = 100 * mean(E[1:60, j]),
    media_2a_mitad = 100 * mean(E[61:120, j]),
    p_valor = tt$p.value)
}))
rownames(welch) <- paste0("X", 1:5)
round(welch, 3)






fichero <- if (file.exists("stock_returns_train.csv")) "stock_returns_train.csv" else "stock_returns_train.csv"
datos <- read.csv(fichero)
activos <- paste0("X", 1:5)
ajuste <- datos[1:258, activos, drop = FALSE]
validacion <- datos[259:378, activos, drop = FALSE]

pred <- getPred_ts(ajuste, validacion, getPred)
optimizadores <- list(MV = getAlphaMV, LOG = getAlphaLog, RENT = getAlphaU)
for (inciso in names(optimizadores)) {
  pesos <- getAlpha_ts(pred$mu_hat, pred$Sigma_hat, optimizadores[[inciso]])
  cat("\nInciso:", inciso, "\n")
  print(resumenEstrategia(rowSums(pesos * as.matrix(validacion))))
}
print(getPredMetrics(ajuste, validacion, pred))
