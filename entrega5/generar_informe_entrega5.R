generar_informe_entrega5 <- function(resultado, Y, fichero) {
  grDevices::pdf(fichero, width = 8.27, height = 11.69, paper = "special",
                 useDingbats = FALSE, title = "Prediccion y optimizacion de carteras")
  on.exit(grDevices::dev.off(), add = TRUE)
  mar_texto <- c(0, 3.5, 0, 3.5)
  mar_grafico <- c(4, 5, 2.5, 2)
  color <- c(MV = "#0072B2", LOG = "#009E73", IGUALES = "#666666", RENT = "#D55E00")
  num <- function(x, dec = 2L) formatC(x, format = "f", digits = dec, decimal.mark = ",")
  pct <- function(x, dec = 2L) paste0(num(100 * x, dec), " %")
  panel_texto <- function() {
    par(mar = mar_texto)
    plot.new()
    plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  }
  cabecera <- function(n, titulo) {
    panel_texto()
    text(0, .75, "TERCERA ENTREGA  /  ESTADÍSTICA Y OPTIMIZACIÓN  /  2026–2027",
         adj = 0, col = color["MV"], font = 2, cex = .9)
    text(1, .75, paste(n, "/ 4"), adj = 1, col = color["MV"])
    text(0, .31, titulo, adj = 0, font = 2, cex = 1.65)
    segments(0, .06, 1, .06, col = color["MV"])
  }
  apartado <- function(y, titulo, cuerpo) {
    text(0, y, titulo, adj = c(0, 1), font = 2, cex = 1.15)
    text(0, y - .055, paste(strwrap(cuerpo, width = 82), collapse = "\n"), adj = c(0, 1))
  }

  # 1. Protocolo y modelo compartido.
  layout(matrix(1:3), heights = c(1.3, 5.4, 3.8))
  cabecera(1, "Predicción y optimización de carteras")
  panel_texto()
  apartado(.94, "Decisión diaria", paste(
    "Estimamos la media y la covarianza del próximo rendimiento de X1–X5.",
    "Los tres incisos usan la misma predicción y solo invierten en largo:",
    "los cinco pesos suman uno. Las carteras se calculan antes de conocer cada retorno."
  ))
  apartado(.67, "Medias: dependencia entre activos y cambios en X3", paste(
    "Usamos un VAR(1) en X1, X2, X4 y X5: el último retorno de cada activo puede",
    "ayudar a pronosticar los demás. Para X3 permitimos dos regímenes con distinta",
    "constante y persistencia propia. La media y la varianza incorporan la incertidumbre",
    "sobre el régimen siguiente. Si no se puede estimar el modelo de regímenes,",
    "usamos un AR(2) con coeficiente de primer retardo ponderado por recencia."
  ))
  apartado(.33, "Covarianzas: actualización localizada en X4", paste(
    "Partimos de las correlaciones residuales. La EWMA da más peso a los residuos",
    "recientes para la varianza de X4 y sus cuatro covarianzas. Así adaptamos su riesgo",
    "sin introducir cinco procesos de volatilidad. Si la actualización compromete la",
    "definición positiva, acercamos solo el bloque de X4 a su valor base."
  ))
  panel_texto()
  filas <- resultado$calibracion$filas_calibracion
  bloques <- c(filas[1L] - 1L, length(filas), nrow(Y))
  bordes <- c(0, cumsum(bloques) / sum(bloques))
  rect(head(bordes, -1), .59, tail(bordes, -1), .71, col = unname(color[c("MV", "RENT", "LOG")]), border = NA)
  text((head(bordes, -1) + tail(bordes, -1)) / 2, .65, bloques, col = "white", font = 2)
  text((head(bordes, -1) + tail(bordes, -1)) / 2, .53,
       c("Ajuste inicial", "Selección", "Validación local"), cex = .9)
  apartado(.39, "Ventana expansiva", paste(
    "La EWMA se calibra con el último 20 % del entrenamiento: 52 filas en la validación",
    "local y 76 en la prueba oficial. Cada retorno revelado se incorpora al pronóstico",
    "siguiente, sin recalibrar la EWMA."
  ))

  # 2. Precisión de las medias y calibración del riesgo.
  layout(matrix(1:4), heights = c(1.3, 3.9, 3.4, 2.0))
  cabecera(2, "Diagnóstico de predicción")
  m <- resultado$metricas
  par(mar = mar_grafico)
  barplot(100 * rbind(m$RMSE, m$RMSE_media_train), beside = TRUE, names.arg = m$activo,
          col = color[c("MV", "IGUALES")], border = NA, ylab = "RMSE diario (%)",
          main = "Error frente a la media histórica")
  legend("topleft", c("Modelo", "Media histórica"), fill = color[c("MV", "IGUALES")], bty = "n")
  pred <- resultado$predicciones
  errores <- Y - pred$mu_hat
  ratio <- colMeans(errores^2) / diag(apply(pred$Sigma_hat, c(1L, 2L), mean))
  par(mar = mar_grafico)
  plot(seq_along(ratio), ratio, xaxt = "n", xlab = "", ylab = "Realizado / previsto",
       ylim = range(c(0.75, 1.15, ratio)), pch = 19, col = color["MV"],
       main = "Calibración de las varianzas marginales")
  axis(1, at = seq_along(ratio), labels = m$activo)
  abline(h = 1, lty = 2, col = color["IGUALES"])
  panel_texto()
  a <- resultado$calibracion
  apartado(.95, sprintf("Regla elegida: %s  |  EWMA varianza %s  /  covarianzas %s",
                         a$regla, num(a$lambda_var_X4, 4), num(a$lambda_cov_X4, 4)), paste(
    "Comparamos los candidatos de mejor log-verosimilitud gaussiana y menor error de",
    "varianza de X4. En el tramo interno elegimos por crecimiento logarítmico",
    "con una cartera Log adaptativa de referencia, independiente de RENT.",
    "Desempatamos por menor caída máxima y menor NLL. Un cociente superior a 1",
    "indica que el error cuadrático realizado superó la varianza pronosticada en promedio."
  ))

  # 3. Objetivos y resultados observados para los tres incisos.
  layout(matrix(1:4), heights = c(1.3, 3.8, 1.8, 3.7))
  cabecera(3, "Optimización y rentabilidad realizada")
  par(mar = mar_grafico)
  riqueza <- rbind(1, apply(1 + resultado$retornos, 2L, cumprod))
  matplot(0:nrow(Y), riqueza, type = "l", lty = c(1, 2, 3, 1), lwd = 2,
          col = color[colnames(riqueza)], xlab = "Días de validación",
          ylab = "Riqueza por unidad invertida", main = "Trayectoria desde un capital inicial de 1")
  legend("topleft", colnames(riqueza), col = color[colnames(riqueza)], lwd = 2,
         lty = c(1, 2, 3, 1), bty = "n")
  panel_texto()
  resumen <- resultado$resumen_estrategias
  valores <- cbind(resumen$estrategia, pct(resumen[["rendimiento_acumulado"]]),
                   pct(resumen$desviacion), pct(resumen$max_drawdown))
  etiquetas <- c("Estrategia", "Retorno acumulado", "Volatilidad diaria", "Caída máxima")
  for (j in seq_along(etiquetas)) {
    x <- (j - 1) / 3
    alinear <- if (j == 1) 0 else if (j == 4) 1 else .5
    text(x, .92, etiquetas[j], adj = alinear, font = 2, cex = .93)
    text(x, seq(.73, .19, length.out = nrow(valores)), valores[, j], adj = alinear)
  }
  panel_texto()
  apartado(.99, "MV y Log: gamma = 30 en ambos incisos", paste(
    "MV penaliza la varianza para equilibrar retorno y riesgo; lo resolvemos por",
    "conjuntos activos. Log aproxima el crecimiento logarítmico y lo penaliza por",
    "riesgo; usamos programación cuadrática secuencial."
  ))
  text(0, .73, "RENT: maximizar el Sharpe previsto", adj = c(0, 1), font = 2, cex = 1.15)
  text(0.5, .61, "Sharpe(w) = (w' m - rf) / sqrt(w' V w),    rf = 0",
       family = "mono", cex = 1.05)
  text(0, .48, paste(strwrap(paste(
    "m es el vector de medias previstas y V la matriz de covarianzas prevista.",
    "Dividimos el exceso de retorno esperado entre su volatilidad. Los pesos no",
    "pueden ser negativos, suman 1 y ninguno supera el 95 %. El límite se aplica",
    "al optimizar la cartera, no se recortan los pesos después."
  ), width = 82), collapse = "\n"), adj = c(0, 1))
  apartado(.21, "Qué se puntúa", paste(
    "En RENT se puntúa el retorno acumulado realizado, no el Sharpe previsto.",
    "Para puntuar MV y Log hacen falta los momentos verdaderos y las referencias",
    "easy y hard; aquí la tabla solo muestra retornos locales sin costes."
  ))

  # 4. Asignación y límites de la validación.
  layout(matrix(1:4), heights = c(1.3, 3.8, 2.65, 2.85))
  cabecera(4, "Asignación de RENT y límites")
  par(mar = mar_grafico)
  w <- resultado$pesos$RENT
  w_col <- c(unname(color[c("MV", "LOG", "RENT")]), "#AA4499", "#999933")
  x <- seq_len(nrow(w))
  bandas <- cbind(0, t(apply(w, 1L, cumsum)))
  plot(x, rep(1, length(x)), type = "n", ylim = c(0, 1), xlab = "Días de validación",
       ylab = "Fracción invertida", main = "Composición diaria de la cartera RENT")
  for (j in seq_len(ncol(w))) {
    polygon(c(x, rev(x)), c(bandas[, j], rev(bandas[, j + 1L])), col = w_col[j], border = NA)
  }
  legend("bottom", paste0("X", 1:5), fill = w_col, horiz = TRUE, bg = "white", inset = .02)
  par(mar = c(3.2, 5, 2.4, 2))
  topes <- resultado$comparacion_topes_rent
  elegido <- topes$tope == "95 %"
  plot(100 * topes$retorno, 100 * topes$max_drawdown, pch = 19,
       col = ifelse(elegido, color["RENT"], color["IGUALES"]),
       xlim = extendrange(100 * topes$retorno, f = .15),
       ylim = extendrange(100 * topes$max_drawdown, f = .22), las = 1,
       xlab = "", ylab = "Caída máxima (%)", main = "Efecto del tope en los 120 días locales")
  mtext("Retorno acumulado (%)", side = 1, line = 2)
  text(100 * topes$retorno, 100 * topes$max_drawdown, topes$tope, pos = c(4, 3, 3), cex = .9)
  panel_texto()
  apartado(.99, "Por qué un tope del 95 %", paste(
    "Evita invertir todo en un solo activo. Frente a Sharpe sin tope, cedió retorno",
    "y redujo ligeramente la caída máxima; el 60 % redujo mucho más el retorno",
    "y no mejoró la caída. El 95 % todavía permite una cartera muy concentrada."
  ))
  apartado(.52, "Alcance de la evidencia", paste(
    "Las 120 filas de validación local ya se examinaron en experimentos previos.",
    "La comparación no sustituye la prueba oficial con datos no vistos. El tope no",
    "controla directamente la rotación ni garantiza un límite a las pérdidas."
  ))
  invisible(fichero)
}
