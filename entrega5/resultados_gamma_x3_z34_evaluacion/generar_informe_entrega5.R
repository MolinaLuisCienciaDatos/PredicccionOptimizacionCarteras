source("eval_funcs.R")
source("funciones_entrega.R")
source("modelo_ewma_x4.R")
source("funciones_gamma_x3.R")
source("soporte_evaluacion_entrega5.R")

.md_table_entrega5 <- function(x) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  cell <- function(v) {
    if (is.na(v)) "—" else gsub("\\|", "\\\\|", as.character(v))
  }
  header <- paste0("| ", paste(names(x), collapse = " | "), " |")
  rule <- paste0("| ", paste(rep("---", ncol(x)), collapse = " | "), " |")
  rows <- if (nrow(x)) vapply(seq_len(nrow(x)), function(i) {
    paste0("| ", paste(vapply(x[i, , drop = FALSE], cell, character(1L)),
                      collapse = " | "), " |")
  }, character(1L)) else character()
  paste(c(header, rule, rows), collapse = "\n")
}

.pct_entrega5 <- function(x, digits = 4L) {
  ifelse(is.na(x), "NA", sprintf(paste0("%.", digits, "f%%"), 100 * x))
}

.rolling_mean_entrega5 <- function(x, width = 20L) {
  vapply(seq_along(x), function(i) {
    if (i < width) NA_real_ else mean(x[(i - width + 1L):i])
  }, numeric(1L))
}


.plot_png_entrega5 <- function(path, draw, width = 1400L, height = 850L) {
  grDevices::png(path, width = width, height = height, res = 120)
  on.exit(grDevices::dev.off(), add = TRUE)
  draw()
}

.generar_graficos_entrega5 <- function(resultado, datos, directorio_salida) {
  activos <- paste0("X", 1:5)
  regla <- resultado$regla_elegida
  pred_int <- resultado$ajuste_lambda[[regla]]$predicciones_internas
  pred_ext <- resultado$predicciones
  obs <- 207:378
  Y <- as.matrix(datos[obs, activos, drop = FALSE])
  mu <- rbind(pred_int$mu_hat, pred_ext$mu_hat)
  errores <- Y - mu
  Sigma <- array(NA_real_, dim = c(5L, 5L, 172L))
  Sigma[, , 1:52] <- pred_int$Sigma_hat
  Sigma[, , 53:172] <- pred_ext$Sigma_hat

  rent <- resultado$rent_adaptativa
  retornos <- rent$retornos_diarios
  pesos <- rent$pesos_diarios
  retornos <- retornos[order(retornos$observacion), , drop = FALSE]
  pesos <- pesos[order(pesos$observacion), , drop = FALSE]
  x_obs <- as.integer(retornos$observacion)
  stopifnot(length(x_obs) == 172L,
            identical(x_obs, as.integer(pesos$observacion)))
  riqueza <- cumprod(1 + retornos$retorno_bruto)
  retorno_acumulado <- riqueza - 1
  volatilidad <- vapply(seq_along(retornos$retorno_bruto), function(i) {
    if (i < 20L) NA_real_ else stats::sd(retornos$retorno_bruto[(i - 19L):i])
  }, numeric(1L))
  drawdown <- riqueza / cummax(riqueza) - 1

  .plot_png_entrega5(file.path(directorio_salida, "retorno_acumulado_gamma_z34.png"), function() {
    plot(x_obs, 100 * retorno_acumulado, type = "l", lwd = 2,
         col = "#1b6ca8", xlab = "Observacion", ylab = "Retorno acumulado (%)",
         main = "RENT adaptativa: trayectoria acumulada")
    abline(v = 258.5, lty = 2, col = "gray40")
  })

  .plot_png_entrega5(file.path(directorio_salida, "volatilidad_movil_20d.png"), function() {
    plot(x_obs, 100 * volatilidad, type = "l", lwd = 2, col = "#1b6ca8",
         xlab = "Observacion", ylab = "Volatilidad movil (%)",
         main = "Volatilidad realizada: ventana de 20 dias")
    abline(v = 258.5, lty = 2, col = "gray40")
  })

  .plot_png_entrega5(file.path(directorio_salida, "drawdown_gamma_z34.png"), function() {
    plot(x_obs, 100 * drawdown, type = "l", lwd = 2, col = "#1b6ca8",
         xlab = "Observacion", ylab = "Drawdown (%)",
         main = "RENT adaptativa: caída desde el máximo")
    abline(v = 258.5, lty = 2, col = "gray40")
  })

  peso_adaptativo <- pesos
  w <- as.matrix(peso_adaptativo[paste0("peso_", activos)])
  .plot_png_entrega5(file.path(directorio_salida, "pesos_rent_adaptativa_z34.png"), function() {
    matplot(peso_adaptativo$observacion, 100 * w, type = "l", lty = 1,
            lwd = 1.6, col = 1:5, ylim = c(0, 100),
            xlab = "Observacion", ylab = "Peso (%)",
            main = "Pesos diarios de RENT adaptativa")
    abline(v = 258.5, lty = 2, col = "gray40")
    legend("topright", activos, col = 1:5, lty = 1, lwd = 1.6,
           bty = "n", ncol = 5)
  })

  .plot_png_entrega5(file.path(directorio_salida, "predicciones_medias_vs_observado.png"),
                     function() {
    old <- par(mfrow = c(5L, 1L), mar = c(2.5, 4, 2, 1))
    on.exit(par(old), add = TRUE)
    for (j in seq_along(activos)) {
      plot(obs, 100 * Y[, j], type = "l", col = "gray35", lwd = 1.2,
           xlab = "Observacion", ylab = "Retorno (%)", main = activos[j])
      lines(obs, 100 * mu[, j], col = "#1b6ca8", lwd = 1.5)
      if (j == 1L) legend("topleft", c("Observado", "Media pronosticada"),
                          col = c("gray35", "#1b6ca8"), lty = 1, bty = "n")
      abline(v = 258.5, lty = 2, col = "gray40")
    }
  }, height = 1200L)

  media_sigma <- apply(Sigma[, , 53:172, drop = FALSE], c(1L, 2L), mean)
  momento_observado <- crossprod(errores[53:172, , drop = FALSE]) / 120
  diferencia <- media_sigma - momento_observado
  .plot_png_entrega5(file.path(directorio_salida, "matrices_covarianza_externas.png"),
                     function() {
    old <- par(mfrow = c(1L, 3L), mar = c(4, 4, 3, 1))
    on.exit(par(old), add = TRUE)
    diverging <- grDevices::colorRampPalette(c("#2166ac", "white", "#b2182b"))(31L)
    lim <- max(abs(c(media_sigma, momento_observado)))
    draw_matrix <- function(x, title, scale) {
      image(1:5, 1:5, x, col = diverging, zlim = scale, axes = FALSE,
            xlab = "", ylab = "", main = title)
      axis(1, at = 1:5, labels = activos)
      axis(2, at = 1:5, labels = rev(activos), las = 1)
      text(rep(1:5, times = 5L), rep(1:5, each = 5L),
           labels = formatC(as.vector(x), format = "e", digits = 1L), cex = 0.62)
    }
    draw_matrix(media_sigma[5:1, , drop = FALSE], "Covarianza pronosticada media",
                c(-lim, lim))
    draw_matrix(momento_observado[5:1, , drop = FALSE], "Segundo momento residual",
                c(-lim, lim))
    draw_matrix(diferencia[5:1, , drop = FALSE], "Pronosticado menos observado",
                c(-max(abs(diferencia)), max(abs(diferencia))))
  }, height = 560L)

  .plot_png_entrega5(file.path(directorio_salida, "covarianzas_x4_vs_momentos_realizados.png"),
                     function() {
    old <- par(mfrow = c(5L, 1L), mar = c(2.5, 4, 2, 1))
    on.exit(par(old), add = TRUE)
    for (j in seq_along(activos)) {
      observado <- errores[, 4L] * errores[, j]
      suavizado <- .rolling_mean_entrega5(observado, 20L)
      pronosticado <- Sigma[4L, j, ]
      limite <- range(c(observado, suavizado, pronosticado), na.rm = TRUE)
      plot(obs, observado, type = "n", ylim = limite, xlab = "Observacion",
           ylab = "Momento", main = paste("Covarianza X4-", activos[j], sep = ""))
      lines(obs, observado, col = "gray75")
      lines(obs, suavizado, col = "#b4462f", lwd = 1.5)
      lines(obs, pronosticado, col = "#1b6ca8", lwd = 1.5)
      if (j == 1L) legend("topleft", c("Producto de errores", "Media movil 20d", "Pronosticado"),
                          col = c("gray75", "#b4462f", "#1b6ca8"), lty = 1, bty = "n")
      abline(v = 258.5, lty = 2, col = "gray40")
    }
  }, height = 1200L)

  invisible(list(
    prediction_mean = mu,
    prediction_covariance = Sigma,
    realized_errors = errores,
    observations = obs
  ))
}

generar_informe_entrega5 <- function(resultado, datos, directorio_salida) {
  activos <- paste0("X", 1:5)
  if (!is.list(resultado) || !is.data.frame(datos) || nrow(datos) != 378L ||
      !all(activos %in% names(datos))) {
    stop("Se requieren los resultados de Entrega5 y 378 filas con X1-X5.",
         call. = FALSE)
  }
  dir.create(directorio_salida, recursive = TRUE, showWarnings = FALSE)
  directorio_graficos <- file.path(directorio_salida, "graficos")
  dir.create(directorio_graficos, recursive = TRUE, showWarnings = FALSE)

  regla <- resultado$regla_elegida
  ajuste <- resultado$ajuste_lambda
  pred_int <- ajuste[[regla]]$predicciones_internas
  pred_ext <- resultado$predicciones
  Y_int <- as.matrix(datos[207:258, activos, drop = FALSE])
  Y_ext <- as.matrix(datos[259:378, activos, drop = FALSE])
  metricas_pred_int <- data.frame(
    ventana = "Interna (52)",
    getPredMetrics(as.matrix(datos[1:206, activos, drop = FALSE]), Y_int, pred_int),
    stringsAsFactors = FALSE
  )
  metricas_pred_ext <- data.frame(
    ventana = "Externa (120)",
    getPredMetrics(as.matrix(datos[1:258, activos, drop = FALSE]), Y_ext, pred_ext),
    stringsAsFactors = FALSE
  )
  metricas_pred <- rbind(metricas_pred_int, metricas_pred_ext)
  metricas_cov_int <- .metricas_covarianza_entrega5(pred_int, Y_int, "Interna (52)")
  metricas_cov_int$ventana <- metricas_cov_int$modelo
  metricas_cov_int$modelo <- "EWMA_X4_adaptativo"
  metricas_cov_ext <- resultado$metricas_covarianza
  metricas_cov_ext$ventana <- "Externa (120)"
  metricas_cov <- rbind(metricas_cov_int, metricas_cov_ext)

  utils::write.csv(metricas_pred,
                   file.path(directorio_salida, "metricas_prediccion_interna_externa.csv"),
                   row.names = FALSE)
  utils::write.csv(metricas_cov,
                   file.path(directorio_salida, "metricas_covarianza_interna_externa.csv"),
                   row.names = FALSE)

  graficos <- .generar_graficos_entrega5(resultado, datos, directorio_graficos)
  rent <- resultado$rent_adaptativa
  resumen <- rent$resumen
  ventanas <- c("interna", "externa", "completa")
  nombres_ventana <- c(
    interna = "Interna (52)",
    externa = "Externa (120)",
    completa = "Completa (172)"
  )
  cartera_table <- do.call(rbind, lapply(ventanas, function(ventana) {
    item <- resumen[resumen$ventana == ventana, , drop = FALSE]
    data.frame(
      Ventana = unname(nombres_ventana[ventana]),
      Estrategia = "RENT adaptativa (gamma=30+34p)",
      `Retorno acumulado` = .pct_entrega5(item$retorno_acumulado),
      `Volatilidad diaria` = .pct_entrega5(item$volatilidad),
      `Máximo drawdown` = .pct_entrega5(item$max_drawdown),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }))

  gamma <- rent$gamma_diario$gamma_U
  probability <- rent$gamma_diario$prob_favorable_X3
  gamma_summary <- sprintf(
    "En %d decisiones hay %d probabilidades X3 disponibles; gamma toma valores entre %.2f y %.2f (media %.2f).",
    length(gamma), sum(is.finite(probability)), min(gamma, na.rm = TRUE),
    max(gamma, na.rm = TRUE), mean(gamma, na.rm = TRUE)
  )
  pesos_diarios <- rent$pesos_diarios
  weights_table <- data.frame(
    Ventana = c("Interna", "Externa"),
    as.data.frame(rbind(
      colMeans(as.matrix(pesos_diarios[
        pesos_diarios$ventana == "interna", paste0("peso_", activos), drop = FALSE
      ]), na.rm = TRUE),
      colMeans(as.matrix(pesos_diarios[
        pesos_diarios$ventana == "externa", paste0("peso_", activos), drop = FALSE
      ]), na.rm = TRUE)
    ) * 100, check.names = FALSE),
    check.names = FALSE
  )
  names(weights_table) <- c("Ventana", paste0(activos, " (%)"))
  weights_table[-1] <- lapply(weights_table[-1], function(x) sprintf("%.2f", x))
  pred_table <- data.frame(
    Ventana = metricas_pred$ventana,
    Serie = metricas_pred$activo,
    `RMSE (%)` = sprintf("%.4f", 100 * metricas_pred$RMSE),
    `MAE (%)` = sprintf("%.4f", 100 * metricas_pred$MAE),
    `Sesgo (%)` = sprintf("%.4f", 100 * metricas_pred$sesgo),
    `RMSE media histórica (%)` = sprintf("%.4f", 100 * metricas_pred$RMSE_media_train),
    `Cobertura 95%` = sprintf("%.1f%%", 100 * metricas_pred$cobertura_95),
    `NLL normal` = sprintf("%.4f", metricas_pred$NLL_normal),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  ratio_cols <- paste0("ratio_varianza_observada_pronosticada_", activos)
  covariance_table <- data.frame(
    Ventana = metricas_cov$ventana,
    `NLL multivariante` = sprintf("%.5f", metricas_cov$NLL_gaussiana_multivariante),
    `RMSE segundo momento` = sprintf("%.6g", metricas_cov$RMSE_segundo_momento_covarianza),
    `RMSE correlación` = sprintf("%.5f", metricas_cov$RMSE_correlacion),
    as.data.frame(lapply(metricas_cov[ratio_cols], function(x) sprintf("%.3f", x)),
                  check.names = FALSE),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  names(covariance_table) <- c(
    "Ventana", "NLL multivariante", "RMSE segundo momento",
    "RMSE correlación", paste("Ratio var", activos)
  )
  selected <- ajuste$perfil[which(ajuste$perfil$lambda_var_X4 == ajuste$lambda_var_X4)[1L], , drop = FALSE]
  nll_selected <- ajuste[[regla]]$nll
  rmse_selected <- selected$RMSE_X4
  report <- c(
    "# Informe de Entrega5: EWMA-X4 y RENT adaptativa z=34",
    "",
    "## Resumen ejecutivo",
    "",
    sprintf("RENT usa `gamma_t = 30 + 34 p_t`, con `p_t` como probabilidad causal del estado favorable de X3. %s",
            gamma_summary),
    sprintf("La calibración seleccionó `%s`, con `lambda_var_X4=%.4f`, `lambda_cov_X4=%.7f`, NLL interno `%.5f` y RMSE interno de varianza X4 `%.8f`.",
            regla, ajuste$lambda_var_X4, ajuste$lambda_cov_X4, nll_selected, rmse_selected),
    sprintf("En la ventana externa, la cartera RENT adaptativa obtuvo retorno acumulado %s, volatilidad diaria %s y máximo drawdown %s.",
            .pct_entrega5(resumen$retorno_acumulado[resumen$ventana == "externa"]),
            .pct_entrega5(resumen$volatilidad[resumen$ventana == "externa"]),
            .pct_entrega5(resumen$max_drawdown[resumen$ventana == "externa"])),
    "",
    "La ventana externa se ha examinado en experimentos previos; no es una evaluación final intocable. Además, las 52 filas internas participan en la selección de parámetros y en la elección de regla, por lo que su rendimiento de cartera puede ser optimista.",
    "",
    "## Modelo y evaluación",
    "",
    "EWMA actualiza la varianza de X4 y sus cuatro covarianzas cruzadas; las otras entradas siguen la matriz base. La calibración mantiene candidatos por NLL gaussiano multivariante y RMSE de varianza X4; para cada candidato se evalúa únicamente RENT con `gamma_t = 30 + 34 p_t` y se selecciona por crecimiento logarítmico, luego máximo drawdown y NLL.",
    "",
    "Se usan las 378 filas originales con X1–X5: ajuste inicial en filas 1–206, selección interna en 207–258 y evaluación externa walk-forward en 259–378. La trayectoria completa concatena las ventanas interna y externa sin reiniciar la riqueza.",
    "",
    "## Resultados de cartera",
    "",
    .md_table_entrega5(cartera_table),
    "",
    "El retorno acumulado es `prod(1+r_t)-1`; la volatilidad es la desviación estándar muestral de retornos diarios; el drawdown máximo es la mayor caída de la riqueza compuesta desde un máximo anterior. Se muestran las ventanas interna, externa y completa de la única RENT entregada.",
    "",
    "### Trayectorias y asignación",
    "",
    "<img src=\"graficos/retorno_acumulado_gamma_z34.png\" alt=\"Retorno acumulado de RENT adaptativa\">",
    "",
    "<img src=\"graficos/volatilidad_movil_20d.png\" alt=\"Volatilidad diaria móvil de 20 días\">",
    "",
    "<img src=\"graficos/drawdown_gamma_z34.png\" alt=\"Drawdown de RENT adaptativa\">",
    "",
    "<img src=\"graficos/pesos_rent_adaptativa_z34.png\" alt=\"Pesos diarios de RENT adaptativa\">",
    "",
    "## Predicciones de medias",
    "",
    "La tabla compara medias pronosticadas con retornos observados por serie. RMSE, MAE, sesgo y RMSE de referencia se expresan como porcentaje de retorno diario; cobertura usa `±1.96` desviaciones típicas pronosticadas. NLL normal menor es mejor.",
    "",
    .md_table_entrega5(pred_table),
    "",
    "<img src=\"graficos/predicciones_medias_vs_observado.png\" alt=\"Medias pronosticadas y retornos observados X1 a X5\">",
    "",
    "## Estimación de covarianzas",
    "",
    "NLL multivariante y RMSE de segundo momento resumen el ajuste agregado. El segundo momento observado se calcula con errores `observado − media pronosticada`; los productos de errores son ruidosos día a día y sirven como proxy realizado, no como covarianza latente verdadera. Los ratios comparan segundo momento observado con varianza pronosticada media; 1 indica calibración agregada aproximada.",
    "",
    .md_table_entrega5(covariance_table),
    "",
    "<img src=\"graficos/matrices_covarianza_externas.png\" alt=\"Covarianza pronosticada y segundo momento residual externo\">",
    "",
    "<img src=\"graficos/covarianzas_x4_vs_momentos_realizados.png\" alt=\"Covarianzas X4 pronosticadas y productos de errores observados\">",
    "",
    "## Pesos medios de RENT adaptativa",
    "",
    .md_table_entrega5(weights_table),
    "",
    "Los pesos medios ocultan cambios diarios; la figura muestra su trayectoria. No se descuentan costes de transacción.",
    "",
    "## Archivos",
    "",
    "- `resultado_completo.rds`: predicciones, covarianzas, pesos, retornos y calibración.",
    "- `metricas_prediccion_interna_externa.csv` y `metricas_covarianza_interna_externa.csv`: métricas por ventana.",
    "- `graficos/`: siete figuras PNG enlazadas desde este informe.",
    "- `generar_informe_entrega5.R`: generador reproducible desde la raíz de `entrega5/`.",
    ""
  )
  informe <- file.path(directorio_salida, "informe_gamma_x3_z34.md")
  writeLines(report, informe, useBytes = TRUE)
  invisible(list(
    informe = informe,
    metricas_prediccion = file.path(directorio_salida, "metricas_prediccion_interna_externa.csv"),
    metricas_covarianza = file.path(directorio_salida, "metricas_covarianza_interna_externa.csv"),
    graficos = list.files(directorio_graficos, pattern = "\\.png$", full.names = TRUE)
  ))
}

if (sys.nframe() == 0L) {
  directorio_salida <- "resultados_gamma_x3_z34_evaluacion"
  resultado <- readRDS(file.path(directorio_salida, "resultado_completo.rds"))
  datos <- utils::read.csv("stock_returns_train.csv", check.names = FALSE)
  salidas <- generar_informe_entrega5(resultado, datos, directorio_salida)
  cat("Informe:", salidas$informe, "\n")
  cat("Gráficas:", length(salidas$graficos), "\n")
}
