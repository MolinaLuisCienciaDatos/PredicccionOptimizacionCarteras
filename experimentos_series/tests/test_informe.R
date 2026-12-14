# Integración end-to-end: genera el informe gráfico en R Markdown.
# Ejecutar desde la raíz: Rscript experimentos_series/tests/test_informe.R

informe <- "experimentos_series/informe_modelos.Rmd"
stopifnot(file.exists(informe))
rmd_contenido <- paste(readLines(informe, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
for (grafico in c("candidato_a <-", "candidato_b <-", "rmse-candidatos",
                  "prediccion-dos-modelos", "riqueza-carteras",
                  "pesos-temporales", "acf-residuos", "acf-residuos-cuadrados")) {
  stopifnot(grepl(grafico, rmd_contenido, fixed = TRUE))
}
stopifnot(!grepl("knitr::kable", rmd_contenido, fixed = TRUE))
generador <- "experimentos_series/tests/generar_informe.R"
stopifnot(file.exists(generador))
log <- system2(file.path(R.home("bin"), "Rscript"), generador,
               stdout = TRUE, stderr = TRUE)
status <- attr(log, "status")
if (is.null(status)) status <- 0L
if (status != 0L) stop(paste(log, collapse = "\n"))

salida_dir <- file.path("experimentos_series", "informes")
html <- file.path(salida_dir, "informe_modelos.html")
stopifnot(file.exists(html))

contenido <- paste(readLines(html, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
for (texto in c("Informe automatizado", "VAR(1) con AR(2) en X3",
                "AR(2) independientes", "puntuación oficial MV y Log", "score oficial")) {
  stopifnot(grepl(texto, contenido, fixed = TRUE))
}
stopifnot(file.exists(file.path("experimentos_series", "resultados", "resumen_modelos.csv")))
stopifnot(file.exists(file.path("experimentos_series", "resultados", "resumen_carteras.csv")))
stopifnot(file.exists(file.path("experimentos_series", "resultados", "predicciones_walk_forward.csv")))
stopifnot(file.exists(file.path("experimentos_series", "resultados", "retornos_diarios_carteras.csv")))

cat("OK: informe R Markdown HTML con gráficos predictivos, carteras y límite del score oficial.\n")
