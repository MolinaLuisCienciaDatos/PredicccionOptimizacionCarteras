generador <- "resultados_gamma_x3_z34_evaluacion/generar_informe_entrega5.R"
if (file.exists(generador)) source(generador)
if (!is.function(get0("generar_informe_entrega5", mode = "function"))) {
  stop("missing: generar_informe_entrega5", call. = FALSE)
}

resultado <- readRDS("resultados_gamma_x3_z34_evaluacion/resultado_completo.rds")
datos <- read.csv("stock_returns_train.csv", check.names = FALSE)
stopifnot(
  !any(c("comparacion_semivarianza", "comparacion_gamma_x3") %in%
         names(resultado)),
  !file.exists("resultados_gamma_x3_z34_evaluacion/informe_gamma_x3_z34.html")
)
salida <- tempfile("informe_entrega5_test_")
dir.create(salida)
local({
  on.exit(unlink(salida, recursive = TRUE), add = TRUE)
  generar_informe_entrega5(resultado, datos, salida)

  informe_path <- file.path(salida, "informe_gamma_x3_z34.md")
  stopifnot(file.exists(informe_path))
  informe <- paste(readLines(informe_path, warn = FALSE), collapse = "\n")
  lambdas_seleccionadas <- resultado$ajuste_lambda
  stopifnot(grepl(sprintf("lambda_var_X4=%.4f",
                          lambdas_seleccionadas$lambda_var_X4),
                   informe, fixed = TRUE))
  stopifnot(grepl(sprintf("lambda_cov_X4=%.7f",
                          lambdas_seleccionadas$lambda_cov_X4),
                   informe, fixed = TRUE))
  stopifnot(grepl("selección", informe, fixed = TRUE))
  stopifnot(grepl("gamma_t = 30 + 34 p_t", informe, fixed = TRUE))
  stopifnot(grepl("únicamente RENT", informe, fixed = TRUE))
  stopifnot(!grepl("z=20|resultado_grid_gamma_z_0_50|barrido retrospectivo",
                   informe, ignore.case = TRUE))
  stopifnot(!grepl("gamma=50|gamma_50|semivarianza|downside",
                   informe, ignore.case = TRUE))

  imagenes <- c(
    "retorno_acumulado_gamma_z34.png",
    "volatilidad_movil_20d.png",
    "drawdown_gamma_z34.png",
    "pesos_rent_adaptativa_z34.png",
    "predicciones_medias_vs_observado.png",
    "matrices_covarianza_externas.png",
    "covarianzas_x4_vs_momentos_realizados.png"
  )
  links <- regmatches(informe, gregexpr('src="graficos/[^\"]+\\.png"', informe))[[1L]]
  stopifnot(length(links) == length(imagenes))
  stopifnot(all(vapply(imagenes, function(x) grepl(x, informe, fixed = TRUE), logical(1L))))
  stopifnot(all(file.exists(file.path(salida, "graficos", imagenes))))
  firma_png <- as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a))
  for (imagen in imagenes) {
    ruta <- file.path(salida, "graficos", imagen)
    stopifnot(file.info(ruta)$size > 0)
    stopifnot(identical(readBin(ruta, what = "raw", n = 8L), firma_png))
  }

  rent <- resultado$rent_adaptativa$resumen
  externa <- rent[rent$ventana == "externa", , drop = FALSE]
  retorno_esperado <- sprintf("%.4f%%", 100 * externa$retorno_acumulado)
  stopifnot(grepl(retorno_esperado, informe, fixed = TRUE))
})

cat("Entrega5 report content and seven linked PNG charts passed.\n")
