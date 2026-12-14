# Renderiza informe_modelos.Rmd a HTML autocontenido con rmarkdown.
# Ejecutar desde la raíz: Rscript experimentos_series/tests/generar_informe.R

if (!requireNamespace("rmarkdown", quietly = TRUE)) {
  stop("Falta el paquete R 'rmarkdown'. Instálalo antes de generar el informe.")
}

# RStudio incluye Pandoc dentro de Quarto, pero rmarkdown no lo detecta por
# defecto en una sesión Rscript. Señálale la carpeta que contiene pandoc.exe.
if (!rmarkdown::pandoc_available()) {
  quarto <- Sys.which("quarto")
  if (nzchar(quarto)) {
    quarto_dir <- normalizePath(dirname(quarto), winslash = "/", mustWork = TRUE)
    pandoc_dir <- file.path(quarto_dir, "tools")
    if (file.exists(file.path(pandoc_dir, "pandoc.exe"))) {
      Sys.setenv(RSTUDIO_PANDOC = pandoc_dir)
      rmarkdown::find_pandoc(cache = FALSE, dir = pandoc_dir)
    }
  }
}
if (!rmarkdown::pandoc_available()) {
  stop("rmarkdown requiere Pandoc (>= 1.12.3). Comprueba la instalación de Quarto/RStudio.")
}

# Ejecuta el comparador walk-forward: entrena candidatos, aplica optimizadores
# del proyecto y persiste métricas, predicciones y retornos a CSV/RDS.
comparador <- system2(file.path(R.home("bin"), "Rscript"),
                      "experimentos_series/comparar_modelos.R",
                      stdout = TRUE, stderr = TRUE)
status_comparador <- attr(comparador, "status")
if (is.null(status_comparador)) status_comparador <- 0L
if (status_comparador != 0L) {
  stop(paste(c("Falló comparar_modelos.R:", comparador), collapse = "\n"))
}

datos_informe <- readRDS("experimentos_series/resultados/informe_datos.rds")
list2env(datos_informe, envir = .GlobalEnv)

informe <- "experimentos_series/informe_modelos.Rmd"
salida <- "experimentos_series/informes"
dir.create(salida, showWarnings = FALSE, recursive = TRUE)
html <- file.path(salida, "informe_modelos.html")

render_env <- new.env(parent = .GlobalEnv)
render_env$candidato_a <- "VAR_1_AR2_X3"
render_env$candidato_b <- "AR_independiente_2"
render_env$descripcion_a <- "VAR(1) con AR(2) en X3"
render_env$descripcion_b <- "AR(2) independientes"

render <- rmarkdown::render(
  input = informe,
  output_file = basename(html),
  output_dir = dirname(html),
  quiet = TRUE,
  envir = render_env,
  params = list(fecha_informe = Sys.Date())
)
if (!file.exists(html)) stop("rmarkdown terminó sin generar el HTML esperado.")

cat("Informe generado:", normalizePath(render, winslash = "/"), "\n")
cat("Modelos reentrenados y evaluados: seis; optimizadores usados: MV, LOG y U.\n")
