# Rscript --vanilla entrega5/preparar_entrega.R
preparar_entrega <- function(directorio) {
  manifiesto <- c("funciones_entrega.R", "evaluar_entrega.R", "eval_funcs.R",
                  "stock_returns_train.csv", "covarianza_ewma_x4.R", "informe_entrega5.pdf")
  originales <- file.path(directorio, manifiesto)
  if (!all(file.exists(originales))) {
    stop("Faltan archivos de la entrega (código, datos o informe).", call. = FALSE)
  }
  salida <- file.path(directorio, "tercera_entrega")
  if (dir.exists(salida)) {
    extras <- setdiff(list.files(salida, all.files = TRUE, no.. = TRUE), manifiesto)
    if (length(extras)) stop("La carpeta de entrega contiene archivos ajenos: ",
                             paste(extras, collapse = ", "), call. = FALSE)
  } else {
    dir.create(salida)
  }
  stopifnot(all(file.copy(originales, salida, overwrite = TRUE)))

  temporal <- tempfile(fileext = ".zip")
  on.exit(unlink(temporal), add = TRUE)
  estado <- utils::zip(temporal, file.path(salida, manifiesto), flags = "-q -j")
  if (!identical(estado, 0L) || !setequal(utils::unzip(temporal, list = TRUE)$Name, manifiesto)) {
    stop("No se pudo crear el ZIP de entrega. Comprueba que zip esté instalado.", call. = FALSE)
  }
  destino <- file.path(directorio, "tercera_entrega.zip")
  stopifnot(file.copy(temporal, destino, overwrite = TRUE))
  cat("Carpeta:", salida, "\nZIP:", destino, "\n")
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  preparar_entrega(dirname(normalizePath(script, winslash = "/", mustWork = TRUE)))
}
