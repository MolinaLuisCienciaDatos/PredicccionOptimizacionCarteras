# =============================================================================
# 00_comun.R — Configuración común para las figuras del informe final.
#
# Ejecutar los scripts desde latex_informe/claude-aux:
#   cd latex_informe/claude-aux && Rscript generar_figuras.R
#
# Carga los datos, las funciones entregadas (entrega5/funciones_entrega.R) y el
# evaluador oficial sin modificarlos. Define la paleta, el tema y utilidades.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

dir_aux     <- normalizePath(".")
dir_entrega <- normalizePath(file.path(dir_aux, "..", "..", "entrega5"))
dir_figuras <- file.path(dir_aux, "figuras")
dir_cache   <- file.path(dir_aux, "cache")
dir.create(dir_figuras, showWarnings = FALSE)
dir.create(dir_cache, showWarnings = FALSE)

# Código entregado (sin cambios) y evaluador oficial
source(file.path(dir_entrega, "eval_funcs.R"), encoding = "UTF-8")
source(file.path(dir_entrega, "funciones_entrega.R"), chdir = TRUE, encoding = "UTF-8")

activos <- paste0("X", 1:5)
datos   <- read.csv(file.path(dir_entrega, "stock_returns_train.csv"))
Y       <- as.matrix(datos[, activos])
n_aj    <- 258L                      # filas de ajuste; 259-378 son de validación
dias_val <- (n_aj + 1L):nrow(Y)

# ---- Paleta (validada con el script de dataviz) ------------------------------
# Activos: huecos 1-5 de la paleta categórica de referencia (orden fijo).
col_activo <- c(X1 = "#257de0", X2 = "#f47230", X3 = "#00b894",
                X4 = "#f2a600", X5 = "#ee7fac")
# Estrategias: huecos 6-8 + gris neutro (referencia, siempre con trazo discontinuo)
col_estr <- c(MV = "#008a17", Log = "#6a4ce2", RENT = "#ec4647",
              `Pesos iguales` = "#666666")
# Divergente azul-rojo con punto medio gris
col_div <- c(neg = "#ec4647", mid = "#efefef", pos = "#257de0")
gris_txt  <- "#191919"
gris_sec  <- "#666666"
gris_grid <- "#e6e6e6"

fuente <- "Open Sans"

tema_informe <- function(base = 7.5) {
  theme_minimal(base_size = base, base_family = fuente) +
    theme(
      text             = element_text(colour = gris_txt, family = fuente),
      axis.text        = element_text(colour = gris_sec, size = rel(0.9)),
      axis.title       = element_text(colour = gris_txt, size = rel(0.95)),
      panel.grid.major = element_line(colour = gris_grid, linewidth = 0.25),
      panel.grid.minor = element_blank(),
      axis.line        = element_line(colour = "#bdbdbd", linewidth = 0.3),
      axis.ticks       = element_line(colour = "#bdbdbd", linewidth = 0.3),
      axis.ticks.length = unit(1.5, "pt"),
      plot.title       = element_text(face = "bold", size = rel(1.05), hjust = 0,
                                      margin = margin(b = 3)),
      plot.subtitle    = element_text(colour = gris_sec, size = rel(0.92), hjust = 0,
                                      margin = margin(b = 4)),
      plot.title.position = "plot",
      legend.position  = "bottom",
      legend.title     = element_blank(),
      legend.text      = element_text(size = rel(0.92)),
      legend.key.size  = unit(8, "pt"),
      legend.margin    = margin(0, 0, 0, 0),
      legend.box.spacing = unit(2, "pt"),
      strip.text       = element_text(face = "bold", hjust = 0, size = rel(0.95),
                                      margin = margin(b = 2, t = 2)),
      plot.tag         = element_text(face = "bold", size = rel(1.1)),
      plot.margin      = margin(3, 4, 3, 3)
    )
}
theme_set(tema_informe())

# Guarda en PDF vectorial (cairo, para acentos y Open Sans). Tamaños en cm.
guardar <- function(p, nombre, ancho_cm, alto_cm) {
  ruta <- file.path(dir_figuras, paste0(nombre, ".pdf"))
  ggsave(ruta, p, width = ancho_cm, height = alto_cm, units = "cm",
         device = cairo_pdf)
  message("Figura guardada: ", ruta)
  invisible(ruta)
}

# Formato numérico español con signo menos tipográfico
num <- function(x, d = 2) sub("^-", "−", formatC(x, format = "f", digits = d,
                                                      decimal.mark = ","))
pct <- function(x, d = 1) paste0(num(100 * x, d), " %")

# Cache sencilla: evalúa expr solo si no existe el fichero
con_cache <- function(nombre, expr) {
  f <- file.path(dir_cache, paste0(nombre, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  valor <- expr
  saveRDS(valor, f)
  valor
}

# Media móvil de una función sobre ventanas de k observaciones (alineada a la derecha)
ventana_movil <- function(x, k, f) {
  vapply(seq_along(x), function(t) if (t < k) NA_real_ else f(x[(t - k + 1):t]),
         numeric(1))
}
