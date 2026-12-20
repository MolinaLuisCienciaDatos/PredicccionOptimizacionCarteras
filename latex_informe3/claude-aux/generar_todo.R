# =============================================================================
# generar_todo.R — Regenera los cálculos, las figuras y las tablas del informe.
#
#   cd latex_informe3/claude-aux && Rscript generar_todo.R
#
# Los cálculos costosos se guardan en cache/. Para recalcular desde cero, borrar
# esa carpeta (tarda alrededor de un minuto). Después, compilar el informe:
#   cd latex_informe3 && latexmk -pdf -outdir=build main.tex
# =============================================================================
scripts <- c("00_comprobacion_entrega6.R", # entrega2 frente a entrega6
             "01_calculos.R",            # evaluación de entrega7 y comparaciones
             "02_fig_exploratorio.R",    # Figura 1
             "03_fig_x3.R",              # Figura 2
             "04_fig_covarianza.R",      # Figura 3
             "05_fig_carteras.R",        # Figuras 4 y 5
             "06_cifras.R")              # cifras del texto y Tablas 1 y 2
for (s in scripts) {
  message("== ", s)
  status <- system2("Rscript", s)
  if (status != 0) stop("Falló ", s)
}
