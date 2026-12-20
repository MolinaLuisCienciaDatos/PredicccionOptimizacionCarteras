# =============================================================================
# 02_fig_exploratorio.R — Figura 1: análisis exploratorio que motiva getPred.
#  (a) correlación contemporánea           -> matriz de covarianzas completa
#  (b) correlación con el día anterior      -> dinámica de orden 1 (VAR(1))
#  (c) autocorrelación móvil, X3 resaltado  -> modelo de regímenes para X3
#  (d) volatilidad móvil, X4 resaltado      -> varianza adaptativa (EWMA) en X4
# Las matrices usan solo el periodo de ajuste (1-258); los paneles móviles
# muestran las 378 sesiones y sombrean la validación (259-378).
# =============================================================================
source("00_comun.R")

X  <- Y[1:n_aj, ]
nX <- nrow(X)
k_mov <- 40L
umbral <- 1.96 / sqrt(nX - 1)          # banda aproximada al 95 %

matriz_larga <- function(M) {
  d <- expand.grid(fila = seq_len(nrow(M)), col = seq_len(ncol(M)))
  d$valor <- M[cbind(d$fila, d$col)]
  d$fila  <- factor(activos[d$fila], levels = rev(activos))
  d$col   <- factor(activos[d$col], levels = activos)
  d
}

escala_div <- scale_fill_gradient2(low = col_div[["neg"]], mid = col_div[["mid"]],
                                   high = col_div[["pos"]], midpoint = 0,
                                   limits = c(-1, 1), na.value = "white", guide = "none")
tema_matriz <- theme(panel.grid = element_blank(), axis.line = element_blank(),
                     axis.ticks = element_blank())

# (a) Correlación contemporánea (sin diagonal)
C0 <- cor(X); diag(C0) <- NA
pa <- ggplot(matriz_larga(C0), aes(col, fila, fill = valor)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = ifelse(is.na(valor), "", num(valor, 2))),
            size = 1.95, family = fuente, colour = gris_txt) +
  escala_div + coord_fixed() +
  labs(title = "(a) Mismo día", x = NULL, y = NULL) + tema_matriz

# (b) Correlación con la sesión anterior: fila = hoy, columna = ayer.
#     En negrita, las que superan la banda del 95 %.
d1 <- matriz_larga(cor(X[-1, ], X[-nX, ]))
d1$signif <- abs(d1$valor) > umbral
pb <- ggplot(d1, aes(col, fila, fill = valor)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = num(valor, 2), fontface = ifelse(signif, "bold", "plain"),
                colour = signif), size = 1.95, family = fuente) +
  scale_colour_manual(values = c(`TRUE` = gris_txt, `FALSE` = "#9c9c9c"), guide = "none") +
  escala_div + coord_fixed() +
  labs(title = "(b) Hoy frente a ayer", x = "Sesión anterior (t-1)", y = "Sesión t") +
  tema_matriz

# Estadísticos en ventana móvil sobre las 378 sesiones
movil <- do.call(rbind, lapply(activos, function(a) {
  x <- Y[, a]
  data.frame(dia = seq_along(x), activo = a,
             rho = ventana_movil(x, k_mov, function(z) cor(z[-1], z[-length(z)])),
             vol = ventana_movil(x, k_mov, sd))
}))
movil <- movil[!is.na(movil$rho), ]

panel_resaltado <- function(var, resaltado, titulo, ylab, etiqueta_otros,
                            y_otros, y_res, y_rect) {
  otros <- movil[movil$activo != resaltado, ]
  res   <- movil[movil$activo == resaltado, ]
  ggplot() +
    annotate("rect", xmin = n_aj + 0.5, xmax = 378, ymin = y_rect[1], ymax = y_rect[2],
             fill = "#f3f3f3") +
    geom_line(data = otros, aes(dia, .data[[var]], group = activo),
              colour = "#bdbdbd", linewidth = 0.35) +
    geom_line(data = res, aes(dia, .data[[var]]), colour = col_activo[[resaltado]],
              linewidth = 0.75) +
    annotate("text", x = 44, y = y_res, label = resaltado, hjust = 0,
             family = fuente, fontface = "bold", size = 2.5, colour = gris_txt) +
    annotate("text", x = 44, y = y_otros, label = etiqueta_otros, hjust = 0,
             family = fuente, size = 2.35, colour = gris_sec) +
    annotate("text", x = n_aj + 5, y = y_rect[2], label = "validación", hjust = 0,
             vjust = 1.3, family = fuente, size = 2.3, colour = gris_sec) +
    scale_x_continuous(breaks = c(100, 200, 300), expand = expansion(mult = 0.01)) +
    labs(title = titulo, x = "Sesión", y = ylab)
}

pc <- panel_resaltado("rho", "X3", "(c) Autocorrelación de orden 1",
                      "Correlación con t-1 (ventana 40)", "X1, X2, X4, X5",
                      y_otros = 0.93, y_res = -0.9, y_rect = c(-1, 1.02)) +
  geom_hline(yintercept = 0, colour = gris_sec, linewidth = 0.3) +
  scale_y_continuous(limits = c(-1, 1.02), expand = c(0, 0))

pd <- panel_resaltado("vol", "X4", "(d) Volatilidad diaria",
                      "Desv. típica, ventana 40 (%)", "X1, X2, X3, X5",
                      y_otros = 0.0052, y_res = 0.09, y_rect = c(0.0045, 0.11)) +
  scale_y_log10(labels = function(v) sapply(v, function(z) num(100 * z, if (z < 0.01) 1 else 0)),
                breaks = c(0.005, 0.01, 0.02, 0.05, 0.1),
                limits = c(0.0045, 0.11), expand = c(0, 0))

fig1 <- (pa | pb | pc | pd) + plot_layout(widths = c(1, 1, 1.3, 1.3))
guardar(fig1, "fig1_exploratorio", 17.4, 5.0)
