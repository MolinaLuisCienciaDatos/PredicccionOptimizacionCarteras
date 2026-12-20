# =============================================================================
# 05_fig_carteras.R — Figuras 4 y 5: optimizadores y resultados en validación.
#  Figura 4: por qué Sharpe en el inciso 3.
#            (a) plano riesgo-rentabilidad previsto de un día de validación con los
#                puntos que eligen getAlphaMV, getAlphaLog y getAlphaU;
#            (b) criterios alternativos para el inciso 3 (mismas predicciones).
#  Figura 5: (a) riqueza acumulada en validación; (b) composición media.
# =============================================================================
source("00_comun.R")
suppressPackageStartupMessages(library(ggrepel))
r <- readRDS(file.path(dir_cache, "resultados.rds"))
P <- r$val$pesos
nombres_estr <- c(MV = "MV", Log = "Log", RENT = "RENT", `Pesos iguales` = "Pesos iguales")

# ---- Figura 4 ---------------------------------------------------------------
h  <- 70L                                       # día 70 de validación = sesión 328
mu <- r$val$pred$mu_hat[h, ]
S  <- r$val$pred$Sigma_hat[, , h]
mom <- function(w) c(sd = 100 * sqrt(drop(w %*% S %*% w)), m = 100 * sum(w * mu))

set.seed(2026)
nube <- t(apply(matrix(rexp(5 * 6000), ncol = 5), 1, function(z) mom(z / sum(z))))
nube <- as.data.frame(nube)

gammas <- exp(seq(log(0.5), log(5000), length.out = 220))
frontera <- as.data.frame(t(sapply(gammas, function(g) {
  Q <- g * S + diag(1e-12 * g * max(abs(S)), 5)
  mom(limpiar_pesos(qp_simplex(Q, -mu)$x))
})))

elegidos <- data.frame(t(sapply(list(P$MV[h, ], P$Log[h, ], P$RENT[h, ], rep(0.2, 5)), mom)))
elegidos$estr <- names(nombres_estr)
activos_pt <- data.frame(t(sapply(1:5, function(j) mom(diag(5)[j, ]))), activo = activos)

x_max <- 2.3
U_mv <- sum(P$MV[h, ] * mu) - 15 * drop(P$MV[h, ] %*% S %*% P$MV[h, ])
indif <- data.frame(sd = seq(0, x_max, length.out = 100))
indif$m <- 100 * U_mv + 0.15 * indif$sd^2
sharpe <- elegidos$m[3] / elegidos$sd[3]
x4 <- activos_pt[activos_pt$activo == "X4", ]

fig4 <- ggplot() +
  geom_point(data = nube, aes(sd, m), colour = "#d9d9d9", size = 0.15) +
  geom_path(data = frontera, aes(sd, m), colour = gris_txt, linewidth = 0.5) +
  geom_abline(intercept = 0, slope = sharpe, colour = col_estr[["RENT"]], linewidth = 0.4,
              linetype = "dashed") +
  geom_line(data = indif, aes(sd, m), colour = col_estr[["MV"]], linewidth = 0.4,
            linetype = "dotted") +
  geom_point(data = activos_pt[activos_pt$activo != "X4", ], aes(sd, m, fill = activo),
             shape = 21, size = 2.3, colour = "white", stroke = 0.5) +
  geom_text(data = activos_pt[activos_pt$activo != "X4", ], aes(sd, m, label = activo),
            hjust = -0.45, family = fuente, size = 2.3, colour = gris_txt) +
  geom_point(data = elegidos[elegidos$estr != "Log", ], aes(sd, m, colour = estr),
             shape = 18, size = 3) +
  geom_point(data = elegidos[elegidos$estr == "Log", ], aes(sd, m), shape = 5, size = 2.4,
             colour = col_estr[["Log"]], stroke = 0.6) +
  # Etiquetas en zonas libres; X4 (fuera de escala) y la nube se explican en el pie
  annotate("segment", x = 1.73, xend = elegidos$sd[1] + 0.03, y = 2.17,
           yend = elegidos$m[1] + 0.05, colour = gris_sec, linewidth = 0.25) +
  annotate("text", x = 1.75, y = 2.2, hjust = 0, vjust = 0,
           label = "MV ≈ Log\n(20 % en X4)", family = fuente, size = 2.4, colour = gris_txt,
           fontface = "bold", lineheight = 0.9) +
  annotate("text", x = elegidos$sd[3] - 0.13, y = elegidos$m[3] + 0.04, hjust = 1, vjust = 1,
           label = "RENT\n(sin X4)", family = fuente, size = 2.4, colour = gris_txt,
           fontface = "bold", lineheight = 0.9) +
  annotate("text", x = elegidos$sd[4] + 0.07, y = elegidos$m[4] - 0.03, hjust = 0, vjust = 1,
           label = "pesos iguales", family = fuente, size = 2.25, colour = gris_sec) +
  annotate("text", x = 1.38, y = 2.4, hjust = 1, vjust = 0.5,
           label = "recta de máximo Sharpe", family = fuente, size = 2.25, colour = gris_sec) +
  annotate("text", x = 0.04, y = 100 * U_mv + 0.1, hjust = 0, vjust = 0,
           label = "utilidad MV\nconstante", lineheight = 0.9, family = fuente, size = 2.25, colour = gris_sec) +
  scale_fill_manual(values = col_activo, guide = "none") +
  scale_colour_manual(values = col_estr, guide = "none") +
  scale_x_continuous(labels = function(v) num(v, 1), expand = c(0, 0)) +
  scale_y_continuous(labels = function(v) num(v, 1), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, x_max), ylim = c(0, 2.8)) +
  labs(title = "(a) Decisión de la sesión 328 (día 70 de validación)",
       x = "Desviación típica prevista (%)", y = "Rendimiento medio previsto (%)")

# ---- Figura 5 ---------------------------------------------------------------
ret <- r$val$ret
riq <- rbind(1, apply(1 + ret, 2, cumprod))
riq_l <- data.frame(sesion = rep(c(n_aj, dias_val), ncol(riq)),
                    estr = rep(colnames(riq), each = nrow(riq)),
                    riqueza = as.vector(riq))
finales <- data.frame(estr = colnames(riq), riqueza = riq[nrow(riq), ],
                      rent = riq[nrow(riq), ] - 1)
etq <- data.frame(
  y = c(finales$riqueza[finales$estr == "RENT"] + 0.12,
        mean(finales$riqueza[finales$estr %in% c("MV", "Log")]) - 0.07,
        finales$riqueza[finales$estr == "Pesos iguales"]),
  lab = c(paste0("RENT  +", num(100 * finales$rent[3], 0), " %"),
          paste0("MV +", num(100 * finales$rent[1], 0), " %\nLog +",
                 num(100 * finales$rent[2], 0), " %"),
          paste0("Pesos iguales\n", num(100 * finales$rent[4], 0), " %")))
p5a <- ggplot(riq_l, aes(sesion, riqueza, colour = estr, linetype = estr)) +
  geom_hline(yintercept = 1, colour = "#bdbdbd", linewidth = 0.3) +
  geom_line(linewidth = 0.6) +
  geom_text(data = etq, aes(x = 381, y = y, label = lab), inherit.aes = FALSE, hjust = 0,
            family = fuente, size = 2.3, colour = gris_txt, lineheight = 0.9) +
  scale_colour_manual(values = col_estr, guide = "none") +
  scale_linetype_manual(values = c(MV = "solid", Log = "22", RENT = "solid",
                                   `Pesos iguales` = "dashed"), guide = "none") +
  scale_x_continuous(breaks = c(258, 300, 340, 378), expand = c(0, 0)) +
  scale_y_continuous(labels = function(v) num(v, 1), breaks = seq(0.5, 2.5, 0.5)) +
  coord_cartesian(xlim = c(258, 378), clip = "off") +
  labs(title = "(a) Riqueza de 1 unidad invertida", x = "Sesión", y = NULL) +
  theme(plot.margin = margin(3, 52, 3, 3))

# (b) Composición media de cada cartera
comp <- do.call(rbind, lapply(names(P), function(k)
  data.frame(estr = k, activo = activos, peso = colMeans(P[[k]]))))
comp$estr <- factor(comp$estr, levels = rev(names(P)))
comp$activo <- factor(comp$activo, levels = rev(activos))
p5b <- ggplot(comp, aes(peso, estr, fill = activo)) +
  geom_col(width = 0.66, colour = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(peso >= 0.09, num(100 * peso, 0), "")),
            position = position_stack(vjust = 0.5), family = fuente, size = 2.25,
            colour = gris_txt) +
  scale_fill_manual(values = col_activo, breaks = activos) +
  scale_x_continuous(labels = function(v) num(100 * v, 0), expand = c(0, 0)) +
  labs(title = "(b) Peso medio por activo (%)", x = NULL, y = NULL) +
  guides(fill = guide_legend(nrow = 1, keywidth = unit(7, "pt"))) +
  theme(panel.grid.major.y = element_blank(), legend.position = "bottom")

# Figura 4 (b): criterios para el inciso 3: rentabilidad acumulada (métrica del inciso) y caída máxima
cr <- r$crit_val
cr$tipo <- ifelse(cr$criterio == "Sharpe, tope 95 %", "elegido",
                  ifelse(grepl("Sharpe", cr$criterio), "sharpe", "otro"))
cr$criterio[cr$criterio == "MV γ = 30"] <- "MV γ = 30 (inciso 1)"
cr$criterio <- factor(cr$criterio, levels = cr$criterio[order(cr$rent)])
x_caida <- 205
p4b <- ggplot(cr, aes(100 * rent, criterio)) +
  geom_segment(aes(x = 0, xend = 100 * rent, yend = criterio), colour = "#d9d9d9",
               linewidth = 0.5) +
  geom_point(aes(colour = tipo), size = 2.15) +
  geom_text(aes(label = num(100 * rent, 0), fontface = ifelse(tipo == "elegido", "bold", "plain")),
            hjust = -0.35, family = fuente, size = 2.25, colour = gris_txt) +
  geom_text(aes(x = x_caida, label = num(100 * caida, 1),
                fontface = ifelse(tipo == "elegido", "bold", "plain")),
            hjust = 1, family = fuente, size = 2.25, colour = gris_sec) +
  annotate("text", x = x_caida, y = nrow(cr) + 0.75, label = "caída máx. (%)", hjust = 1,
           family = fuente, size = 2.15, colour = gris_sec) +
  scale_colour_manual(values = c(elegido = col_estr[["RENT"]], sharpe = "#f4a3a3",
                                 otro = gris_sec), guide = "none") +
  scale_x_continuous(breaks = c(0, 50, 100, 150), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, x_caida + 2), ylim = c(0.6, nrow(cr) + 0.9), clip = "off") +
  labs(title = "(b) Criterios posibles para RENT en validación",
       x = "Rentabilidad acumulada (%)", y = NULL) +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_text(face = ifelse(levels(cr$criterio) == "Sharpe, tope 95 %",
                                                 "bold", "plain")))

fig4 <- (fig4 | p4b) + plot_layout(widths = c(1.15, 1))
guardar(fig4, "fig4_criterio_rent", 17.4, 6.0)

fig5 <- (p5a | p5b) + plot_layout(widths = c(1.15, 1))
guardar(fig5, "fig5_resultados", 17.4, 4.2)
