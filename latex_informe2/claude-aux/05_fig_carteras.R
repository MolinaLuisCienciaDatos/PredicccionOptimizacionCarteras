# =============================================================================
# 05_fig_carteras.R — Figuras 4 y 5: optimizadores y resultados en validación
# (entrega6).
#  Figura 4: inciso 3 como control de riesgo.
#            (a) plano riesgo-rentabilidad previsto de un día de validación con los
#                puntos que eligen getAlphaMV, getAlphaLog y getAlphaU;
#            (b) criterios alternativos para el inciso 3 (mismas predicciones).
#  Figura 5: (a) riqueza acumulada en validación; (b) composición media.
# =============================================================================
source("00_comun.R")
r <- readRDS(file.path(dir_cache, "resultados.rds"))
P <- r$val$pesos
nombres_estr <- c(MV = "MV", Log = "Log", RENT = "RENT", `Pesos iguales` = "Pesos iguales")

# ---- Figura 4 (a) -----------------------------------------------------------
h  <- 108L                                      # día 108 de validación = sesión 366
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
x4 <- activos_pt[activos_pt$activo == "X4", ]

x_max <- 2.0
# Curvas de utilidad constante que pasan por cada óptimo:
#  MV (gamma = 30): m = U + 15 v;  RENT, Log con gamma = 50 (1 + m ~ 1): m ~ U + 25 v
curva <- function(w, g) {
  U <- sum(w * mu) - g / 2 * drop(w %*% S %*% w)
  d <- data.frame(sd = seq(0, x_max, length.out = 120))
  d$m <- 100 * U + (g / 2) / 100 * d$sd^2
  d
}
c_mv <- curva(P$MV[h, ], 30)
c_u  <- curva(P$RENT[h, ], 50)
pct_w <- function(w, j) num(100 * w[j], 0)

p4a <- ggplot() +
  geom_point(data = nube, aes(sd, m), colour = "#d9d9d9", size = 0.15) +
  geom_path(data = frontera, aes(sd, m), colour = gris_txt, linewidth = 0.5) +
  geom_line(data = c_mv, aes(sd, m), colour = col_estr[["MV"]], linewidth = 0.45,
            linetype = "dotted") +
  geom_line(data = c_u, aes(sd, m), colour = col_estr[["RENT"]], linewidth = 0.45,
            linetype = "dashed") +
  geom_point(data = activos_pt[activos_pt$activo != "X4", ], aes(sd, m, fill = activo),
             shape = 21, size = 2.3, colour = "white", stroke = 0.5) +
  geom_text(data = activos_pt[activos_pt$activo != "X4", ], aes(sd, m, label = activo),
            hjust = -0.45, vjust = 1.1, family = fuente, size = 2.3, colour = gris_txt) +
  geom_point(data = elegidos[elegidos$estr != "Log", ], aes(sd, m, colour = estr),
             shape = 18, size = 3) +
  geom_point(data = elegidos[elegidos$estr == "Log", ], aes(sd, m), shape = 5, size = 2.4,
             colour = col_estr[["Log"]], stroke = 0.6) +
  annotate("segment", x = 1.1, xend = elegidos$sd[1] + 0.02, y = 2.0,
           yend = elegidos$m[1] + 0.03, colour = gris_sec, linewidth = 0.25) +
  annotate("text", x = 1.1, y = 2.0, hjust = 0, vjust = 0,
           label = paste0("MV ≈ Log (γ = 30)\n", pct_w(P$MV[h, ], 3), " % en X3"),
           family = fuente, size = 2.4, colour = gris_txt, fontface = "bold", lineheight = 0.9) +
  annotate("segment", x = 0.45, xend = elegidos$sd[3] - 0.02, y = 1.55,
           yend = elegidos$m[3] + 0.02, colour = gris_sec, linewidth = 0.25) +
  annotate("text", x = 0.05, y = 1.55, hjust = 0, vjust = 0,
           label = paste0("RENT (γ = 50)\n", pct_w(P$RENT[h, ], 3), " % X3, ",
                          pct_w(P$RENT[h, ], 2), " % X2"),
           family = fuente, size = 2.4, colour = gris_txt, fontface = "bold", lineheight = 0.9) +
  annotate("text", x = elegidos$sd[4] - 0.05, y = elegidos$m[4] - 0.05, hjust = 1, vjust = 1,
           label = "pesos iguales", family = fuente, size = 2.25, colour = gris_sec) +
  annotate("text", x = 1.97, y = 0.02, hjust = 1, vjust = 0,
           label = "utilidad constante: punteada MV,\ndiscontinua RENT",
           lineheight = 0.9, family = fuente, size = 2.2, colour = gris_sec) +
  scale_fill_manual(values = col_activo, guide = "none") +
  scale_colour_manual(values = col_estr, guide = "none") +
  scale_x_continuous(labels = function(v) num(v, 1), expand = c(0, 0)) +
  scale_y_continuous(labels = function(v) num(v, 1), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, x_max), ylim = c(0, 2.4)) +
  labs(title = "(a) Decisión de la sesión 366 (día 108 de validación)",
       x = "Desviación típica prevista (%)", y = "Rendimiento medio previsto (%)")

# ---- Figura 4 (b): criterios para el inciso 3 -------------------------------
# Rentabilidad acumulada (métrica del inciso), volatilidad diaria y caída máxima
cr <- r$crit_val
cr$tipo <- ifelse(grepl("entregado", cr$criterio), "elegido", "otro")
cr$criterio[cr$criterio == "Log γ = 30"] <- "Log γ = 30 (≈ incisos 1 y 2)"
cr$criterio <- factor(cr$criterio, levels = cr$criterio[order(cr$rent)])
x_vol <- 185; x_caida <- 215
p4b <- ggplot(cr, aes(100 * rent, criterio)) +
  geom_segment(aes(x = 0, xend = 100 * rent, yend = criterio), colour = "#d9d9d9",
               linewidth = 0.5) +
  geom_point(aes(colour = tipo), size = 2.15) +
  geom_text(aes(label = num(100 * rent, 0), fontface = ifelse(tipo == "elegido", "bold", "plain")),
            hjust = -0.35, family = fuente, size = 2.25, colour = gris_txt) +
  geom_text(aes(x = x_vol, label = num(100 * vol, 2),
                fontface = ifelse(tipo == "elegido", "bold", "plain")),
            hjust = 1, family = fuente, size = 2.25, colour = gris_sec) +
  geom_text(aes(x = x_caida, label = num(100 * caida, 1),
                fontface = ifelse(tipo == "elegido", "bold", "plain")),
            hjust = 1, family = fuente, size = 2.25, colour = gris_sec) +
  annotate("text", x = c(x_vol, x_caida), y = nrow(cr) + 0.75,
           label = c("volat.", "caída"), hjust = 1, family = fuente, size = 2.15,
           colour = gris_sec) +
  scale_colour_manual(values = c(elegido = col_estr[["RENT"]], otro = gris_sec), guide = "none") +
  scale_x_continuous(breaks = c(0, 50, 100, 150), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, x_caida + 2), ylim = c(0.6, nrow(cr) + 0.9), clip = "off") +
  labs(title = "(b) Criterios posibles para RENT en validación",
       x = "Rentabilidad acumulada (%)", y = NULL) +
  theme(panel.grid.major.y = element_blank())

fig4 <- (p4a | p4b) + plot_layout(widths = c(1.1, 1))
guardar(fig4, "fig4_criterio_rent", 17.4, 6.0)

# ---- Figura 5 ---------------------------------------------------------------
ret <- r$val$ret
riq <- rbind(1, apply(1 + ret, 2, cumprod))
riq_l <- data.frame(sesion = rep(c(n_aj, dias_val), ncol(riq)),
                    estr = rep(colnames(riq), each = nrow(riq)),
                    riqueza = as.vector(riq))
finales <- data.frame(estr = colnames(riq), riqueza = riq[nrow(riq), ],
                      rent = riq[nrow(riq), ] - 1)
# Las tres carteras optimizadas acaban casi en el mismo punto: una sola etiqueta
etq <- data.frame(
  y = c(mean(finales$riqueza[finales$estr %in% c("MV", "Log", "RENT")]),
        finales$riqueza[finales$estr == "Pesos iguales"]),
  lab = c(paste0("MV +", num(100 * finales$rent[1], 0), " %\nLog +",
                 num(100 * finales$rent[2], 0), " %\nRENT +",
                 num(100 * finales$rent[3], 0), " %"),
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

fig5 <- (p5a | p5b) + plot_layout(widths = c(1.15, 1))
guardar(fig5, "fig5_resultados", 17.4, 4.2)
