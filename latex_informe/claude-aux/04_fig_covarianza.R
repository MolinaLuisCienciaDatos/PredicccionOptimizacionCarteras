# =============================================================================
# 04_fig_covarianza.R — Figura 3: covarianza prevista por getPred.
#  (a) Esquema: de dónde sale cada celda de Sigma_hat.
#  (b) Residuos de X4 y su volatilidad EWMA (lambda calibrado) frente a la constante.
#  (c) Perfil de calibración: NLL gaussiana media en las filas 207-258 según
#      lambda de la varianza (lambda de las covarianzas optimizado en cada punto).
# =============================================================================
source("00_comun.R")
r <- readRDS(file.path(dir_cache, "resultados.rds"))
lam <- r$val$calibracion

# (a) Esquema de la matriz
esq <- expand.grid(i = 1:5, j = 1:5)
esq$tipo <- "corr"
esq$tipo[esq$i == 4 | esq$j == 4] <- "cov4"
esq$tipo[esq$i == 4 & esq$j == 4] <- "var4"
esq$tipo[esq$i == 3 & esq$j == 3] <- "var3"
esq$fila <- factor(activos[esq$i], levels = rev(activos))
esq$col  <- factor(activos[esq$j], levels = activos)
esq$lab  <- c(corr = "", cov4 = "λc", var4 = "λv", var3 = "R")[esq$tipo]
relleno <- c(corr = "#e8e8e8", cov4 = "#fbe3a6", var4 = col_activo[["X4"]],
             var3 = "#a6e6d6")
pa <- ggplot(esq, aes(col, fila, fill = tipo)) +
  geom_tile(colour = "white", linewidth = 0.9) +
  geom_text(aes(label = lab), family = fuente, size = 2.3, colour = gris_txt,
            fontface = "bold") +
  scale_fill_manual(values = relleno, guide = "none") +
  coord_fixed() +
  labs(title = "(a) Origen de cada celda", x = NULL, y = NULL,
       caption = "gris: correlación constante de los residuos\nλv, λc: EWMA de X4   R: mezcla de regímenes") +
  theme(panel.grid = element_blank(), axis.line = element_blank(),
        axis.ticks = element_blank(),
        plot.caption = element_text(hjust = 0, colour = gris_sec, size = rel(0.85),
                                    lineheight = 0.95, margin = margin(t = 3)),
        plot.caption.position = "plot")

# (b) Volatilidad de X4
tr <- r$trayectoria_x4
tope_y <- 0.16
pb <- ggplot(tr, aes(dia)) +
  annotate("rect", xmin = n_aj + 0.5, xmax = 378, ymin = 0, ymax = 100 * tope_y,
           fill = "#f3f3f3") +
  geom_point(aes(y = 100 * pmin(abs(e4), tope_y)), size = 0.35, colour = "#a8a8a8") +
  geom_line(aes(y = 100 * sigma_const), colour = gris_sec, linewidth = 0.45,
            linetype = "dashed") +
  geom_line(aes(y = 100 * sigma_ewma), colour = col_activo[["X4"]], linewidth = 0.85) +
  annotate("text", x = 100, y = 100 * 0.112, hjust = 0, family = fuente, size = 2.35,
           fontface = "bold", colour = gris_txt,
           label = paste0("σ EWMA (λv = ", num(lam$lambda_var_X4, 3), ")")) +
  annotate("segment", x = 98, xend = 60, y = 100 * 0.108, yend = 100 * 0.062,
           colour = gris_sec, linewidth = 0.25) +
  annotate("label", x = 175, y = 100 * 0.0315, hjust = 0, vjust = 1, family = fuente,
           size = 2.3, colour = gris_sec, label = "σ constante", fill = "white",
           linewidth = 0, label.padding = unit(1, "pt")) +
  annotate("text", x = 150, y = 100 * 0.152, hjust = 0.5, family = fuente, size = 2.25,
           colour = gris_sec, label = "puntos: |residuo| de X4") +
  annotate("text", x = n_aj + 5, y = 100 * tope_y, label = "validación", hjust = 0,
           vjust = 1.3, family = fuente, size = 2.25, colour = gris_sec) +
  scale_x_continuous(breaks = c(1, 100, 200, 300, 378), expand = expansion(mult = 0.01)) +
  scale_y_continuous(limits = c(0, 100 * tope_y), expand = c(0, 0),
                     labels = function(v) num(v, 0)) +
  labs(title = "(b) Volatilidad prevista de X4", x = "Sesión", y = "%")

# (c) Perfil de calibración
pf <- r$perfil$perfil
pf <- pf[pf$lambda_var >= 0.895, ]
eleg <- pf[which.min(pf$nll), ]
pc <- ggplot(pf, aes(lambda_var, nll)) +
  geom_hline(yintercept = r$perfil$nll_base, colour = gris_sec, linewidth = 0.4,
             linetype = "dashed") +
  annotate("text", x = 0.897, y = r$perfil$nll_base, label = "sin EWMA", vjust = 1.4,
           hjust = 0, family = fuente, size = 2.3, colour = gris_sec) +
  geom_line(colour = col_activo[["X4"]], linewidth = 0.75) +
  geom_point(data = eleg, size = 2, colour = col_activo[["X4"]], stroke = 0.8,
             shape = 21, fill = "white") +
  annotate("segment", x = 0.9765, xend = eleg$lambda_var - 0.0008, y = -15.86,
           yend = eleg$nll + 0.03, colour = gris_sec, linewidth = 0.25) +
  annotate("text", x = 0.977, y = -15.5, hjust = 1, vjust = 1,
           family = fuente, size = 2.3, colour = gris_txt, lineheight = 0.9,
           label = paste0("elegido\nλv = ", num(eleg$lambda_var, 3), "\nλc = ",
                          num(eleg$lambda_cov, 3))) +
  scale_x_continuous(labels = function(v) num(v, 2)) +
  scale_y_continuous(labels = function(v) num(v, 1)) +
  coord_cartesian(ylim = c(-16.45, -15.3)) +
  labs(title = "(c) Calibración (filas 207–258)", x = "λv de la varianza de X4",
       y = "NLL gaussiana media")

fig3 <- (pa | pb | pc) + plot_layout(widths = c(0.75, 1.7, 1.05))
guardar(fig3, "fig3_covarianza", 17.4, 5.2)
