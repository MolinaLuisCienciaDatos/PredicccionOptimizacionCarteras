# =============================================================================
# 03_fig_x3.R — Figura 2: modelo de dos regímenes para la media de X3.
#  (a) X3 con los regímenes estimados (ajuste con las 378 sesiones, como hará
#      getPred en la prueba oficial) y el cambio que anticipa la duración media.
#  (b) Probabilidad de cambiar de régimen mañana: Markov (constante) frente a
#      la corrección por duración que usa x3_markov().
#  (c) RMSE de la media prevista de X3 en validación (259-378) con alternativas.
# =============================================================================
source("00_comun.R")
r <- readRDS(file.path(dir_cache, "resultados.rds"))

aj  <- r$x3_total
fit <- aj$fit
phi <- fit$B[4, ]                              # coeficiente de X3_{t-1} por régimen
k_alt <- which.min(phi)                        # régimen alternante (phi < 0)
dias_reg <- aj$dia                             # sesiones 2..378
reg <- aj$reg
inicio_dias <- dias_reg[aj$ini]                # primer día de cada régimen nuevo
Dm <- mean(aj$dur); Ds <- max(sd(aj$dur), 3)
siguiente <- tail(inicio_dias, 1) + round(Dm)

# Bloques de régimen
cortes <- c(1, inicio_dias, 379)
bloques <- data.frame(ini = head(cortes, -1), fin = tail(cortes, -1) - 1)
bloques$k <- reg[pmax(bloques$ini - 1, 1)]
bloques$alt <- bloques$k == k_alt
bloques$etiqueta <- ifelse(bloques$alt, paste0("φ = ", num(phi[k_alt], 2)),
                           paste0("φ = +", num(phi[-k_alt], 2)))

serie <- data.frame(dia = seq_len(nrow(Y)), x = 100 * Y[, 3])
ylim_a <- c(-3.6, 3.9)
pa <- ggplot() +
  geom_rect(data = subset(bloques, alt), aes(xmin = ini - 0.5, xmax = fin + 0.5),
            ymin = -Inf, ymax = Inf, fill = "#ececec") +
  geom_hline(yintercept = 0, colour = "#bdbdbd", linewidth = 0.3) +
  geom_line(data = serie, aes(dia, x), colour = col_activo[["X3"]], linewidth = 0.35) +
  geom_text(data = bloques, aes(x = (ini + fin) / 2, label = etiqueta), y = ylim_a[2],
            vjust = 1, family = fuente, size = 2.3, colour = gris_txt) +
  geom_vline(xintercept = n_aj + 0.5, colour = gris_sec, linewidth = 0.35) +
  annotate("text", x = n_aj - 2, y = ylim_a[1], label = "fin del ajuste", hjust = 1,
           vjust = 0, family = fuente, size = 2.3, colour = gris_sec) +
  annotate("segment", x = 378.5, xend = siguiente, y = 2.6, yend = 2.6,
           colour = gris_sec, linewidth = 0.3, linetype = "dotted",
           arrow = arrow(length = unit(3, "pt"), type = "closed")) +
  annotate("text", x = (378.5 + siguiente) / 2, y = 2.25, vjust = 1,
           label = paste0("próximo cambio\nesperado ≈ ", siguiente), family = fuente,
           size = 2.25, colour = gris_sec, lineheight = 0.9) +
  scale_x_continuous(breaks = c(1, 86, 168, 251, 334), limits = c(1, siguiente + 4),
                     expand = expansion(mult = 0.005)) +
  scale_y_continuous(limits = ylim_a, labels = function(v) num(v, 0)) +
  labs(title = "(a) Rendimiento diario de X3 y regímenes estimados (sombreado: régimen alternante)",
       x = "Sesión (las marcas señalan el inicio de cada régimen)", y = "Rendimiento (%)")

# (b) Probabilidad de cambio de régimen al día siguiente según su edad d
sup <- function(k) pnorm((k - 0.5 - Dm) / Ds, lower.tail = FALSE)
d <- 1:110
h_dur <- pmin(0.8, (sup(d) - sup(d + 1)) / pmax(sup(d), 1e-12))
h_dur[d > Dm + 3 * Ds] <- NA                     # el código vuelve a Markov
riesgo <- rbind(
  data.frame(d = d, h = h_dur, modelo = "duracion"),
  data.frame(d = d, h = 1 - fit$P[k_alt, k_alt], modelo = "markov_alt"),
  data.frame(d = d, h = 1 - fit$P[-k_alt, -k_alt], modelo = "markov_per"))
riesgo$h <- pmax(riesgo$h, 1e-4)
# Edad del régimen al final del entrenamiento (cuenta el primer día, como x3_markov)
edad_final <- 378 - tail(inicio_dias, 1) + 1
pb <- ggplot(riesgo, aes(d, h, colour = modelo, linetype = modelo)) +
  geom_vline(xintercept = aj$dur, colour = "#d9d9d9", linewidth = 0.6) +
  geom_line(linewidth = 0.6, na.rm = TRUE) +
  annotate("text", x = 87, y = 1.2e-3, hjust = 0, label = "duraciones\nobservadas\n(82, 83, 83)",
           family = fuente, size = 2.25, colour = gris_sec, lineheight = 0.9) +
  annotate("text", x = 3, y = 0.026, hjust = 0, vjust = 0,
           label = paste0("Markov: ", num(100 * (1 - fit$P[-k_alt, -k_alt]), 1), "–",
                          num(100 * (1 - fit$P[k_alt, k_alt]), 1), " % constante"),
           family = fuente, size = 2.3, colour = gris_sec) +
  annotate("text", x = 69, y = 0.25, hjust = 1, label = "con duración\n(entregado)",
           family = fuente, size = 2.3, fontface = "bold", colour = gris_txt, lineheight = 0.9) +
  annotate("point", x = edad_final, y = 1e-4, shape = 17, size = 1.6, colour = gris_txt) +
  annotate("text", x = edad_final, y = 1.7e-4, label = paste0("edad al final del\nentrenamiento (", edad_final, ")"),
           family = fuente, size = 2.25, colour = gris_txt, vjust = 0, lineheight = 0.9) +
  scale_colour_manual(values = c(duracion = col_activo[["X3"]], markov_alt = gris_sec,
                                 markov_per = gris_sec), guide = "none") +
  scale_linetype_manual(values = c(duracion = "solid", markov_alt = "dashed",
                                   markov_per = "dotted"), guide = "none") +
  scale_y_log10(breaks = c(1e-4, 1e-3, 1e-2, 0.1, 0.8),
                labels = c("<0,01 %", "0,1 %", "1 %", "10 %", "80 %"),
                limits = c(1e-4, 1.2)) +
  scale_x_continuous(breaks = seq(0, 100, 20), limits = c(1, 112)) +
  labs(title = "(b) Probabilidad de cambiar de régimen mañana",
       x = "Sesiones que lleva el régimen actual", y = NULL)

# (c) RMSE de X3 en validación
rm3 <- data.frame(modelo = colnames(r$rmse_x3), rmse = 100 * r$rmse_x3["validacion", ])
rm3$modelo <- factor(rm3$modelo, levels = rev(colnames(r$rmse_x3)))
rm3$entregado <- rm3$modelo == "Markov + duración"
pc <- ggplot(rm3, aes(rmse, modelo, fill = entregado)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = num(rmse, 2)), hjust = -0.15, family = fuente, size = 2.35,
            colour = gris_txt) +
  scale_fill_manual(values = c(`TRUE` = col_activo[["X3"]], `FALSE` = "#bdbdbd"), guide = "none") +
  scale_x_continuous(limits = c(0, 1.62), expand = c(0, 0), breaks = c(0, 0.5, 1, 1.5),
                     labels = function(v) num(v, 1)) +
  labs(title = "(c) Error de la media prevista de X3", x = "RMSE en validación (%)", y = NULL) +
  theme(panel.grid.major.y = element_blank())

fig2 <- pa / (pb | pc) + plot_layout(heights = c(1, 1.15))
guardar(fig2, "fig2_x3_regimenes", 17.4, 7.6)
