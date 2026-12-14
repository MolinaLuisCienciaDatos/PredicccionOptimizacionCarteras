# =============================================================================
# laboratorio.R — Banco de pruebas de modelos de predicción (NO se entrega)
#
# Uso, desde la carpeta ProyectoFinal:
#   source("entrega/laboratorio.R", chdir = TRUE)
# Necesita en la misma carpeta: funciones_entrega.R y stock_returns_train.csv
#
# Idea: cada activo tiene un modelo para la MEDIA y otro para la VARIANZA, que
# se eligen en una lista de configuración (sección 4). Cada configuración se
# evalúa con origen móvil en los días 139-378, separados en dos mitades
# (A = 139-258, B = 259-378). Un cambio solo se acepta si mejora la NLL en
# las DOS mitades.
# =============================================================================

source("entrega/funciones_entrega.R")     # reutiliza ajustar_VAR, ajustar_X3_local, suavizar_varianza
datos <- read.csv("stock_returns_train.csv")
X <- as.matrix(datos[, paste0("X", 1:5)])


# -----------------------------------------------------------------------------
# 1. MODELOS PARA LA MEDIA DE UN ACTIVO
# Cada función recibe Y (pasado, n x 5), j (activo 1..5) y sus parámetros.
# Devuelve list(pred = media prevista para el día siguiente,
#               res  = vector de longitud n con los residuos; NA donde no hay)
# -----------------------------------------------------------------------------

# (a) Ecuación j de un VAR(1) con coeficientes fijos [ST, diap. 113]
#     (modelo actual de X1, X2, X4 y X5)
media_var <- function(Y, j) {
  m <- ajustar_VAR(Y, 1)
  list(pred = m$pred[j], res = c(NA, m$residuos[, j]))
}

# (b) Ecuación j del VAR(1) por mínimos cuadrados PONDERADOS: el dato de hace
#     k días pesa lambda^k. Todos los coeficientes (constante y pendientes)
#     pueden evolucionar con el tiempo [ST, diap. 36].
media_var_ponderado <- function(Y, j, lambda = 0.99) {
  n <- nrow(Y)
  Z <- cbind(1, Y[-n, ])
  y <- Y[-1, j]
  w <- lambda^((n - 2):0)
  b <- solve(crossprod(Z * w, Z), crossprod(Z * w, y))
  list(pred = sum(c(1, Y[n, ]) * b), res = c(NA, drop(y - Z %*% b)))
}

# (c) Nivel local: pendientes del VAR(1) fijas y CONSTANTE actualizada por
#     suavizado exponencial simple, nivel_t = lambda nivel_{t-1} + (1-lambda) y~_t
#     [ST, diap. 31]. Pensado para medias que cambian por tramos (X5).
media_nivel_local <- function(Y, j, lambda = 0.99, n_inicio = 20) {
  n <- nrow(Y)
  m <- ajustar_VAR(Y, 1)
  pendientes <- m$B[-1, j]
  y_aj  <- Y[-1, j] - drop(Y[-n, ] %*% pendientes)  # lo que no explican las pendientes
  nivel <- mean(y_aj[1:n_inicio])
  res   <- rep(NA_real_, length(y_aj))
  for (s in seq_along(y_aj)) {
    res[s] <- y_aj[s] - nivel                          # error a un paso
    nivel  <- lambda * nivel + (1 - lambda) * y_aj[s]  # actualizar el nivel
  }
  res[1:n_inicio] <- NA
  list(pred = nivel + sum(Y[n, ] * pendientes), res = c(NA, res))
}

# (d) AR(2) univariante con phi1 local (modelo actual de X3)
media_ar2_local <- function(Y, j, lambda = 0.93) {
  m <- ajustar_X3_local(Y[, j], lambda)
  list(pred = m$pred, res = c(NA, NA, m$residuos))
}

# (e) Media histórica (la de la plantilla): referencia mínima
media_historica <- function(Y, j) {
  list(pred = mean(Y[, j]), res = Y[, j] - mean(Y[, j]))
}


# -----------------------------------------------------------------------------
# 2. MODELOS PARA LA VARIANZA DE UN ACTIVO (sobre sus residuos e)
#    "constante" no necesita función: usa la varianza de los residuos.
# -----------------------------------------------------------------------------

# Suavizado exponencial de e^2 [ST, diap. 31]: más peso a lo reciente
var_suavizada <- function(e, lambda = 0.95) suavizar_varianza(e, lambda)

# Media de e^2 en los últimos k días (ventana móvil)
var_ventana <- function(e, k = 40) mean(tail(e, k)^2)

# GARCH(1,1) por máxima verosimilitud [ST, diap. 114]; devuelve la varianza
# prevista para el día siguiente. Parametrización con omega > 0, alpha, beta >= 0
# y alpha + beta < 1.
var_garch <- function(e) {
  nll <- function(par) {
    om <- exp(par[1]); al <- plogis(par[2]); be <- (1 - al) * plogis(par[3])
    s2 <- numeric(length(e)); s2[1] <- var(e)
    for (t in 2:length(e)) s2[t] <- om + al * e[t - 1]^2 + be * s2[t - 1]
    0.5 * sum(log(2 * pi * s2) + e^2 / s2)
  }
  o  <- optim(c(log(0.05 * var(e)), qlogis(0.1), qlogis(0.85 / 0.9)), nll, method = "BFGS")
  om <- exp(o$par[1]); al <- plogis(o$par[2]); be <- (1 - al) * plogis(o$par[3])
  s2 <- var(e)
  for (t in 2:length(e)) s2 <- om + al * e[t - 1]^2 + be * s2
  om + al * e[length(e)]^2 + be * s2
}


# -----------------------------------------------------------------------------
# 3. PREDICTOR CONFIGURABLE
# Misma estructura que getPred: media de cada activo con su modelo, y
# Sigma = D R D, con R la correlación (constante) de los residuos y D las
# desviaciones típicas de cada activo según su modelo de varianza.
# -----------------------------------------------------------------------------
prediccion_flexible <- function(X_train, X_test_past = NULL, config) {
  Y <- as.matrix(X_train)
  if (!is.null(X_test_past) && nrow(X_test_past) > 0) Y <- rbind(Y, as.matrix(X_test_past))
  n <- nrow(Y)
  mu <- numeric(5)
  E  <- matrix(NA_real_, n, 5)
  for (j in 1:5) {
    cf <- config[[j]]
    r  <- do.call(paste0("media_", cf$media), c(list(Y = Y, j = j), cf$par_media))
    mu[j]  <- r$pred
    E[, j] <- r$res
  }
  E  <- E[stats::complete.cases(E), , drop = FALSE]
  Ec <- sweep(E, 2, colMeans(E))
  S  <- crossprod(Ec) / nrow(Ec)
  R  <- cov2cor(S)
  s  <- sqrt(diag(S))
  for (j in 1:5) {
    cf <- config[[j]]
    if (cf$varianza != "constante")
      s[j] <- sqrt(do.call(paste0("var_", cf$varianza), c(list(e = E[, j]), cf$par_var)))
  }
  Sigma <- diag(s) %*% R %*% diag(s)
  Sigma <- (Sigma + t(Sigma)) / 2
  list(mu_hat = mu, Sigma_hat = Sigma)
}


# -----------------------------------------------------------------------------
# 4. CONFIGURACIONES
# config_actual reproduce getPred de funciones_entrega.R (diferencias del orden
# de 1e-5: getPred conserva una fila más de residuos al principio).
# Para probar otra cosa, usa cambiar(): por ejemplo
#   cambiar(config_actual, "X5", media = "nivel_local", par_media = list(lambda = 0.99))
#   cambiar(config_actual, "X4", varianza = "garch", par_var = list())
# Opciones de media:    "var", "var_ponderado", "nivel_local", "ar2_local", "historica"
# Opciones de varianza: "constante", "suavizada", "ventana", "garch"
# -----------------------------------------------------------------------------
modelo <- function(media = "var", par_media = list(), varianza = "constante", par_var = list())
  list(media = media, par_media = par_media, varianza = varianza, par_var = par_var)

config_actual <- list(
  X1 = modelo("var"),
  X2 = modelo("var"),
  X3 = modelo("ar2_local", list(lambda = 0.93)),
  X4 = modelo("var", varianza = "suavizada", par_var = list(lambda = 0.95)),
  X5 = modelo("var"))

cambiar <- function(config, activo, ...) {
  nuevo <- list(...)
  for (campo in names(nuevo)) config[[activo]][[campo]] <- nuevo[[campo]]
  config
}


# -----------------------------------------------------------------------------
# 5. EVALUACIÓN (marco M0)
# El día t se predice solo con X[1:(t-1), ]. Mitad A: días 139-258; B: 259-378.
# -----------------------------------------------------------------------------
evaluar_config <- function(config, dias = 139:378) {
  pr  <- lapply(dias, function(t) prediccion_flexible(X[1:(t - 1), ], NULL, config))
  mu  <- t(sapply(pr, `[[`, "mu_hat"))
  Sig <- simplify2array(lapply(pr, `[[`, "Sigma_hat"))
  E   <- X[dias, ] - mu
  sdp <- t(sapply(seq_along(dias), function(i) sqrt(diag(Sig[, , i]))))
  nll_multi <- sapply(seq_along(dias), function(i) {
    S <- Sig[, , i]; e <- E[i, ]
    0.5 * (5 * log(2 * pi) + determinant(S)$modulus + sum(e * solve(S, e)))
  })
  nll_activo <- 0.5 * (log(2 * pi * sdp^2) + E^2 / sdp^2)
  mitades <- list(A = dias <= 258, B = dias > 258)
  por_mitad <- function(sel) rbind(
    NLL       = colMeans(nll_activo[sel, ]),
    RMSE_pct  = 100 * sqrt(colMeans(E[sel, ]^2)),
    sesgo_t   = colMeans(E[sel, ]) / (apply(E[sel, ], 2, sd) / sqrt(sum(sel))),
    cobertura = colMeans(abs(E[sel, ]) <= 1.96 * sdp[sel, ]))
  list(NLL = sapply(mitades, function(sel) mean(nll_multi[sel])),
       A = por_mitad(mitades$A), B = por_mitad(mitades$B),
       mu = mu, Sigma = Sig, dias = dias)
}

# Compara varias configuraciones con la primera (la base) y aplica la regla
comparar <- function(configs, activo = NULL) {
  res <- lapply(configs, evaluar_config)
  base <- res[[1]]$NLL
  tab <- t(sapply(res, function(r) c(
    NLL_A = r$NLL[["A"]], NLL_B = r$NLL[["B"]],
    mejora_A = base[["A"]] - r$NLL[["A"]], mejora_B = base[["B"]] - r$NLL[["B"]])))
  tab <- as.data.frame(tab)
  tab$acepta <- tab$mejora_A > 0 & tab$mejora_B > 0
  if (!is.null(activo)) {
    tab[[paste0("NLL_", activo, "_A")]]   <- sapply(res, function(r) r$A["NLL", activo])
    tab[[paste0("NLL_", activo, "_B")]]   <- sapply(res, function(r) r$B["NLL", activo])
    tab[[paste0("cobert_", activo, "_B")]] <- sapply(res, function(r) r$B["cobertura", activo])
    tab[[paste0("sesgo_t_", activo, "_B")]] <- sapply(res, function(r) r$B["sesgo_t", activo])
  }
  tab$acepta[1] <- NA
  tab
}


# -----------------------------------------------------------------------------
# 6. GRÁFICOS: cómo cambia la predicción según la configuración
# -----------------------------------------------------------------------------

# Predicciones a un paso (media y desviación típica) de una configuración
predicciones_config <- function(config, dias = 259:378) {
  pr <- lapply(dias, function(t) prediccion_flexible(X[1:(t - 1), ], NULL, config))
  list(dias = dias,
       mu = t(sapply(pr, `[[`, "mu_hat")),
       sd = t(sapply(pr, function(p) sqrt(diag(p$Sigma_hat)))))
}

# Dibuja, para un activo, la media prevista (arriba) y la desviación típica
# prevista (abajo) con cada configuración. En la leyenda, la NLL del activo
# en los días dibujados (menor es mejor). En el panel de abajo, los puntos son
# el |error| de la primera configuración: dan idea de la volatilidad real.
graficar_configs <- function(configs, activo, dias = 259:378,
                             colores = c("black", "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00")) {
  j   <- match(activo, paste0("X", 1:5))
  pr  <- lapply(configs, predicciones_config, dias = dias)
  obs <- X[dias, j]
  nll <- sapply(pr, function(p)
    mean(0.5 * (log(2 * pi * p$sd[, j]^2) + (obs - p$mu[, j])^2 / p$sd[, j]^2)))
  etiquetas <- sprintf("%s (NLL %.3f)", names(configs), nll)
  col <- colores[seq_along(configs)]
  op <- par(mfrow = c(2, 1), mar = c(3.5, 4, 2.5, 1), mgp = c(2.2, 0.6, 0))
  on.exit(par(op))
  
  # Panel 1: media prevista
  plot(dias, 100 * obs, type = "o", pch = 16, cex = 0.45, col = "grey70",
       xlab = "Día", ylab = "Rendimiento (%)",
       main = paste0(activo, ": media prevista según la configuración"))
  abline(h = 0, col = "grey85")
  for (k in seq_along(pr)) lines(dias, 100 * pr[[k]]$mu[, j], col = col[k], lwd = 2)
  legend("topleft", c("observado", etiquetas), col = c("grey70", col),
         lty = 1, lwd = c(1, rep(2, length(pr))), pch = c(16, rep(NA, length(pr))),
         pt.cex = 0.6, bty = "n", cex = 0.8)
  
  # Panel 2: desviación típica prevista
  e_abs <- abs(obs - pr[[1]]$mu[, j])
  y_max <- 100 * max(e_abs, sapply(pr, function(p) max(p$sd[, j])))
  plot(dias, 100 * e_abs, pch = 16, cex = 0.45, col = "grey70", ylim = c(0, y_max),
       xlab = "Día", ylab = "Desv. típica (%)",
       main = paste0(activo, ": desviación típica prevista (puntos: |error| de la 1.ª configuración)"))
  for (k in seq_along(pr)) lines(dias, 100 * pr[[k]]$sd[, j], col = col[k], lwd = 2)
  invisible(pr)
}

# NLL normal multivariante de cada día evaluado (misma fórmula que evaluar_config)
nll_dia <- function(r) sapply(seq_along(r$dias), function(i) {
  S <- r$Sigma[, , i]; e <- X[r$dias[i], ] - r$mu[i, ]
  0.5 * (5 * log(2 * pi) + as.numeric(determinant(S)$modulus) + sum(e * solve(S, e)))
})

# Ganancia acumulada de NLL de cada configuración frente a la base (sube = gana la nueva)
ganancia_acumulada <- function(configs, base = config_actual, dias = 139:378) {
  nb <- nll_dia(evaluar_config(base, dias))
  G  <- sapply(configs, function(cf) cumsum(nb - nll_dia(evaluar_config(cf, dias))))
  matplot(dias, G, type = "l", lty = 1, lwd = 1.5, col = seq_len(ncol(G)),
          xlab = "Día", ylab = "Σ (NLL actual − NLL nuevo)",
          main = "Ganancia acumulada frente a la configuración actual (sube = gana el nuevo)")
  abline(h = 0, lty = 2); abline(v = 258.5, col = "grey60")
  legend("bottomleft", colnames(G), col = seq_len(ncol(G)), lty = 1, bty = "n", cex = 0.8)
  invisible(G)
}


# -----------------------------------------------------------------------------
# 7. SIMULACIÓN DE UNA INVERSIÓN: capital inicial rebalanceado cada día
# -----------------------------------------------------------------------------
# Mismo esquema que evaluar_entrega.R: getPred se ajusta con los días
# 1..(inicio-1) y recibe los días ya observados del periodo de inversión.
# Cada día t:  w_t = getAlpha(mu_t, Sigma_t)   (pesos decididos con el pasado)
#              W_t = W_{t-1} (1 + w_t' r_t)     (capital tras el rendimiento real)
# Al final W_T / W_0 - 1 es la rentabilidad acumulada de resumenEstrategia().
# Sin costes de transacción: se rebalancea cada día gratis.

estrategias_por_defecto <- list(
  MV              = getAlphaMV,
  Log             = getAlphaLog,
  U               = getAlphaU,
  `Pesos iguales` = function(mu, Sigma) rep(0.2, 5)
)

simular_inversion <- function(capital = 10000, inicio = 259, fin = 378,
                              estrategias = estrategias_por_defecto) {
  X_train <- X[1:(inicio - 1), ]
  dias <- inicio:fin
  pesos <- lapply(estrategias, function(f)
    matrix(NA_real_, length(dias), 5, dimnames = list(dias, colnames(X))))
  for (h in seq_along(dias)) {
    pr <- getPred(X_train, X[dias[seq_len(h - 1)], , drop = FALSE])
    for (s in names(estrategias)) pesos[[s]][h, ] <- estrategias[[s]](pr$mu_hat, pr$Sigma_hat)
  }
  r <- X[dias, ]
  riqueza <- sapply(pesos, function(w) capital * c(1, cumprod(1 + rowSums(w * r))))
  list(dias = c(inicio - 1, dias), riqueza = riqueza, pesos = pesos, capital = capital)
}

euros <- function(x) paste(format(round(x), big.mark = ".", decimal.mark = ","), "€")

colores_estrategias <- c(MV = "#257de0", Log = "#f47230", U = "#00b894", `Pesos iguales` = "#8c8c8c")
colores_activos     <- c(X1 = "#257de0", X2 = "#f47230", X3 = "#00b894", X4 = "#f2a600", X5 = "#ee7fac")

# Gráfico 1: evolución del capital de cada estrategia
graficar_capital <- function(sim) {
  R <- sim$riqueza; d <- sim$dias
  col <- colores_estrategias[colnames(R)]; col[is.na(col)] <- "black"
  lty <- ifelse(colnames(R) == "Log", 2, 1)          # MV y Log casi coinciden
  op <- par(mar = c(4, 5.5, 3, 12), mgp = c(2.4, 0.6, 0), las = 1)
  on.exit(par(op))
  plot(range(d), range(R), type = "n", xlab = "Día", ylab = "", yaxt = "n",
       main = paste("Evolución de", euros(sim$capital), "invertidos el día", d[2]))
  ticks <- pretty(range(R)); axis(2, ticks, euros(ticks), cex.axis = 0.8)
  abline(h = ticks, col = "grey92"); abline(h = sim$capital, col = "grey60", lty = 3)
  for (k in seq_len(ncol(R))) lines(d, R[, k], col = col[k], lwd = 2, lty = lty[k])
  # Etiquetas al final de cada línea (de arriba abajo, separadas si se solapan)
  y_fin <- R[nrow(R), ]; o <- order(y_fin, decreasing = TRUE); y_lab <- y_fin[o]
  sep <- 0.045 * diff(par("usr")[3:4])
  for (i in seq_along(y_lab)[-1]) y_lab[i] <- min(y_lab[i], y_lab[i - 1] - sep)
  text(par("usr")[2], y_lab, sprintf("%s: %s (%+.1f %%)", colnames(R)[o], euros(y_fin[o]),
                                     100 * (y_fin[o] / sim$capital - 1)), pos = 4, xpd = NA, cex = 0.8)
  segments(d[length(d)], y_fin[o], par("usr")[2], y_lab, col = col[o], xpd = NA)
}

# Gráfico 2: dónde está el dinero cada día con una estrategia
#   arriba: euros en cada activo al empezar el día (W_{t-1} * w_t)
#   abajo:  pesos w_t (la decisión del optimizador, sin el efecto del capital)
graficar_reparto <- function(sim, estrategia = "U") {
  w <- sim$pesos[[estrategia]]
  W_prev <- sim$riqueza[-nrow(sim$riqueza), estrategia]
  dinero <- W_prev * w
  op <- par(mfrow = c(2, 1), mar = c(3.5, 5.5, 2.5, 6), mgp = c(2.4, 0.6, 0), las = 1)
  on.exit(par(op))
  marcas <- which(as.numeric(rownames(w)) %% 20 == 0)       # una etiqueta cada 20 días
  mp <- barplot(t(dinero), col = colores_activos, border = NA, space = 0, yaxt = "n",
                axisnames = FALSE, xlab = "Día",
                main = paste0(estrategia, ": dinero en cada activo al empezar el día"))
  axis(1, mp[marcas], rownames(w)[marcas])
  ticks <- pretty(c(0, max(rowSums(dinero)))); axis(2, ticks, euros(ticks), cex.axis = 0.8)
  legend(par("usr")[2], par("usr")[4], colnames(w), fill = colores_activos, border = NA,
         bty = "n", xpd = NA, cex = 0.85)
  barplot(t(100 * w), col = colores_activos, border = NA, space = 0, ylab = "Peso (%)",
          axisnames = FALSE, xlab = "Día", main = paste0(estrategia, ": pesos de la cartera (%)"))
  axis(1, mp[marcas], rownames(w)[marcas])
}


# -----------------------------------------------------------------------------
# 8. EVALUACIÓN COMO evaluar_entrega.R, PARA VARIAS CONFIGURACIONES
# -----------------------------------------------------------------------------
# Mismo esquema y mismas funciones que evaluar_entrega.R (eval_funcs.R):
# ajuste = días 1..(inicio-1), validación = días inicio..fin. La única
# diferencia es que getPred se sustituye por prediccion_flexible(config).
source("entrega/eval_funcs.R")     # getPred_ts, getAlpha_ts, resumenEstrategia, getPredMetrics

evaluar_entrega_config <- function(config, inicio = 259, fin = 378) {
  ajuste     <- X[1:(inicio - 1), ]
  validacion <- X[inicio:fin, ]
  pred <- getPred_ts(ajuste, validacion,
                     function(Xtr, Xte) prediccion_flexible(Xtr, Xte, config))
  opt <- list(MV = getAlphaMV, LOG = getAlphaLog, RENT = getAlphaU)   # los tres incisos
  estr <- t(sapply(opt, function(f) {
    w <- getAlpha_ts(pred$mu_hat, pred$Sigma_hat, f)
    resumenEstrategia(rowSums(w * validacion))
  }))
  colnames(estr) <- sub("\\..*", "", colnames(estr))   # "rendimiento_acumulado.378" -> "rendimiento_acumulado"
  list(estrategias = estr, metricas = getPredMetrics(ajuste, validacion, pred))
}

# Imprime, para cada inciso y para cada activo, una fila por configuración.
# activo = NULL muestra los cinco activos; p. ej. activo = "X4" solo ese.
comparar_entrega <- function(configs, inicio = 259, fin = 378, activo = NULL) {
  res <- lapply(configs, evaluar_entrega_config, inicio = inicio, fin = fin)
  estr <- do.call(rbind, lapply(names(res), function(k)
    data.frame(config = k, inciso = rownames(res[[k]]$estrategias),
               res[[k]]$estrategias, row.names = NULL)))
  met <- do.call(rbind, lapply(names(res), function(k)
    data.frame(config = k, res[[k]]$metricas, row.names = NULL)))
  
  cat("\n==== Estrategias (resumenEstrategia), días", inicio, "-", fin, "====\n")
  for (inc in unique(estr$inciso)) {
    cat("\nInciso:", inc, "\n")
    print(estr[estr$inciso == inc, -2], digits = 4, row.names = FALSE)
  }
  cat("\n==== Predicción (getPredMetrics), días", inicio, "-", fin, "====\n")
  for (a in if (is.null(activo)) unique(met$activo) else activo) {
    cat("\nActivo:", a, "\n")
    print(met[met$activo == a, -2], digits = 4, row.names = FALSE)
  }
  invisible(list(estrategias = estr, metricas = met))
}