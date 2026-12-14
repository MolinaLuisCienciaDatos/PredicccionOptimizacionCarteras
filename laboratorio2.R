# =============================================================================
# laboratorio2.R — Banco de evaluación para entrega2 (NO se entrega)
#
# Uso, desde la carpeta del proyecto (la que contiene entrega/):
#   source("laboratorio2.R", chdir = TRUE)
#
# Evalúa cualquier predictor f(Y) -> list(mu_hat, Sigma_hat), donde Y son los
# rendimientos observados hasta el día anterior. Origen móvil en los días
# 139-378: mitad A = 139-258, mitad B = 259-378. Para cada día se calculan los
# pesos de los tres incisos con los optimizadores de entrega/funciones_entrega.R.
# =============================================================================

source("entrega/funciones_entrega.R")  # getPred, getAlphaMV, getAlphaLog, getAlphaU, ajustar_VAR, ...
source("entrega/eval_funcs.R")         # resumenEstrategia, getChecks, ...
.fich <- if (file.exists("entrega/stock_returns_train.csv")) "entrega/stock_returns_train.csv" else "stock_returns_train.csv"
X <- as.matrix(read.csv(.fich)[, paste0("X", 1:5)])
DIAS  <- 139:378
GAMMA <- 30   # gamma de MV y Log, fijado por el enunciado

# -----------------------------------------------------------------------------
# 1. PREDICCIONES CON ORIGEN MÓVIL
# El día t se predice con datos[1:(t-1), ]. Equivale a getPred(X_train, X_test_past),
# que concatena el entrenamiento y la parte de prueba ya observada.
# -----------------------------------------------------------------------------
banco_predecir <- function(f, dias = DIAS, datos = X) {
  pr <- lapply(dias, function(t) f(datos[1:(t - 1), , drop = FALSE]))
  list(dias  = dias,
       mu    = t(vapply(pr, function(p) as.numeric(p$mu_hat), numeric(5))),
       Sigma = simplify2array(lapply(pr, function(p) unname(as.matrix(p$Sigma_hat)))))
}

# Predictores de referencia
pred_actual    <- function(Y) getPred(Y, NULL)                                # entrega actual
pred_historica <- function(Y) list(mu_hat = colMeans(Y), Sigma_hat = cov(Y))  # plantilla

# -----------------------------------------------------------------------------
# 2. MÉTRICAS DIARIAS
# MV y Log se puntúan con la utilidad media diaria evaluada en los momentos
# condicionales VERDADEROS [enunciado, p. 3], que no observamos. Aproximación:
#   m = w'r_t                          (E[w'r_t] = w'mu_t)
#   v = (w'r_t)^2 - (w'mu_hat_t)^2     (E[(w'r_t)^2] = w'Sigma_t w + (w'mu_t)^2)
#   U_MV  ~ m - (gamma/2) v
#   U_Log ~ log(1 + m) - ((gamma - 1)/2) v / (1 + m)^2
# En U_Log, el "- 1" corrige a segundo orden el sesgo de Jensen de log(1 + w'r_t).
# Un día suelto es muy ruidoso: se comparan medias de diferencias pareadas.
# -----------------------------------------------------------------------------
OPTIMIZADORES <- list(MV = getAlphaMV, LOG = getAlphaLog, U = getAlphaU)

banco_metricas <- function(pr, opt = OPTIMIZADORES, datos = X) {
  n <- length(pr$dias); R <- datos[pr$dias, , drop = FALSE]
  W  <- lapply(opt, function(f) t(vapply(seq_len(n), function(i) f(pr$mu[i, ], pr$Sigma[, , i]), numeric(5))))
  m  <- sapply(W, function(w) rowSums(w * R))
  mh <- sapply(W, function(w) rowSums(w * pr$mu))
  v  <- m^2 - mh^2
  E  <- R - pr$mu
  nll <- vapply(seq_len(n), function(i) {
    S <- pr$Sigma[, , i]; e <- E[i, ]
    0.5 * (5 * log(2 * pi) + as.numeric(determinant(S)$modulus) + sum(e * solve(S, e)))
  }, numeric(1))
  list(dias = pr$dias, mitad = ifelse(pr$dias <= 258, "A", "B"), W = W,
       ret = m, uMV = m - GAMMA / 2 * v, uLog = log1p(m) - (GAMMA - 1) / 2 * v / (1 + m)^2,
       nll = nll, se = E^2)
}

# -----------------------------------------------------------------------------
# 3. EVALUAR CON CACHÉ (predicciones y métricas en <cache>/<nombre>.rds)
# -----------------------------------------------------------------------------
banco_evaluar <- function(nombre, f, rehacer = FALSE, cache = getOption("banco.cache", "cache_banco")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  fich <- file.path(cache, paste0(gsub("[^A-Za-z0-9_.-]", "_", nombre), ".rds"))
  if (!rehacer && file.exists(fich)) return(readRDS(fich))
  pr  <- banco_predecir(f)
  res <- list(pred = pr, met = banco_metricas(pr))
  saveRDS(res, fich)
  res
}

# -----------------------------------------------------------------------------
# 4. COMPARAR CON LA BASE (diferencias pareadas por día; d_* > 0 = mejor que la base)
#   uMV, uLog: utilidad media diaria aproximada, en % (x100), con los pesos de MV y de Log
#   rent_U:    rentabilidad acumulada del inciso U en la mitad
#   d_logU:    suma de las diferencias de log(1 + rendimiento) del inciso U
#   NLL:       NLL normal conjunta media (menor es mejor); d_NLL = base - candidato
#   p_*:       valor p del contraste t de la media de las diferencias diarias
# -----------------------------------------------------------------------------
banco_comparar <- function(evals, base = "actual") {
  b <- evals[[base]]$met
  pt <- function(d) if (all(abs(d) < 1e-15)) NA_real_ else t.test(d)$p.value
  filas <- lapply(names(evals), function(k) {
    m <- evals[[k]]$met
    do.call(rbind, lapply(c("A", "B"), function(h) {
      s <- m$mitad == h
      d_mv  <- m$uMV[s, "MV"] - b$uMV[s, "MV"]
      d_log <- m$uLog[s, "LOG"] - b$uLog[s, "LOG"]
      d_u   <- log1p(m$ret[s, "U"]) - log1p(b$ret[s, "U"])
      d_nll <- b$nll[s] - m$nll[s]
      data.frame(config = k, mitad = h,
                 uMV  = 100 * mean(m$uMV[s, "MV"]),   d_uMV  = 100 * mean(d_mv),  p_uMV  = pt(d_mv),
                 uLog = 100 * mean(m$uLog[s, "LOG"]), d_uLog = 100 * mean(d_log), p_uLog = pt(d_log),
                 rent_U = prod(1 + m$ret[s, "U"]) - 1, d_logU = sum(d_u), p_U = pt(d_u),
                 NLL = mean(m$nll[s]), d_NLL = mean(d_nll), p_NLL = pt(d_nll))
    }))
  })
  do.call(rbind, filas)
}

# Rentabilidad acumulada de cada inciso en un tramo (para cuadrar con evaluar_entrega.R)
banco_rentabilidad <- function(ev, dias = 259:378) {
  s <- ev$met$dias %in% dias
  apply(ev$met$ret[s, , drop = FALSE], 2, function(r) prod(1 + r) - 1)
}

