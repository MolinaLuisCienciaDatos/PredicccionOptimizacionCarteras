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


# -----------------------------------------------------------------------------
# 5. DIAGNÓSTICO DE ESTRUCTURA (fuera del temario)
# -----------------------------------------------------------------------------
# Regresores del VAR(1): Z_t = (1, Y_{t-1}) y respuesta Y_t, t = 2..n
var1_xy <- function(Y) list(Z = cbind(1, Y[-nrow(Y), , drop = FALSE]), Yt = Y[-1, , drop = FALSE])

# 5.1 Orden del VAR: AIC y BIC multivariantes con la misma muestra para todos los órdenes
var_orden <- function(Y, pmax = 4) {
  n <- nrow(Y); k <- ncol(Y); m <- n - pmax
  t(sapply(1:pmax, function(p) {
    Z  <- cbind(1, do.call(cbind, lapply(1:p, function(l) Y[(pmax + 1 - l):(n - l), , drop = FALSE])))
    Yt <- Y[(pmax + 1):n, ]
    E  <- Yt - Z %*% solve(crossprod(Z), crossprod(Z, Yt))
    ll <- -m / 2 * (as.numeric(determinant(crossprod(E) / m)$modulus) + k * (1 + log(2 * pi)))
    npar <- k * ncol(Z) + k * (k + 1) / 2
    c(p = p, AIC = -2 * ll + 2 * npar, BIC = -2 * ll + log(m) * npar)
  }))
}

# Contraste F, ecuación a ecuación, de añadir el retardo 2 de los cinco activos al VAR(1)
var_F_retardo2 <- function(Y) {
  n <- nrow(Y); q <- ncol(Y)
  Z1 <- cbind(1, Y[2:(n - 1), ]); Z2 <- cbind(Z1, Y[1:(n - 2), ]); Yt <- Y[3:n, ]
  sapply(seq_len(q), function(j) {
    r1 <- sum(lm.fit(Z1, Yt[, j])$residuals^2); r2 <- sum(lm.fit(Z2, Yt[, j])$residuals^2)
    df2 <- nrow(Yt) - ncol(Z2); Fst <- ((r1 - r2) / q) / (r2 / df2)
    c(F = Fst, p = pf(Fst, q, df2, lower.tail = FALSE))
  })
}

# 5.2 No linealidad por umbral (TAR): la ecuación j tiene coeficientes distintos según
# z_{t-1} <= c o z_{t-1} > c, con z el retardo de cada uno de los cinco activos.
# Estadístico sup-F sobre c (cuantiles 15 %-85 %) y sobre z; valor p por bootstrap
# paramétrico bajo el VAR(1) lineal (regresores fijos), que tiene en cuenta la búsqueda.
tar_supF <- function(y, Z, zs, q = seq(0.15, 0.85, by = 0.025)) {
  r0 <- sum(lm.fit(Z, y)$residuals^2); n <- length(y); p <- ncol(Z)
  max(sapply(seq_len(ncol(zs)), function(i) {
    z <- zs[, i]
    max(sapply(quantile(z, q), function(cc) {
      I <- z <= cc; r1 <- sum(lm.fit(cbind(Z * I, Z * !I), y)$residuals^2)
      ((r0 - r1) / p) / (r1 / (n - 2 * p))
    }))
  }))
}
tar_test <- function(Y, j, B = 199, semilla = 1) {
  xy <- var1_xy(Y); Z <- xy$Z; y <- xy$Yt[, j]; zs <- Z[, -1, drop = FALSE]
  obs <- tar_supF(y, Z, zs)
  fit <- lm.fit(Z, y); s <- sqrt(sum(fit$residuals^2) / (length(y) - ncol(Z)))
  set.seed(semilla)
  boot <- replicate(B, tar_supF(drop(Z %*% fit$coefficients) + s * rnorm(length(y)), Z, zs))
  c(supF = obs, p = (1 + sum(boot >= obs)) / (B + 1))
}

# 5.3 Regresión con cambio de régimen de Markov (Hamilton 1989), K regímenes, por EM:
#   y_t = Z_t' b_{s_t} + sigma_{s_t} e_t,  e_t ~ N(0, 1),  s_t cadena de Markov con matriz P.
# E-step: filtro de Hamilton + suavizador de Kim. M-step: mínimos cuadrados ponderados
# por régimen y frecuencias de transición esperadas. Varios arranques; se guarda el de
# mayor verosimilitud. sigma_k >= 0.1 * sd(MCO) evita regímenes degenerados.
ms_em <- function(y, Z, K = 2, max_iter = 300, tol = 1e-8, arranques = NULL, semilla = 1) {
  n <- length(y); p <- ncol(Z)
  fit0 <- lm.fit(Z, y); s0 <- sqrt(mean(fit0$residuals^2))
  if (is.null(arranques)) {
    if (exists(".Random.seed", envir = globalenv())) { .rs <- get(".Random.seed", envir = globalenv())
      on.exit(assign(".Random.seed", .rs, envir = globalenv()), add = TRUE) }
    set.seed(semilla)   # semilla local de los arranques; el generador global se restaura al salir
    g_t <- cbind(seq_len(n) <= n / 2, seq_len(n) > n / 2)             # por tiempo
    g_r <- cbind(abs(fit0$residuals) <= median(abs(fit0$residuals)),  # por tamaño del residuo
                 abs(fit0$residuals) >  median(abs(fit0$residuals)))
    arranques <- list(g_t, g_r, matrix(runif(n * K), n, K), matrix(runif(n * K), n, K))
    if (K != 2) arranques <- arranques[3:4]
  }
  ajusta <- function(G) {
    G <- G / rowSums(G); P <- matrix(0.1 / (K - 1), K, K); diag(P) <- 0.9; ll_old <- -Inf
    for (it in seq_len(max_iter)) {
      B   <- sapply(1:K, function(k) { w <- G[, k] + 1e-10
                      solve(crossprod(Z * w, Z) + diag(1e-12, p), crossprod(Z * w, y)) })
      M   <- Z %*% B
      sig <- pmax(sqrt(colSums(G * (y - M)^2) / colSums(G)), 0.1 * s0)
      pi0 <- G[1, ]
      f <- sapply(1:K, function(k) dnorm(y, M[, k], sig[k]))
      filt <- pred <- matrix(0, n, K); ll <- 0; pr <- pi0
      for (t in seq_len(n)) {
        pred[t, ] <- pr; a <- pr * f[t, ]; s <- sum(a)
        ll <- ll + log(s); filt[t, ] <- a / s; pr <- drop(filt[t, ] %*% P)
      }
      G <- filt; Xi <- matrix(0, K, K)
      for (t in (n - 1):1) {
        J <- (filt[t, ] %o% (G[t + 1, ] / pred[t + 1, ])) * P
        G[t, ] <- rowSums(J); Xi <- Xi + J
      }
      P <- Xi / rowSums(Xi)
      if (abs(ll - ll_old) < tol * (1 + abs(ll))) break
      ll_old <- ll
    }
    list(ll = ll, B = B, sig = sig, P = P, G = G, filt = filt, iter = it)
  }
  fits <- lapply(arranques, ajusta)
  mejor <- fits[[which.max(sapply(fits, `[[`, "ll"))]]
  o <- order(mejor$sig)                         # régimen 1 = el de menor sigma
  mejor$B <- mejor$B[, o, drop = FALSE]; mejor$sig <- mejor$sig[o]; mejor$P <- mejor$P[o, o]
  mejor$G <- mejor$G[, o, drop = FALSE]; mejor$filt <- mejor$filt[, o, drop = FALSE]
  mejor$ll_lineal <- -n / 2 * (log(2 * pi * s0^2) + 1)
  mejor$LR <- 2 * (mejor$ll - mejor$ll_lineal)
  mejor
}

# Contraste de 2 regímenes frente a 1 en la ecuación j del VAR(1): la razón de
# verosimilitudes no tiene ley chi-cuadrado (parámetros no identificados bajo H0);
# valor p por bootstrap paramétrico bajo el VAR(1) lineal.
ms_test <- function(Y, j, B = 99, semilla = 1) {
  xy <- var1_xy(Y); Z <- xy$Z; y <- xy$Yt[, j]
  obs <- ms_em(y, Z)
  fit <- lm.fit(Z, y); s <- sqrt(mean(fit$residuals^2))
  set.seed(semilla)
  boot <- replicate(B, ms_em(drop(Z %*% fit$coefficients) + s * rnorm(length(y)), Z)$LR)
  list(ajuste = obs, LR = obs$LR, p = (1 + sum(boot >= obs$LR)) / (B + 1), boot = boot)
}

# 5.4 Igualdad de matrices de correlación entre dos tramos (Jennrich 1970), chi-cuadrado
# con k(k-1)/2 grados de libertad. Se aplica a los residuos del VAR(1).
jennrich <- function(E1, E2) {
  R1 <- cor(E1); R2 <- cor(E2); n1 <- nrow(E1); n2 <- nrow(E2); k <- ncol(E1)
  Rb <- (n1 * R1 + n2 * R2) / (n1 + n2); cc <- n1 * n2 / (n1 + n2)
  Ri <- solve(Rb); Zm <- sqrt(cc) * Ri %*% (R1 - R2)
  S  <- diag(k) + Rb * Ri
  chi <- 0.5 * sum(diag(Zm %*% Zm)) - drop(t(diag(Zm)) %*% solve(S, diag(Zm)))
  c(chi2 = chi, gl = k * (k - 1) / 2, p = pchisq(chi, k * (k - 1) / 2, lower.tail = FALSE))
}

# 5.3b Versión general: solo cambian de régimen las columnas de Z marcadas en `cambia`
# (las demás son comunes) y la varianza si var_cambia = TRUE. M-step: mínimos cuadrados
# ponderados sobre los datos apilados por régimen (pesos G_tk / sigma_k^2).
ms_em <- function(y, Z, K = 2, cambia = rep(TRUE, ncol(Z)), var_cambia = TRUE,
                  max_iter = 300, tol = 1e-8, arranques = NULL, semilla = 1, suelo = 0.1) {
  n <- length(y); p <- ncol(Z); Zc <- Z[, !cambia, drop = FALSE]; Zs <- Z[, cambia, drop = FALSE]
  pc <- ncol(Zc); ps <- ncol(Zs)
  fit0 <- lm.fit(Z, y); s0 <- sqrt(mean(fit0$residuals^2))
  if (is.null(arranques)) {
    if (exists(".Random.seed", envir = globalenv())) { .rs <- get(".Random.seed", envir = globalenv())
      on.exit(assign(".Random.seed", .rs, envir = globalenv()), add = TRUE) }
    set.seed(semilla)   # semilla local de los arranques; el generador global se restaura al salir
    arranques <- list(cbind(seq_len(n) <= n / 2, seq_len(n) > n / 2),
                      cbind(abs(fit0$residuals) <= median(abs(fit0$residuals)),
                            abs(fit0$residuals) >  median(abs(fit0$residuals))),
                      matrix(runif(n * K), n, K))
    if (K != 2) arranques <- arranques[3]
  }
  D <- do.call(rbind, lapply(1:K, function(k) {           # diseño apilado
    S <- matrix(0, n, ps * K); if (ps > 0) S[, (k - 1) * ps + 1:ps] <- Zs; cbind(Zc, S) }))
  ajusta <- function(G) {
    G <- G / rowSums(G); P <- matrix(0.1 / (K - 1), K, K); diag(P) <- 0.9
    sig <- rep(s0, K); ll_old <- -Inf
    for (it in seq_len(max_iter)) {
      w <- as.vector(sweep(G, 2, sig^2, "/")) + 1e-12
      b <- solve(crossprod(D * w, D) + diag(1e-12, ncol(D)), crossprod(D * w, rep(y, K)))
      M <- matrix(D %*% b, n, K)
      R2 <- (y - M)^2
      sig <- if (var_cambia) sqrt(colSums(G * R2) / colSums(G)) else rep(sqrt(sum(G * R2) / n), K)
      sig <- pmax(sig, suelo * s0)
      pi0 <- G[1, ]
      f <- sapply(1:K, function(k) dnorm(y, M[, k], sig[k]))
      filt <- pred <- matrix(0, n, K); ll <- 0; pr <- pi0
      for (t in seq_len(n)) {
        pred[t, ] <- pr; a <- pr * f[t, ]; s <- sum(a)
        ll <- ll + log(s); filt[t, ] <- a / s; pr <- drop(filt[t, ] %*% P)
      }
      G <- filt; Xi <- matrix(0, K, K)
      for (t in (n - 1):1) {
        J <- (filt[t, ] %o% (G[t + 1, ] / pred[t + 1, ])) * P
        G[t, ] <- rowSums(J); Xi <- Xi + J
      }
      P <- Xi / rowSums(Xi)
      if (abs(ll - ll_old) < tol * (1 + abs(ll))) break
      ll_old <- ll
    }
    B <- matrix(0, p, K)
    for (k in 1:K) { B[!cambia, k] <- b[seq_len(pc)]; if (ps > 0) B[cambia, k] <- b[pc + (k - 1) * ps + 1:ps] }
    list(ll = ll, B = B, sig = sig, P = P, G = G, filt = filt, pred = pred, iter = it)
  }
  fits <- lapply(arranques, ajusta)
  mejor <- fits[[which.max(sapply(fits, `[[`, "ll"))]]
  # orden de los regímenes: por sigma si la varianza cambia; si no, por el primer coeficiente que cambia
  clave <- if (var_cambia) mejor$sig else mejor$B[which(cambia)[1], ]
  o <- order(clave)
  for (nm in c("G", "filt", "pred")) mejor[[nm]] <- mejor[[nm]][, o, drop = FALSE]
  mejor$B <- mejor$B[, o, drop = FALSE]; mejor$sig <- mejor$sig[o]; mejor$P <- mejor$P[o, o]
  mejor$ll_lineal <- -n / 2 * (log(2 * pi * s0^2) + 1)
  mejor$LR <- 2 * (mejor$ll - mejor$ll_lineal)
  mejor$cambia <- cambia; mejor$var_cambia <- var_cambia
  mejor
}

ms_test <- function(Y, j, B = 99, semilla = 1, ...) {
  xy <- var1_xy(Y); Z <- xy$Z; y <- xy$Yt[, j]
  obs <- ms_em(y, Z, ...)
  fit <- lm.fit(Z, y); s <- sqrt(mean(fit$residuals^2))
  set.seed(semilla)
  boot <- replicate(B, ms_em(drop(Z %*% fit$coefficients) + s * rnorm(length(y)), Z, ...)$LR)
  list(ajuste = obs, LR = obs$LR, p = (1 + sum(boot >= obs$LR)) / (B + 1), boot = boot)
}

# (corrección: replicate() captura '...'; se pasan los argumentos de forma explícita)
ms_test <- function(Y, j, B = 99, semilla = 1, ...) {
  xy <- var1_xy(Y); Z <- xy$Z; y <- xy$Yt[, j]; args <- list(...)
  obs <- do.call(ms_em, c(list(y = y, Z = Z), args))
  fit <- lm.fit(Z, y); s <- sqrt(mean(fit$residuals^2)); mu0 <- drop(Z %*% fit$coefficients)
  set.seed(semilla)
  boot <- vapply(seq_len(B), function(b)
    do.call(ms_em, c(list(y = mu0 + s * rnorm(length(y)), Z = Z), args))$LR, numeric(1))
  list(ajuste = obs, LR = obs$LR, p = (1 + sum(boot >= obs$LR)) / (B + 1), boot = boot)
}

# (corrección 2: las muestras bootstrap se generan todas antes de ajustar, para que
#  ninguna llamada a ms_em pueda alterar el generador entre réplicas)
ms_test <- function(Y, j, B = 99, semilla = 1, ...) {
  xy <- var1_xy(Y); Z <- xy$Z; y <- xy$Yt[, j]; args <- list(...)
  obs <- do.call(ms_em, c(list(y = y, Z = Z), args))
  fit <- lm.fit(Z, y); s <- sqrt(mean(fit$residuals^2)); mu0 <- drop(Z %*% fit$coefficients)
  set.seed(semilla)
  Ystar <- mu0 + s * matrix(rnorm(length(y) * B), length(y), B)
  boot <- vapply(seq_len(B), function(b) do.call(ms_em, c(list(y = Ystar[, b], Z = Z), args))$LR, numeric(1))
  list(ajuste = obs, LR = obs$LR, p = (1 + sum(boot >= obs$LR)) / (B + 1), boot = boot)
}

# -----------------------------------------------------------------------------
# 6. CANDIDATOS PARA LA MEDIA DE X3 (fuera del temario)
# -----------------------------------------------------------------------------
# Predictor completo con el mismo esquema que getPred (VAR(1) para la media,
# correlación constante de los residuos, varianza de X4 suavizada con lambda = 0.95),
# pero con la ecuación de X3 sustituida por `modelo_x3(Y)`, que devuelve
#   pred: media prevista de X3;  var_pred: su varianza (NULL = la de los residuos);
#   res:  errores de predicción a un paso de X3, alineados por el final.
pred_con_x3 <- function(Y, modelo_x3) {
  m  <- ajustar_VAR(Y, 1); E <- m$residuos; mu <- m$pred
  r3 <- modelo_x3(Y)
  mu[3] <- r3$pred
  k <- min(nrow(E), length(r3$res)); E[(nrow(E) - k + 1):nrow(E), 3] <- tail(r3$res, k)
  E  <- E[stats::complete.cases(E), , drop = FALSE]
  Ec <- sweep(E, 2, colMeans(E)); S <- crossprod(Ec) / nrow(Ec)
  R  <- cov2cor(S); s <- sqrt(diag(S))
  s[4] <- sqrt(suavizar_varianza(E[, 4], 0.95))
  if (!is.null(r3$var_pred)) s[3] <- sqrt(r3$var_pred)
  Sigma <- diag(s) %*% R %*% diag(s)
  list(mu_hat = as.numeric(mu), Sigma_hat = (Sigma + t(Sigma)) / 2)
}

# X3 actual: AR(2) con phi1 local (funciones_entrega.R)
x3_local <- function(Y, lambda = 0.93) {
  x <- ajustar_X3_local(Y[, 3], lambda); list(pred = x$pred, var_pred = NULL, res = x$residuos)
}

# Ecuación de X3 para el modelo de Markov: regresores (1, X1..X5)_{t-1} y, si lag2, X3_{t-2}.
# Cambian de régimen la constante y el coeficiente de X3_{t-1}; el resto y la varianza son comunes.
x3_diseno <- function(Y, lag2 = TRUE) {
  n <- nrow(Y)
  if (lag2) list(Z = cbind(1, Y[2:(n - 1), ], Y[1:(n - 2), 3]), y = Y[3:n, 3],
                 z_sig = c(1, Y[n, ], Y[n - 1, 3]), cambia = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE))
  else      list(Z = cbind(1, Y[1:(n - 1), ]), y = Y[2:n, 3],
                 z_sig = c(1, Y[n, ]), cambia = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE))
}

# Ajuste del modelo de Markov de X3 (con caché por conjunto de datos, para no reajustar
# el mismo día dos veces al evaluar varias variantes que comparten el ajuste).
.cache_x3 <- new.env()
x3_ms_ajuste <- function(Y, lag2 = TRUE) {
  clave <- paste(nrow(Y), lag2, sprintf("%.15g", sum(Y[, 3] * seq_len(nrow(Y)))))
  if (!is.null(.cache_x3[[clave]])) return(.cache_x3[[clave]])
  d <- x3_diseno(Y, lag2); n <- length(d$y)
  # arranque: signo de la autocorrelación local (media móvil centrada de y_t * X3_{t-1})
  sm <- stats::filter(d$y * d$Z[, 4], rep(1 / 21, 21), sides = 2); sm[is.na(sm)] <- 0
  arr <- list(cbind(sm < 0, sm >= 0) + 0.05, cbind(seq_len(n) <= n / 2, seq_len(n) > n / 2) + 0.05)
  fit <- ms_em(d$y, d$Z, cambia = d$cambia, var_cambia = FALSE, arranques = arr, max_iter = 200, tol = 1e-7)
  out <- list(d = d, fit = fit); assign(clave, out, envir = .cache_x3); out
}

# (a) Markov homogéneo: P(s_{n+1}) = P(s_n | datos) %*% P.
# (b) Markov con calendario: la probabilidad de cambiar mañana se toma de la duración de los
#     regímenes ya completados (normal discretizada con media y desviación de esas duraciones,
#     desviación >= sd_min); si el régimen actual se pasa de la media + 3 desviaciones, o si aún
#     no hay ninguna duración completa, se vuelve a (a).
x3_ms <- function(Y, lag2 = TRUE, calendario = FALSE, sd_min = 3, h_max = 0.8) {
  a <- x3_ms_ajuste(Y, lag2); d <- a$d; fit <- a$fit; n <- length(d$y); Pn <- fit$P
  if (calendario) {
    reg <- max.col(fit$G, ties.method = "first")
    ini <- which(diff(reg) != 0) + 1                      # primer día de cada régimen nuevo
    if (length(ini) >= 2) {
      dur  <- diff(ini); Dm <- mean(dur)
      Ds   <- if (length(dur) >= 2) max(sd(dur), sd_min) else 2 * sd_min
      dact <- n - tail(ini, 1) + 1                        # días ya cumplidos en el régimen actual
      if (dact <= Dm + 3 * Ds) {
        sup <- function(k) pnorm((k - 0.5 - Dm) / Ds, lower.tail = FALSE)   # P(D >= k)
        h <- min(h_max, (sup(dact) - sup(dact + 1)) / max(sup(dact), 1e-12)) # P(D = dact | D >= dact)
        Pn <- matrix(c(1 - h, h, h, 1 - h), 2, 2)
      }
    }
  }
  pn <- drop(fit$filt[n, ] %*% Pn)
  mk <- drop(d$z_sig %*% fit$B); mu <- sum(pn * mk)
  list(pred = mu, var_pred = fit$sig[1]^2 + sum(pn * (mk - mu)^2),
       res = d$y - rowSums(fit$pred * (d$Z %*% fit$B)), pn = pn, phi = fit$B[4, ])
}

pred_x3_local   <- function(Y) pred_con_x3(Y, x3_local)
pred_x3_ms      <- function(Y) pred_con_x3(Y, function(Y) x3_ms(Y, lag2 = TRUE))
pred_x3_ms_cal  <- function(Y) pred_con_x3(Y, function(Y) x3_ms(Y, lag2 = TRUE, calendario = TRUE))
pred_x3_ms1     <- function(Y) pred_con_x3(Y, function(Y) x3_ms(Y, lag2 = FALSE))
pred_x3_ms1_cal <- function(Y) pred_con_x3(Y, function(Y) x3_ms(Y, lag2 = FALSE, calendario = TRUE))

# Métricas propias de un activo por mitad: RMSE (%), NLL marginal normal y sesgo
banco_activo <- function(ev, j) {
  pr <- ev$pred; E <- X[pr$dias, j] - pr$mu[, j]; v <- pr$Sigma[j, j, ]
  do.call(rbind, lapply(c("A", "B"), function(h) { s <- ev$met$mitad == h
    data.frame(mitad = h, RMSE_pct = 100 * sqrt(mean(E[s]^2)), NLL = mean(0.5 * (log(2 * pi * v[s]) + E[s]^2 / v[s])),
               sesgo_pct = 100 * mean(E[s]), cobertura = mean(abs(E[s]) <= 1.96 * sqrt(v[s]))) }))
}

# -----------------------------------------------------------------------------
# 7. VARIANZA DE X4 Y MEDIA DE X5 (fuera del temario)
# -----------------------------------------------------------------------------
# GARCH(1,1) gaussiano por máxima verosimilitud (como en laboratorio.R); varianza prevista
var_garch <- function(e) {
  nll <- function(par) {
    om <- exp(par[1]); al <- plogis(par[2]); be <- (1 - al) * plogis(par[3])
    s2 <- numeric(length(e)); s2[1] <- var(e)
    for (t in 2:length(e)) s2[t] <- om + al * e[t - 1]^2 + be * s2[t - 1]
    0.5 * sum(log(2 * pi * s2) + e^2 / s2)
  }
  o  <- optim(c(log(0.05 * var(e)), qlogis(0.1), qlogis(0.85 / 0.9)), nll, method = "BFGS")
  om <- exp(o$par[1]); al <- plogis(o$par[2]); be <- (1 - al) * plogis(o$par[3])
  s2 <- var(e); for (t in 2:length(e)) s2 <- om + al * e[t - 1]^2 + be * s2
  om + al * e[length(e)]^2 + be * s2
}
# Varianza con 2 regímenes de Markov sobre los residuos (media común): sum_k P(s_{n+1}=k) sigma_k^2
x4_var_ms <- function(e) {
  n <- length(e); a <- abs(e - mean(e))
  arr <- list(cbind(a <= median(a), a > median(a)) + 0.05, cbind(seq_len(n) <= n / 2, seq_len(n) > n / 2) + 0.05)
  fit <- ms_em(e, matrix(1, n, 1), cambia = FALSE, var_cambia = TRUE, arranques = arr, max_iter = 200, tol = 1e-7)
  pn <- drop(fit$filt[n, ] %*% fit$P)
  sum(pn * fit$sig^2)
}
# Suavizado exponencial con lambda elegido por verosimilitud gaussiana de los errores a un paso
x4_var_ewma_ml <- function(e, rejilla = c(0.80, 0.85, 0.90, 0.93, 0.95, 0.97, 0.98, 0.99, 0.995), n0 = 20) {
  ll <- sapply(rejilla, function(l) { s2 <- mean(e[1:n0]^2); tot <- 0
    for (t in (n0 + 1):length(e)) { tot <- tot - 0.5 * (log(s2) + e[t]^2 / s2); s2 <- l * s2 + (1 - l) * e[t]^2 }
    tot })
  suavizar_varianza(e, rejilla[which.max(ll)])
}
# Media de X5: "ms_const" (constante con 2 regímenes), "ms_const_phi" (constante y phi5),
# "lag2" (ecuación del VAR(1) más X5_{t-2})
x5_media <- function(Y, tipo) {
  n <- nrow(Y)
  if (tipo == "lag2") {
    Z <- cbind(1, Y[2:(n - 1), ], Y[1:(n - 2), 5]); y <- Y[3:n, 5]
    b <- solve(crossprod(Z), crossprod(Z, y))
    return(list(pred = sum(c(1, Y[n, ], Y[n - 1, 5]) * b), var_pred = NULL, res = drop(y - Z %*% b)))
  }
  Z <- cbind(1, Y[1:(n - 1), ]); y <- Y[2:n, 5]; z_sig <- c(1, Y[n, ])
  cambia <- if (tipo == "ms_const") c(TRUE, rep(FALSE, 5)) else c(TRUE, rep(FALSE, 4), TRUE)
  fit <- ms_em(y, Z, cambia = cambia, var_cambia = FALSE, max_iter = 200, tol = 1e-7)
  pn <- drop(fit$filt[n - 1, ] %*% fit$P); mk <- drop(z_sig %*% fit$B); mu <- sum(pn * mk)
  list(pred = mu, var_pred = fit$sig[1]^2 + sum(pn * (mk - mu)^2),
       res = y - rowSums(fit$pred * (Z %*% fit$B)))
}
# Predictor general: VAR(1) + correlación constante; X3, varianza de X4 y media de X5 a elegir
pred_general <- function(Y, x3 = "ms_cal", var4 = "ewma", media5 = "var") {
  m <- ajustar_VAR(Y, 1); E <- m$residuos; mu <- m$pred
  r3 <- if (x3 == "local") x3_local(Y) else x3_ms(Y, lag2 = FALSE, calendario = (x3 == "ms_cal"))
  mu[3] <- r3$pred; k <- min(nrow(E), length(r3$res)); E[(nrow(E) - k + 1):nrow(E), 3] <- tail(r3$res, k)
  r5 <- NULL
  if (media5 != "var") { r5 <- x5_media(Y, media5); mu[5] <- r5$pred
    k <- min(nrow(E), length(r5$res)); E[(nrow(E) - k + 1):nrow(E), 5] <- tail(r5$res, k) }
  E  <- E[stats::complete.cases(E), , drop = FALSE]
  Ec <- sweep(E, 2, colMeans(E)); S <- crossprod(Ec) / nrow(Ec); R <- cov2cor(S); s <- sqrt(diag(S))
  e4 <- E[, 4]
  s[4] <- sqrt(switch(var4, ewma = suavizar_varianza(e4, 0.95), ms = x4_var_ms(e4), garch = var_garch(e4),
                      const = S[4, 4], ewma_ml = x4_var_ewma_ml(e4)))
  if (!is.null(r3$var_pred)) s[3] <- sqrt(r3$var_pred)
  if (!is.null(r5) && !is.null(r5$var_pred)) s[5] <- sqrt(r5$var_pred)
  Sigma <- diag(s) %*% R %*% diag(s)
  list(mu_hat = as.numeric(mu), Sigma_hat = (Sigma + t(Sigma)) / 2)
}

# No linealidad por umbral con bootstrap "salvaje" (válido con heterocedasticidad)
tar_test_salvaje <- function(Y, j, B = 199, semilla = 1) {
  xy <- var1_xy(Y); Z <- xy$Z; y <- xy$Yt[, j]; zs <- Z[, -1, drop = FALSE]
  obs <- tar_supF(y, Z, zs); fit <- lm.fit(Z, y); f0 <- drop(Z %*% fit$coefficients); u <- fit$residuals
  set.seed(semilla); V <- matrix(sample(c(-1, 1), length(y) * B, TRUE), length(y), B)
  boot <- vapply(seq_len(B), function(b) tar_supF(f0 + u * V[, b], Z, zs), numeric(1))
  c(supF = obs, p = (1 + sum(boot >= obs)) / (B + 1))
}
# ¿Cambia la ecuación j con el régimen de X3? F de las interacciones Z x D (D = régimen phi1 < 0),
# valor p por bootstrap salvaje
interaccion_regimen <- function(Y, j, D, B = 499, semilla = 1) {
  xy <- var1_xy(Y); Z <- xy$Z; y <- xy$Yt[, j]; Z2 <- cbind(Z, Z * D)
  Fst <- function(y) { r0 <- sum(lm.fit(Z, y)$residuals^2); r1 <- sum(lm.fit(Z2, y)$residuals^2)
    ((r0 - r1) / ncol(Z)) / (r1 / (length(y) - ncol(Z2))) }
  obs <- Fst(y); fit <- lm.fit(Z, y); f0 <- drop(Z %*% fit$coefficients); u <- fit$residuals
  set.seed(semilla)
  boot <- vapply(seq_len(B), function(b) Fst(f0 + u * sample(c(-1, 1), length(y), TRUE)), numeric(1))
  c(F = obs, p_F = pf(obs, ncol(Z), length(y) - ncol(Z2), lower.tail = FALSE), p_salvaje = (1 + sum(boot >= obs)) / (B + 1))
}

# 7b. Correlación entre activos: "const" (la actual), "lw" (contracción de Ledoit-Wolf 2004 de la
# matriz de correlación hacia la identidad) o "ewma" (correlación con pesos lambda^antigüedad, lambda = 0.97)
correlacion <- function(E, tipo = "const", lambda = 0.97) {
  Ec <- sweep(E, 2, colMeans(E)); S <- crossprod(Ec) / nrow(Ec)
  if (tipo == "const") return(cov2cor(S))
  Zs <- sweep(Ec, 2, sqrt(diag(S)), "/"); n <- nrow(Zs); p <- ncol(Zs)
  if (tipo == "lw") {
    R <- crossprod(Zs) / n
    pi_hat <- mean(apply(Zs, 1, function(z) sum((tcrossprod(z) - R)^2)))
    g_hat  <- sum((R - diag(p))^2)
    d <- max(0, min(1, pi_hat / (n * g_hat)))
    return(d * diag(p) + (1 - d) * R)
  }
  w <- lambda^((n - 1):0); w <- w / sum(w)
  cov2cor(crossprod(Zs * sqrt(w)))
}
pred_general <- function(Y, x3 = "ms_cal", var4 = "ewma", media5 = "var", corr = "const") {
  m <- ajustar_VAR(Y, 1); E <- m$residuos; mu <- m$pred
  r3 <- if (x3 == "local") x3_local(Y) else x3_ms(Y, lag2 = FALSE, calendario = (x3 == "ms_cal"))
  mu[3] <- r3$pred; k <- min(nrow(E), length(r3$res)); E[(nrow(E) - k + 1):nrow(E), 3] <- tail(r3$res, k)
  r5 <- NULL
  if (media5 != "var") { r5 <- x5_media(Y, media5); mu[5] <- r5$pred
    k <- min(nrow(E), length(r5$res)); E[(nrow(E) - k + 1):nrow(E), 5] <- tail(r5$res, k) }
  E  <- E[stats::complete.cases(E), , drop = FALSE]
  Ec <- sweep(E, 2, colMeans(E)); S <- crossprod(Ec) / nrow(Ec); s <- sqrt(diag(S))
  R  <- correlacion(E, corr)
  e4 <- E[, 4]
  s[4] <- sqrt(switch(var4, ewma = suavizar_varianza(e4, 0.95), ms = x4_var_ms(e4), garch = var_garch(e4),
                      const = S[4, 4], ewma_ml = x4_var_ewma_ml(e4)))
  if (!is.null(r3$var_pred)) s[3] <- sqrt(r3$var_pred)
  if (!is.null(r5) && !is.null(r5$var_pred)) s[5] <- sqrt(r5$var_pred)
  Sigma <- diag(s) %*% R %*% diag(s)
  list(mu_hat = as.numeric(mu), Sigma_hat = (Sigma + t(Sigma)) / 2)
}
