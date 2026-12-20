# =============================================================================
# Proyecto: predicción y optimización de carteras
# Estadística y Optimización · Máster en Ciencia de Datos · 2026-2027
#
# Fichero de entrega. Funciones requeridas [enunciado, p. 2]:
#   getPred(X_train, X_test_past = NULL) -> list(mu_hat, Sigma_hat)
#   getAlphaMV(mu, Sigma), getAlphaLog(mu, Sigma)
#   utilidadU(w, mu, Sigma), getAlphaU(mu, Sigma)
# Solo usa R base y 'stats'.
# =============================================================================
source("covarianza_ewma_x4.R", local = TRUE)


## ---- funciones-objetivo ----
# Utilidades del enunciado con sus gradientes y hessianos (Paso 1).
# gamma es un argumento para poder reutilizarlas en el inciso 3.

U_mv <- function(w, mu, Sigma, gamma = 30) {
  m <- sum(w * mu)                          # m = w'mu
  v <- drop(crossprod(w, Sigma %*% w))      # v = w'Sigma w
  m - gamma / 2 * v
}

grad_U_mv <- function(w, mu, Sigma, gamma = 30) {
  mu - gamma * drop(Sigma %*% w)
}

hess_U_mv <- function(w, mu, Sigma, gamma = 30) {
  -gamma * Sigma
}

U_log <- function(w, mu, Sigma, gamma = 30) {
  a <- 1 + sum(w * mu)                      # a = 1 + m
  if (a <= 0) return(-Inf)                  # fuera del dominio
  v <- drop(crossprod(w, Sigma %*% w))
  log(a) - gamma * v / (2 * a^2)
}

grad_U_log <- function(w, mu, Sigma, gamma = 30) {
  a  <- 1 + sum(w * mu)
  Sw <- drop(Sigma %*% w)
  v  <- sum(w * Sw)
  mu / a - gamma * Sw / a^2 + gamma * v * mu / a^3
}

hess_U_log <- function(w, mu, Sigma, gamma = 30) {
  a  <- 1 + sum(w * mu)
  Sw <- drop(Sigma %*% w)
  v  <- sum(w * Sw)
  -tcrossprod(mu) / a^2 -
    gamma * Sigma / a^2 +
    2 * gamma * (tcrossprod(Sw, mu) + tcrossprod(mu, Sw)) / a^3 -
    3 * gamma * v * tcrossprod(mu) / a^4
}


## ---- asm-qp ----
# Método de conjuntos activos (ASM) para
#   min 1/2 x'Qx + q'x   s.a.  A x = a,  B x <= b
# siguiendo el algoritmo de [T10, diap. 24]. x0 debe ser factible.
# Devuelve la solución, el conjunto activo final, los multiplicadores y,
# si traza = TRUE, las iteraciones.
asm_qp <- function(Q, q, A, a, B, b, x0, tol = 1e-12, max_iter = 200,
                   traza = FALSE) {
  # Equilibrar el bloque objetivo frente a restricciones de escala uno.
  # No cambia el minimizador; se restituyen las unidades de los multiplicadores.
  escala <- max(abs(Q), abs(q))
  if (escala == 0) escala <- 1
  Q <- Q / escala
  q <- q / escala
  n <- length(x0)
  r <- nrow(A)
  x <- x0
  W <- which(abs(drop(B %*% x) - b) <= 1e-12)     # conjunto activo inicial A^0
  iters <- list()
  for (k in 0:max_iter) {
    v  <- drop(Q %*% x + q)                        # v^k = Q x^k + q
    C  <- rbind(A, B[W, , drop = FALSE])           # igualdades + activas
    nc <- nrow(C)
    K  <- rbind(cbind(Q, t(C)), cbind(C, matrix(0, nc, nc)))   # [T10, diap. 18]
    sol <- solve(K, c(-v, rep(0, nc)))
    d      <- sol[1:n]
    mu_eq  <- escala * sol[n + seq_len(r)]
    lambda <- escala * sol[n + r + seq_along(W)]
    if (traza) iters[[length(iters) + 1]] <-
      list(k = k, x = x, activas = W, d = d, mu = mu_eq, lambda = lambda)

    if (max(abs(d)) <= 1e-10) {                    # CASO 1: d = 0
      if (length(W) == 0 || min(lambda) >= -tol) {   # CASO 1A: punto KKT
        return(list(x = x, activas = W, mu = mu_eq, lambda = lambda,
                    iter = k, traza = iters))
      }
      W <- W[-which.min(lambda)]                   # CASO 1B: liberar j0
    } else {                                       # CASO 2: d != 0
      Bd    <- drop(B %*% d)
      holg  <- b - drop(B %*% x)
      cand  <- setdiff(which(Bd > 1e-14), W)       # no activas con b_j'd > 0
      ratio <- holg[cand] / Bd[cand]
      alpha <- min(1, ratio)                       # [T10, diap. 23]
      x <- x + alpha * d
      if (alpha < 1) W <- sort(c(W, cand[which.min(ratio)]))   # j0 pasa a activa
    }
  }
  stop("asm_qp: no converge en max_iter iteraciones")
}

# Caso de la cartera: restricciones 1'w = 1 y w >= 0 (B = -I, b = 0).
qp_simplex <- function(Q, q, w0 = rep(1 / length(q), length(q)), ...) {
  n <- length(q)
  asm_qp(Q, q,
         A = matrix(1, 1, n), a = 1,
         B = -diag(n), b = rep(0, n),
         x0 = w0, ...)
}

# Limpieza final: anula restos numéricos negativos y renormaliza.
limpiar_pesos <- function(w) {
  w[w < 0] <- 0
  w / sum(w)
}


## ---- getAlphaMV ----
# Sin covarianza, MV y Log se maximizan en el activo de mayor media.
.pesos_sin_riesgo <- function(mu) {
  w <- numeric(length(mu))
  w[which.max(mu)] <- 1
  w
}
# Inciso 1: max U_MV con gamma = 30  <=>  QP con Q = 30 Sigma, q = -mu.
getAlphaMV <- function(mu, Sigma) {
  gamma <- 30
  mu    <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  n     <- length(mu)
  Q     <- gamma * (Sigma + t(Sigma)) / 2
  if (!any(Q != 0)) return(.pesos_sin_riesgo(mu))
  Q     <- Q + diag(1e-12 * max(abs(Q), abs(mu)), n)
  sol   <- qp_simplex(Q, -mu)
  limpiar_pesos(sol$x)
}


## ---- sqp-simplex ----
# Programación cuadrática secuencial [T11, diap. 13] para
#   min f(w)  s.a.  1'w = 1,  w >= 0.
# Las restricciones son lineales: su linealización es exacta y todas las
# iteraciones son factibles. El subproblema cuadrático se resuelve con asm_qp.
# Paso: búsqueda lineal con retroceso y condición de Armijo [O3, diap. 37 y 40].
sqp_simplex <- function(f, grad, hess, w0, tol = 1e-12, max_iter = 100,
                        traza = FALSE) {
  w <- w0
  n <- length(w)
  hist <- NULL
  for (k in 1:max_iter) {
    g <- grad(w)
    H <- hess(w)
    H <- (H + t(H)) / 2
    ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) <= 1e-12 * max(abs(ev))) {         # salvaguarda: H definida positiva
      H <- H + diag(abs(min(ev)) + 1e-10 * max(abs(ev)), n)
    }
    # Subproblema en y = w + d:  min 1/2 y'Hy + (g - Hw)'y  s.a. y en el símplex
    y <- qp_simplex(H, g - drop(H %*% w), w0 = w)$x
    d <- y - w
    if (traza) hist <- rbind(hist, c(k = k, f = f(w), norma_d = max(abs(d))))
    if (max(abs(d)) <= tol) break
    if (k > 1 && abs(f_ant - f(w)) <= 1e-15 * max(1, abs(f(w)))) break   # sin mejora
    f_ant <- f(w)
    alpha <- 1                                     # backtracking (Armijo, c1 = 1e-4)
    pend  <- sum(g * d)
    while (f(w + alpha * d) > f(w) + 1e-4 * alpha * pend && alpha > 1e-10) {
      alpha <- alpha / 2
    }
    w <- w + alpha * d
  }
  list(w = limpiar_pesos(w), iter = k, traza = hist)
}


## ---- optimización-log ----
# SQP con hessiano exacto, inicializado en la solución MV.
.optimizar_log_entrega5 <- function(mu, Sigma, gamma) {
  mu    <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  if (!any(Sigma != 0)) return(.pesos_sin_riesgo(mu))
  Sigma <- (Sigma + t(Sigma)) / 2
  f  <- function(w) -U_log(w, mu, Sigma, gamma)
  gr <- function(w) -grad_U_log(w, mu, Sigma, gamma)
  he <- function(w) -hess_U_log(w, mu, Sigma, gamma)
  sqp_simplex(f, gr, he, w0 = getAlphaMV(mu, Sigma))$w
}

# Inciso 2: utilidad Log con gamma fijo.
getAlphaLog <- function(mu, Sigma) .optimizar_log_entrega5(mu, Sigma, gamma = 30)


## ---- predictor-base ----
# Predicción a un paso de la media y la covarianza condicionales.
#  * Media: VAR(1) por mínimos cuadrados [ST, diap. 113] para X1, X2, X4 y X5.
#    X3: ecuación del VAR(1) en la que la constante y el coeficiente de X3_{t-1}
#    cambian entre 2 regímenes de una cadena de Markov (filtro de Hamilton,
#    estimación por EM); el resto de coeficientes y la varianza son comunes. La
#    probabilidad de cambiar de régimen al día siguiente se toma de la duración de
#    los regímenes ya completados (ver x3_markov). Si ese ajuste fallara, se usa el
#    modelo de la entrega anterior (AR(2) con phi1 local).
#  * Covarianza: correlación constante de las innovaciones; varianzas constantes
#    salvo X4 (suavizado exponencial de los residuos al cuadrado, lambda_X4) y X3
#    (varianza predictiva del modelo de regímenes).

# Regresores [1, Y_{t-1}, ..., Y_{t-p}] para t = p+1, ..., n
matriz_retardos <- function(Y, p) {
  n <- nrow(Y)
  cbind(1, do.call(cbind, lapply(1:p, function(k) Y[(p + 1 - k):(n - k), , drop = FALSE])))
}

# VAR(p) por MCO ecuación a ecuación; predicción a un paso y residuos
ajustar_VAR <- function(Y, p = 1) {
  n  <- nrow(Y)
  Z  <- matriz_retardos(Y, p)
  Yt <- Y[(p + 1):n, , drop = FALSE]
  B  <- solve(crossprod(Z), crossprod(Z, Yt))
  z_sig <- c(1, as.vector(t(Y[n:(n - p + 1), , drop = FALSE])))
  list(B = B, residuos = Yt - Z %*% B, pred = drop(z_sig %*% B))
}

# Modelo de la entrega anterior para X3 (se usa solo como respaldo):
# AR(2) con phi1 local por mínimos cuadrados ponderados con pesos lambda^(antigüedad).
ajustar_X3_local <- function(y, lambda = 0.93, n_inicio = 20) {
  n  <- length(y)
  Z  <- cbind(1, y[2:(n - 1)], y[1:(n - 2)])
  yy <- y[3:n]
  b  <- solve(crossprod(Z), crossprod(Z, yy))
  y_aj <- yy - b[1] - b[3] * y[1:(n - 2)]
  x1   <- y[2:(n - 1)]
  m    <- length(x1)
  num <- 0; den <- 0
  res <- rep(NA_real_, m)
  for (s in 1:m) {
    if (den > 0) res[s] <- y_aj[s] - (num / den) * x1[s]
    num <- lambda * num + y_aj[s] * x1[s]
    den <- lambda * den + x1[s]^2
  }
  res[seq_len(min(n_inicio, m))] <- NA
  phi1 <- num / den
  list(phi1 = phi1, phi2 = b[3], c = b[1],
       pred = b[1] + phi1 * y[n] + b[3] * y[n - 1],
       residuos = res)
}

# Suavizado exponencial simple de la varianza: s2_t = lambda s2_{t-1} + (1 - lambda) e_t^2
suavizar_varianza <- function(e, lambda = 0.95) {
  s2 <- e[1L]^2
  if (length(e) > 1L) {
    for (i in 2:length(e)) s2 <- lambda * s2 + (1 - lambda) * e[i]^2
  }
  unname(s2)
}

## ---- x3-markov ----
# Regresión con cambio de régimen de Markov (Hamilton), K regímenes, por EM:
#   y_t = Z_t' b_{s_t} + sigma e_t,  e_t ~ N(0, 1),  s_t cadena de Markov con matriz P.
# Solo cambian de régimen las columnas de Z marcadas en 'cambia'; el resto de
# coeficientes y la varianza son comunes. E-step: filtro de Hamilton y suavizador
# de Kim. M-step: mínimos cuadrados ponderados sobre los datos apilados por régimen
# y frecuencias de transición esperadas. 'arranques': lista de matrices n x K con
# probabilidades iniciales de cada régimen; se queda el ajuste de mayor verosimilitud.
# No usa números aleatorios.
ms_em <- function(y, Z, cambia, arranques, K = 2, max_iter = 200, tol = 1e-7, suelo = 0.1) {
  n <- length(y); p <- ncol(Z)
  Zc <- Z[, !cambia, drop = FALSE]; Zs <- Z[, cambia, drop = FALSE]
  pc <- ncol(Zc); ps <- ncol(Zs)
  s0 <- sqrt(mean(lm.fit(Z, y)$residuals^2))
  D <- do.call(rbind, lapply(1:K, function(k) {
    S <- matrix(0, n, ps * K); if (ps > 0) S[, (k - 1) * ps + 1:ps] <- Zs; cbind(Zc, S) }))
  ajusta <- function(G) {
    G <- G / rowSums(G); P <- matrix(0.1 / (K - 1), K, K); diag(P) <- 0.9
    sig <- rep(s0, K); ll_old <- -Inf
    for (it in seq_len(max_iter)) {
      w <- as.vector(sweep(G, 2, sig^2, "/")) + 1e-12
      b <- solve(crossprod(D * w, D) + diag(1e-12, ncol(D)), crossprod(D * w, rep(y, K)))
      M <- matrix(D %*% b, n, K)
      sig <- rep(sqrt(sum(G * (y - M)^2) / n), K)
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
    list(ll = ll, B = B, sig = sig, P = P, G = G, filt = filt, pred = pred)
  }
  fits <- lapply(arranques, ajusta)
  fits[[which.max(sapply(fits, `[[`, "ll"))]]

}

# X3: ecuación del VAR(1) con constante y phi1 (coeficiente de X3_{t-1}) que cambian
# entre 2 regímenes. Probabilidad de los regímenes de mañana:
#  * Markov: P(s_{n+1}) = P(s_n | datos) %*% P.
#  * Con calendario (si ya hay al menos una duración de régimen completa): la
#    probabilidad de cambiar mañana es P(D = d | D >= d), con d los días que lleva el
#    régimen actual y D una normal discretizada con la media y la desviación típica
#    (al menos sd_min) de las duraciones completadas; se limita a h_max. Si el
#    régimen actual dura ya más que la media + 3 desviaciones, se vuelve a Markov.
# Devuelve la media, varianza y errores predictivos de X3.
# El diagnóstico opcional etiqueta el estado con mayor media pronosticada.
x3_markov <- function(Y, sd_min = 3, h_max = 0.8, informar_estado = FALSE) {
  n <- nrow(Y)
  Z <- cbind(1, Y[1:(n - 1), , drop = FALSE]); y <- Y[2:n, 3]; z_sig <- c(1, Y[n, ])
  cambia <- c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE)    # constante y X3_{t-1}
  m <- length(y)
  # arranques: signo de la autocorrelación local (media móvil de 21 días de y_t X3_{t-1})
  # y división de la muestra en dos mitades
  sm <- stats::filter(y * Z[, 4], rep(1 / 21, 21), sides = 2); sm[is.na(sm)] <- 0
  arr <- list(cbind(sm < 0, sm >= 0) + 0.05, cbind(seq_len(m) <= m / 2, seq_len(m) > m / 2) + 0.05)
  fit <- ms_em(y, Z, cambia, arr)
  Pn <- fit$P
  reg <- max.col(fit$G, ties.method = "first")
  ini <- which(diff(reg) != 0) + 1                         # primer día de cada régimen nuevo
  if (length(ini) >= 2) {
    dur  <- diff(ini); Dm <- mean(dur)
    Ds   <- if (length(dur) >= 2) max(sd(dur), sd_min) else 2 * sd_min
    dact <- m - ini[length(ini)] + 1                       # días que lleva el régimen actual
    if (dact <= Dm + 3 * Ds) {
      sup <- function(k) pnorm((k - 0.5 - Dm) / Ds, lower.tail = FALSE)    # P(D >= k)
      h <- min(h_max, (sup(dact) - sup(dact + 1)) / max(sup(dact), 1e-12))
      Pn <- matrix(c(1 - h, h, h, 1 - h), 2, 2)
    }
  }
  pn <- drop(fit$filt[m, ] %*% Pn)
  mk <- drop(z_sig %*% fit$B); mu <- sum(pn * mk)
  salida <- list(
    pred = mu,
    var_pred = fit$sig[1]^2 + sum(pn * (mk - mu)^2),
    res = y - rowSums(fit$pred * (Z %*% fit$B))
  )
  if (informar_estado) {
    empate <- abs(diff(mk)) <= 1e-12 * max(1, max(abs(mk)))
    salida$prob_favorable <- if (empate) 0.5 else unname(pn[which.max(mk)])
  }
  salida
}

.predecir_base_entrega5 <- function(Y) {
  activos <- colnames(Y)
  modelo <- ajustar_VAR(Y)
  E      <- modelo$residuos
  mu     <- modelo$pred
  r3 <- tryCatch(x3_markov(Y), error = function(e) NULL)
  if (!is.null(r3) &&
      (!all(is.finite(c(r3$pred, r3$var_pred, r3$res))) || r3$var_pred <= 0)) {
    r3 <- NULL
  }
  if (!is.null(r3)) {
    mu[3] <- r3$pred
    k <- min(nrow(E), length(r3$res))
    E[(nrow(E) - k + 1):nrow(E), 3] <- tail(r3$res, k)
  } else {
    x3l <- ajustar_X3_local(Y[, 3L])
    mu[3] <- x3l$pred
    k <- min(nrow(E), length(x3l$residuos))
    E[(nrow(E) - k + 1):nrow(E), 3] <- tail(x3l$residuos, k)
    E <- E[stats::complete.cases(E), , drop = FALSE]
  }

  # Covarianza: correlación constante de las innovaciones (divisor n)
  Ec <- sweep(E, 2, colMeans(E))
  S  <- crossprod(Ec) / nrow(Ec)
  R  <- cov2cor(S)
  s  <- sqrt(diag(S))
  if (!is.null(r3)) s[3] <- sqrt(r3$var_pred)
  Sigma <- diag(s) %*% R %*% diag(s)
  Sigma <- (Sigma + t(Sigma)) / 2
  dimnames(Sigma) <- list(activos, activos)

  list(
    mu_hat = setNames(as.numeric(mu), activos),
    Sigma_hat = Sigma,
    residuos = E
  )
}

# Predicción compartida por MV, Log y RENT.
getPred <- function(X_train, X_test_past = NULL) {
  X_train <- .matriz_activos_entrega5(X_train)
  ajuste <- .ajuste_ewma_entrega5(X_train)
  Y <- if (is.null(X_test_past)) X_train else {
    past <- .matriz_activos_entrega5(X_test_past, vacio = TRUE)
    if (nrow(past)) rbind(X_train, past) else X_train
  }
  .prediccion_ewma_entrega5(Y, ajuste)
}

## ---- criterio-calibracion-ewma ----
# Criterio histórico de calibración del predictor común, independiente de RENT.
.gamma_log_adaptativa_x3 <- function(mu, Sigma) {
  v3 <- Sigma[3L, 3L]
  p <- if (v3 > 0) stats::pnorm(mu[3L] / sqrt(v3)) else as.numeric(mu[3L] > 0)
  30 + 34 * p
}

.optimizar_log_adaptativo_x3 <- function(mu, Sigma) {
  .optimizar_log_entrega5(mu, Sigma, gamma = .gamma_log_adaptativa_x3(mu, Sigma))
}


## ---- rent-sharpe ----
# Inciso 3: Sharpe previsto con tasa libre de riesgo cero y sin cortos.
.tope_peso_rent <- 0.95

utilidad_sharpe_rent <- function(w, mu, Sigma, tasa_libre_riesgo = 0) {
  (sum(w * mu) - tasa_libre_riesgo) / sqrt(drop(crossprod(w, Sigma %*% w)))
}

crear_optimizador_sharpe <- function(n) {
  soportes <- unlist(lapply(2:n, function(k) combn(n, k, simplify = FALSE)), recursive = FALSE)
  function(mu, Sigma) {
    en_vertices <- mu / sqrt(diag(Sigma))
    mejor <- max(en_vertices)
    w <- numeric(n)
    w[which.max(en_vertices)] <- 1
    # Con medias no positivas, algún vértice maximiza el cociente por la
    # desigualdad triangular de la norma de riesgo.
    if (mejor <= 0) return(w)
    # En el interior de cada cara con Sharpe positivo, el óptimo cumple
    # w proporcional a Sigma_A^{-1} mu_A. Las fronteras tienen su propia cara.
    for (i in soportes) {
      x <- solve(Sigma[i, i, drop = FALSE], mu[i])
      if (any(x <= 0)) next
      valor <- sqrt(sum(x * mu[i]))
      if (valor > mejor) {
        w[] <- 0
        w[i] <- x / sum(x)
        mejor <- valor
      }
    }
    w
  }
}

optimizar_sharpe_rent <- crear_optimizador_sharpe(5L)

crear_optimizador_sharpe_con_tope <- function(tope) {
  stopifnot(tope > 0.50, tope < 1)
  # Solo un activo puede alcanzar el tope. Fijarlo deja un símplex para
  # el capital restante; cada columna de T es uno de sus vértices.
  caras <- lapply(1:5, function(j) {
    T <- (1 - tope) * diag(5L)[, -j, drop = FALSE]
    T[j, ] <- tope
    T
  })
  optimizar_cara <- crear_optimizador_sharpe(4L)

  function(mu, Sigma, libre = optimizar_sharpe_rent(mu, Sigma)) {
    if (max(libre) <= tope) return(libre)
    # Si el óptimo libre no es factible, basta recorrer las caras saturadas:
    # con Sharpe positivo, el segmento al óptimo libre mejora un punto sin
    # tope activo; con Sharpe no positivo basta un vértice.
    mejor <- -Inf
    for (T in caras) {
      y <- optimizar_cara(drop(crossprod(T, mu)), crossprod(T, Sigma %*% T))
      w <- drop(T %*% y)
      valor <- utilidad_sharpe_rent(w, mu, Sigma)
      if (valor > mejor) {
        mejor <- valor
        cartera <- w
      }
    }
    cartera
  }
}

.optimizar_sharpe_entrega5 <- crear_optimizador_sharpe_con_tope(.tope_peso_rent)

# El evaluador también admite matrices semidefinidas. Se comparte la misma
# regularización entre cálculo de utilidad y optimización en ese caso.
.covarianza_sharpe_entrega5 <- function(Sigma) {
  S <- (Sigma + t(Sigma)) / 2
  if (!is.null(tryCatch(chol(S), error = function(e) NULL))) return(S)
  menor <- min(eigen(S, symmetric = TRUE, only.values = TRUE)$values)
  diag(S) <- diag(S) + max(0, -menor) + 1e-10 * max(abs(S))
  S
}

utilidadU <- function(w, mu, Sigma) {
  if (any(w > .tope_peso_rent + 1e-12)) return(-Inf)
  tasa_libre_riesgo <- 0
  if (!any(Sigma != 0)) return(sum(w * mu) - tasa_libre_riesgo)
  utilidad_sharpe_rent(w, mu, .covarianza_sharpe_entrega5(Sigma), tasa_libre_riesgo)
}

getAlphaU <- function(mu, Sigma) {
  if (!any(Sigma != 0)) {
    # Sin riesgo en ningún activo, se maximiza la media con el mismo tope.
    w <- numeric(length(mu))
    w[order(mu, decreasing = TRUE)[1:2]] <- c(.tope_peso_rent, 1 - .tope_peso_rent)
    return(w)
  }
  .optimizar_sharpe_entrega5(mu, .covarianza_sharpe_entrega5(Sigma))
}
