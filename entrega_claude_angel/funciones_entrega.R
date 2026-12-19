# =============================================================================
# Proyecto: predicción y optimización de carteras · Estadística y Optimización 2026-2027
# Entrega "claude_angel". Solo R base + 'stats'.
#
# Funciones de la entrega [enunciado, p. 2]:
#   getPred(X_train, X_test_past = NULL) -> list(mu_hat, Sigma_hat)
#   getAlphaMV(mu, Sigma), getAlphaLog(mu, Sigma), utilidadU(w, mu, Sigma), getAlphaU(mu, Sigma)
#
# Resumen del modelo (justificación en tests/ y en el informe):
#  * X1, X2, X5: VAR(1) por MCO (parámetros estables: sin cortes estructurales, t08).
#  * X3: AR(1) cuyo coeficiente cambia de signo (+phi / -phi, |phi| ~ 0.74) en regímenes de
#    duración casi fija (~83 días, t06-t07). Se estima con un HMM (EM) y la probabilidad del
#    régimen de mañana sale de un filtro semi-Markov (HSMM) con la distribución de duraciones
#    de los regímenes ya completados (t15).
#  * X4: errores GARCH(1,1) (fuerte agrupamiento de la volatilidad, t10-t11). Media = promedio
#    de dos modelos ponderados por 1/h_t: AR(1) con phi constante y AR(1) con dos regímenes de
#    phi (~0.47 / ~0.06, duraciones ~115-125 días; HMM + HSMM, t13, t23-t25). La mezcla es la
#    opción más robusta en el banco de simulación (t30).
#  * Covarianza: correlación constante (CCC-GARCH: residuos de X4 estandarizados, t40-t41);
#    varianzas: constantes (X1, X2, X5), predictiva del HSMM (X3) y GARCH + incertidumbre de
#    régimen (X4).
#  * Optimizadores: QP exacto en el símplex por enumeración de soportes (MV) y SQP con
#    subproblema QP exacto (Log y utilidadU). Inciso 3: Kelly fraccional, gamma_U = 3 (t30, t35-t36).
# =============================================================================


## ---- utilidades ----
.activos <- paste0("X", 1:5)

.a_matriz <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.data.frame(x) && all(.activos %in% names(x))) x <- x[.activos]
  x <- as.matrix(x)
  if (nrow(x) == 0) return(NULL)
  storage.mode(x) <- "double"
  x
}

# Mínimos cuadrados (ponderados) con predicción para la fila z_new
.mcp <- function(y, Z, z_new, w = rep(1, length(y))) {
  b <- solve(crossprod(Z * w, Z), crossprod(Z * w, y))
  list(pred = sum(z_new * b), res = drop(y - Z %*% b), b = b)
}

# GARCH(1,1) con varianza objetivo (omega = v0 (1 - a - b)), ajustado por cuasi-verosimilitud
.garch_filtro <- function(e, pars) {               # devuelve h_1, ..., h_{m+1}
  m <- length(e); h <- numeric(m + 1); h[1] <- var(e)
  for (t in 1:m) h[t + 1] <- pars[1] + pars[2] * e[t]^2 + pars[3] * h[t]
  h
}
.garch_ajuste <- function(e) {
  v0 <- var(e)
  nll <- function(th) {
    a <- plogis(th[2]) * 0.3; b <- plogis(th[3]) * (0.999 - a)
    h <- .garch_filtro(e, c(v0 * (1 - a - b), a, b))[seq_along(e)]
    0.5 * sum(log(h) + e^2 / h)
  }
  o <- optim(c(0, qlogis(0.2), qlogis(0.9)), nll, method = "Nelder-Mead", control = list(maxit = 400))
  a <- plogis(o$par[2]) * 0.3; b <- plogis(o$par[3]) * (0.999 - a)
  c(v0 * (1 - a - b), a, b)
}


## ---- x3-regimenes ----
# HMM de 2 estados para y_t = c + s_t phi y_{t-1} + sigma e_t, s_t en {+1, -1}.
.hmm_fb <- function(y, x, c0, phi, sig, p_stay) {
  m <- length(y)
  f <- cbind(dnorm(y, c0 + phi * x, sig), dnorm(y, c0 - phi * x, sig)) + 1e-300
  P <- matrix(c(p_stay, 1 - p_stay, 1 - p_stay, p_stay), 2, 2)
  filt <- pred <- matrix(0, m, 2); pr <- c(.5, .5)
  for (t in 1:m) { pred[t, ] <- pr; a <- pr * f[t, ]; filt[t, ] <- a / sum(a); pr <- drop(filt[t, ] %*% P) }
  G <- filt
  for (t in (m - 1):1) G[t, ] <- filt[t, ] * drop(P %*% (G[t + 1, ] / pred[t + 1, ]))
  list(G = G / rowSums(G), filt = filt)
}

# EM con transición fija: devuelve c, phi (> 0), sigma y probabilidades suavizadas/filtradas
.x3_em <- function(y, x, p_stay = 0.97, iters = 30) {
  r2 <- sum(y[-1] * x[-length(x)]) / sum(x^2)        # en AR(1) con signo alterno, rho_2 = phi^2
  phi <- sqrt(max(min(r2, 0.95), 0.05)); c0 <- mean(y); sig <- sd(y) * 0.8
  for (it in 1:iters) {
    fb <- .hmm_fb(y, x, c0, phi, sig, p_stay)
    w <- c(fb$G[, 1], fb$G[, 2]); Zs <- cbind(1, c(x, -x)); ys <- c(y, y)
    b <- solve(crossprod(Zs * w, Zs), crossprod(Zs * w, ys))
    c0 <- b[1]; phi <- b[2]; sig <- sqrt(sum(w * (ys - Zs %*% b)^2) / length(y))
  }
  phi <- abs(phi)
  fb <- .hmm_fb(y, x, c0, phi, sig, p_stay)
  list(c0 = c0, phi = phi, sig = sig, G = fb$G, filt = fb$filt)
}

# Duraciones de los regímenes completos (rachas del camino suavizado). Las rachas interiores
# más cortas que min_run son parpadeos y se funden con sus vecinas (que, con 2 estados, son del
# mismo régimen). La primera racha (censurada por la izquierda) y la última (en curso) no se
# funden ni se cuentan como completas: una primera racha corta es normal y fundirla borraría
# la duración completa siguiente (t44).
.duraciones <- function(G, min_run = 8) {
  L <- rle(ifelse(G[, 1] >= 0.5, 1, 2))$lengths
  repeat {
    k <- length(L); if (k <= 2) break
    i <- which(L[2:(k - 1)] < min_run)
    if (!length(i)) break
    i <- i[which.min(L[i + 1])] + 1                    # la racha interior más corta
    L <- c(L[seq_len(i - 2)], L[i - 1] + L[i] + L[i + 1], L[-seq_len(i + 1)])
  }
  if (length(L) > 2) L[2:(length(L) - 1)] else integer(0)
}

# Riesgo de cambio h(d) tras d días en el régimen: normal discretizada con la media y la
# desviación (>= sd_min) de las duraciones completas; acotado en [h_min, h_max]. Sin
# duraciones completas, o si el régimen dura ya mucho más de lo esperado: Markov (1 - p_stay).
.hazard <- function(completas, Dmax, p_stay, sd_min = 3, h_min = 0.005, h_max = 0.5) {
  if (length(completas) == 0) return(rep(1 - p_stay, Dmax))
  Dm <- mean(completas); Ds <- if (length(completas) >= 2) max(sd(completas), sd_min) else 2 * sd_min
  d <- 1:Dmax; sup <- pnorm((d - 0.5 - Dm) / Ds, lower.tail = FALSE)
  haz <- (sup - pnorm((d + 0.5 - Dm) / Ds, lower.tail = FALSE)) / pmax(sup, 1e-12)
  haz <- pmin(pmax(haz, h_min), h_max)
  haz[d > Dm + 4 * Ds] <- 1 - p_stay
  haz
}

# Filtro hacia delante del HSMM (estado = régimen x días en el régimen); P(régimen de mañana)
.hsmm_filtro <- function(f, haz, Dmax) {
  A <- matrix(1 / (2 * Dmax), Dmax, 2)
  for (t in seq_len(nrow(f))) {
    A <- sweep(A, 2, f[t, ], "*"); A <- A / sum(A)
    sw <- A * haz; st <- A * (1 - haz); An <- matrix(0, Dmax, 2)
    An[2:Dmax, ] <- st[1:(Dmax - 1), ]; An[Dmax, ] <- An[Dmax, ] + st[Dmax, ]
    An[1, 1] <- sum(sw[, 2]); An[1, 2] <- sum(sw[, 1])
    A <- An
  }
  p <- colSums(A); p / sum(p)
}

.x3_prediccion <- function(y3, p_stay = 0.97, Dmax = 400) {
  n <- length(y3); y <- y3[2:n]; x <- y3[1:(n - 1)]
  em <- .x3_em(y, x, p_stay)
  haz <- .hazard(.duraciones(em$G), Dmax, p_stay)
  f <- cbind(dnorm(y, em$c0 + em$phi * x, em$sig), dnorm(y, em$c0 - em$phi * x, em$sig)) + 1e-300
  p <- .hsmm_filtro(f, haz, Dmax)
  e <- p[1] - p[2]                                    # E[s_{n+1}]
  P <- matrix(c(p_stay, 1 - p_stay, 1 - p_stay, p_stay), 2, 2)
  pf <- rbind(c(.5, .5), em$filt[-length(y), , drop = FALSE] %*% P)
  list(mu = em$c0 + em$phi * e * y3[n],
       var = em$sig^2 + em$phi^2 * y3[n]^2 * (1 - e^2),        # incluye la incertidumbre de régimen
       res = y - (em$c0 + em$phi * (pf[, 1] - pf[, 2]) * x))  # errores de predicción a un paso
}


## ---- x4-regimenes ----
# X4: AR(1) cuyo coeficiente alterna entre un régimen "alto" (phi ~ 0.47) y uno "bajo"
# (phi ~ 0.06) con duraciones de ~115-125 días (t13, t23-t25). HMM de 2 estados con
# (c_k, phi_k) propios y errores heterocedásticos (pesos GARCH), por EM; probabilidad del
# régimen de mañana con el mismo filtro semi-Markov que X3.
.x4_em <- function(y, x, w, p_stay = 0.99, iters = 40) {
  m <- length(y)
  sm <- as.numeric(stats::filter(y * x, rep(1 / 41, 41), sides = 2)); sm[is.na(sm)] <- mean(y * x)
  G <- cbind(sm > median(sm), sm <= median(sm)) * 0.9 + 0.05
  P <- matrix(c(p_stay, 1 - p_stay, 1 - p_stay, p_stay), 2, 2); Z <- cbind(1, x)
  for (it in 1:iters) {
    B <- sapply(1:2, function(k) { ww <- G[, k] * w; solve(crossprod(Z * ww, Z), crossprod(Z * ww, y)) })
    M <- Z %*% B
    sig <- sqrt(sum(G * (y - M)^2 * w) / m); sd_t <- sig / sqrt(w)
    f <- cbind(dnorm(y, M[, 1], sd_t), dnorm(y, M[, 2], sd_t)) + 1e-300
    filt <- pred <- matrix(0, m, 2); pr <- c(.5, .5)
    for (t in 1:m) { pred[t, ] <- pr; a <- pr * f[t, ]; filt[t, ] <- a / sum(a); pr <- drop(filt[t, ] %*% P) }
    G <- filt
    for (t in (m - 1):1) G[t, ] <- filt[t, ] * drop(P %*% (G[t + 1, ] / pred[t + 1, ]))
    G <- G / rowSums(G)
  }
  if (B[2, 1] < B[2, 2]) { B <- B[, 2:1]; G <- G[, 2:1]; filt <- filt[, 2:1]; f <- f[, 2:1] }  # 1 = phi alto
  list(B = B, G = G, filt = filt, f = f, P = P)
}

.x4_prediccion <- function(y4, h, p_stay = 0.99, Dmax = 500) {
  n <- length(y4); y <- y4[2:n]; x <- y4[1:(n - 1)]; w <- mean(h) / h
  em <- .x4_em(y, x, w, p_stay)
  haz <- .hazard(.duraciones(em$G, min_run = 15), Dmax, p_stay, sd_min = 4, h_min = 0.003)
  p <- .hsmm_filtro(em$f, haz, Dmax)
  mk <- em$B[1, ] + em$B[2, ] * y4[n]; mu <- sum(p * mk)
  pf <- rbind(c(.5, .5), em$filt[-length(y), , drop = FALSE] %*% em$P)
  list(mu = mu, var_reg = sum(p * (mk - mu)^2),
       res = y - rowSums(pf * (cbind(1, x) %*% em$B)))
}


## ---- getPred ----
getPred <- function(X_train, X_test_past = NULL) {
  Y <- rbind(.a_matriz(X_train), .a_matriz(X_test_past)); n <- nrow(Y)
  colnames(Y) <- .activos
  Zf <- cbind(1, Y[1:(n - 1), ]); zf <- c(1, Y[n, ])
  mu <- numeric(5); E <- matrix(NA_real_, n - 1, 5)

  # X1, X2, X5: VAR(1)
  for (j in c(1, 2, 5)) { r <- .mcp(Y[2:n, j], Zf, zf); mu[j] <- r$pred; E[, j] <- r$res }

  # X3: AR(1) con régimen de signo (HSMM)
  r3 <- tryCatch(.x3_prediccion(Y[, 3]), error = function(e) NULL)
  if (is.null(r3) || !all(is.finite(c(r3$mu, r3$var))) || r3$var <= 0) {
    r <- .mcp(Y[2:n, 3], Zf, zf); r3 <- list(mu = r$pred, var = var(r$res), res = r$res)
  }
  mu[3] <- r3$mu; E[, 3] <- r3$res

  # X4: promedio de dos modelos (cada uno con pesos GARCH): AR(1) con phi constante y
  # AR(1) con dos regímenes de phi (HSMM). La combinación protege frente al error de modelo:
  # en simulación pierde muy poco si los regímenes no existen y gana si existen (t30).
  y4 <- Y[2:n, 4]; Z4 <- cbind(1, Y[1:(n - 1), 4]); z4 <- c(1, Y[n, 4])
  r <- .mcp(y4, Z4, z4)
  h <- .garch_filtro(r$res, .garch_ajuste(r$res))
  r4 <- .mcp(y4, Z4, z4, 1 / h[1:(n - 1)])
  r4b <- tryCatch(.x4_prediccion(Y[, 4], h[1:(n - 1)]), error = function(e) NULL)
  if (is.null(r4b) || !all(is.finite(c(r4b$mu, r4b$var_reg)))) r4b <- list(mu = r4$pred, var_reg = 0)
  mu[4] <- 0.5 * r4$pred + 0.5 * r4b$mu
  E[, 4] <- r4$res

  # Covarianza: correlación constante de los residuos; varianzas específicas para X3 y X4
  # (CCC-GARCH: la correlación se estima con los residuos de X4 estandarizados por su GARCH)
  h4 <- .garch_filtro(E[, 4], .garch_ajuste(E[, 4]))
  Est <- E; Est[, 4] <- E[, 4] / sqrt(h4[1:(n - 1)])
  R <- cov2cor(cov(Est)); s <- apply(E, 2, sd)
  s[3] <- sqrt(r3$var)
  s[4] <- sqrt(h4[n] + r4b$var_reg)
  Sigma <- diag(s) %*% R %*% diag(s)
  Sigma <- (Sigma + t(Sigma)) / 2
  dimnames(Sigma) <- list(.activos, .activos)
  list(mu_hat = setNames(mu, .activos), Sigma_hat = Sigma)
}


## ---- optimizacion ----
# QP exacto: min 1/2 w'Qw + q'w  s.a. sum(w) = 1, w >= 0. Se enumeran los 2^n - 1 soportes
# posibles; en cada uno se resuelve el sistema KKT con igualdades y se comprueban la
# factibilidad (w >= 0) y el signo de los multiplicadores de las restricciones activas.
qp_simplex_exacto <- function(Q, q) {
  n <- length(q); Q <- (Q + t(Q)) / 2
  Q <- Q + diag(1e-12 * max(abs(diag(Q)), 1e-12), n)
  mejor <- NULL; fmejor <- Inf
  for (m in 1:(2^n - 1)) {
    S <- which(bitwAnd(m, 2^(0:(n - 1))) > 0); k <- length(S)
    K <- rbind(cbind(Q[S, S, drop = FALSE], 1), c(rep(1, k), 0))
    sol <- tryCatch(solve(K, c(-q[S], 1)), error = function(e) NULL)
    if (is.null(sol)) next
    wS <- sol[1:k]; nu <- sol[k + 1]
    if (any(wS < -1e-12)) next
    w <- numeric(n); w[S] <- wS
    lam <- drop(Q %*% w) + q + nu
    if (k < n && any(lam[-S] < -1e-10)) next
    f <- 0.5 * sum(w * (Q %*% w)) + sum(q * w)
    if (f < fmejor) { fmejor <- f; mejor <- w }
  }
  if (is.null(mejor)) { mejor <- numeric(n); mejor[which.min(q)] <- 1 }
  .limpiar(mejor)
}

.limpiar <- function(w) { w[w < 0] <- 0; w / sum(w) }

# SQP para max U(w) en el símplex: modelo cuadrático (hessiano forzado a definido negativo),
# subproblema resuelto con qp_simplex_exacto y búsqueda lineal de Armijo.
# Si no se dan gradiente/hessiano se usan diferencias centradas sobre U.
sqp_simplex <- function(U, w0, gr = NULL, he = NULL, tol = 1e-11, max_iter = 100, h = 1e-5) {
  n <- length(w0); E <- diag(h, n)
  if (is.null(gr)) gr <- function(w) vapply(1:n, function(i) (U(w + E[, i]) - U(w - E[, i])) / (2 * h), 0)
  if (is.null(he)) he <- function(w) {
    H <- sapply(1:n, function(i) (gr(w + E[, i]) - gr(w - E[, i])) / (2 * h)); (H + t(H)) / 2 }
  w <- w0
  for (k in 1:max_iter) {
    g <- gr(w); H <- -he(w); H <- (H + t(H)) / 2
    ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) <= 1e-10 * max(abs(ev), 1e-12)) H <- H + diag(abs(min(ev)) + 1e-8 * max(abs(ev), 1e-8), n)
    d <- qp_simplex_exacto(H, -g - drop(H %*% w)) - w
    if (max(abs(d)) <= tol) break
    a <- 1; f0 <- U(w); pend <- sum(g * d)
    while (U(w + a * d) < f0 + 1e-4 * a * pend && a > 1e-10) a <- a / 2
    w <- w + a * d
    if (abs(U(w) - f0) <= 1e-15 * max(1, abs(f0))) break
  }
  .limpiar(w)
}


## ---- getAlphaMV ----
# Inciso 1: max m - 30/2 v  <=>  min 1/2 w'(30 Sigma)w - mu'w
getAlphaMV <- function(mu, Sigma) {
  mu <- as.numeric(mu); Sigma <- as.matrix(Sigma)
  qp_simplex_exacto(30 * Sigma, -mu)
}


## ---- getAlphaLog ----
# Inciso 2: max log(1 + m) - 30 v / (2 (1 + m)^2), por SQP con gradiente y hessiano exactos.
getAlphaLog <- function(mu, Sigma) {
  g <- 30; mu <- as.numeric(mu); Sigma <- as.matrix(Sigma); Sigma <- (Sigma + t(Sigma)) / 2
  U <- function(w) { a <- 1 + sum(w * mu); if (a <= 0) return(-Inf)
    log(a) - g * drop(crossprod(w, Sigma %*% w)) / (2 * a^2) }
  gr <- function(w) { a <- 1 + sum(w * mu); Sw <- drop(Sigma %*% w); v <- sum(w * Sw)
    mu / a - g * Sw / a^2 + g * v * mu / a^3 }
  he <- function(w) { a <- 1 + sum(w * mu); Sw <- drop(Sigma %*% w); v <- sum(w * Sw)
    -tcrossprod(mu) / a^2 - g * Sigma / a^2 + 2 * g * (tcrossprod(Sw, mu) + tcrossprod(mu, Sw)) / a^3 -
      3 * g * v * tcrossprod(mu) / a^4 }
  sqp_simplex(U, getAlphaMV(mu, Sigma), gr, he)
}


## ---- utilidadU ----
# Inciso 3: crecimiento logarítmico esperado (criterio de Kelly). Para R con media m y varianza
# v, E[log(1 + R)] ~ log(1 + m) - v / (2 (1 + m)^2) [enunciado, p. 2]. gamma_U = 1 es Kelly puro;
# gamma_U ligeramente mayor (Kelly fraccional) protege frente al error de estimación de mu,
# sobre todo en X4, cuya varianza es ~25 veces la de los demás.
utilidadU <- function(w, mu, Sigma) {
  gamma_U <- 3
  a <- 1 + sum(w * mu)
  if (a <= 0) return(-Inf)
  v <- drop(crossprod(w, Sigma %*% w))
  log(a) - gamma_U * v / (2 * a^2)
}


## ---- getAlphaU ----
# Maximiza utilidadU por SQP (derivadas numéricas sobre utilidadU), desde la cartera MV y
# desde cada vértice del símplex; devuelve la mejor solución encontrada.
getAlphaU <- function(mu, Sigma) {
  mu <- as.numeric(mu); Sigma <- as.matrix(Sigma); Sigma <- (Sigma + t(Sigma)) / 2
  n <- length(mu)
  U <- function(w) utilidadU(w, mu, Sigma)
  inicios <- c(list(getAlphaMV(mu, Sigma), rep(1 / n, n)), lapply(1:n, function(j) diag(n)[j, ]))
  sols <- lapply(inicios, function(w0) sqp_simplex(U, w0))
  sols[[which.max(vapply(sols, U, 0))]]
}
