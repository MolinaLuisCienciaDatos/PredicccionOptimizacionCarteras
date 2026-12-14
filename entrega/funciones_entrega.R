# =============================================================================
# Proyecto: predicción y optimización de carteras
# Estadística y Optimización · Máster en Ciencia de Datos · 2026-2027
#
# Fichero de entrega. Funciones requeridas [enunciado, p. 2]:
#   getPred(X_train, X_test_past = NULL) -> list(mu_hat, Sigma_hat)
#   getAlphaMV(mu, Sigma), getAlphaLog(mu, Sigma)
#   utilidadU(w, mu, Sigma), getAlphaU(mu, Sigma)
# Solo usa R base y 'stats'. La justificación de cada decisión está en
# hoja_de_ruta.Rmd; los comentarios '## ---- nombre ----' marcan los bloques
# que ese documento muestra y explica.
# =============================================================================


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
    mu_eq  <- sol[n + seq_len(r)]
    lambda <- sol[n + r + seq_along(W)]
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
# Inciso 1: max U_MV con gamma = 30  <=>  QP con Q = 30 Sigma, q = -mu.
getAlphaMV <- function(mu, Sigma) {
  gamma <- 30
  mu    <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  n     <- length(mu)
  Q     <- gamma * (Sigma + t(Sigma)) / 2
  Q     <- Q + diag(1e-12 * max(diag(Q)), n)   # salvaguarda si Sigma es singular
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


## ---- getAlphaLog ----
# Inciso 2: max U_Log con gamma = 30, por SQP con hessiano exacto.
# Punto inicial: la solución MV, casi óptima para Log (Paso 1, apartado 1.10).
getAlphaLog <- function(mu, Sigma) {
  gamma <- 30
  mu    <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  Sigma <- (Sigma + t(Sigma)) / 2
  f  <- function(w) -U_log(w, mu, Sigma, gamma)
  gr <- function(w) -grad_U_log(w, mu, Sigma, gamma)
  he <- function(w) -hess_U_log(w, mu, Sigma, gamma)
  sqp_simplex(f, gr, he, w0 = getAlphaMV(mu, Sigma))$w
}


## ---- getPred ----
# Predicción a un paso de la media y la covarianza condicionales (pasos 4-7).
#  * Media: VAR(1) por mínimos cuadrados [ST, diap. 113], salvo X3:
#    AR(2) con el coeficiente de retardo 1 estimado localmente con pesos
#    exponenciales (lambda_X3), porque su signo cambia por tramos.
#  * Covarianza: correlación constante de las innovaciones; varianzas
#    constantes salvo X4, cuya varianza se actualiza por suavizado
#    exponencial de los residuos al cuadrado (lambda_X4).
# Parámetros elegidos en validación (Paso 8).
# X4 y X5: se probaron nivel local para la media, otras lambda, ventanas
# móviles y GARCH para la varianza de X4; ninguno supera la regla A/B ni
# mejora las carteras (ver informe, sección 3).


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

# AR(2) de X3 con phi1 local: phi2 y constante globales (MCO); phi1 por
# mínimos cuadrados ponderados con pesos lambda^(antigüedad), en forma
# recursiva:  num_s = lambda num_{s-1} + y~_s x_{s-1},
#             den_s = lambda den_{s-1} + x_{s-1}^2,   phi1_s = num_s / den_s.
# Los residuos son errores de predicción a un paso (con el phi1 disponible en
# cada fecha); las n_inicio primeras fechas se descartan (arranque).
ajustar_X3_local <- function(y, lambda = 0.93, n_inicio = 20) {
  n  <- length(y)
  Z  <- cbind(1, y[2:(n - 1)], y[1:(n - 2)])
  yy <- y[3:n]
  b  <- solve(crossprod(Z), crossprod(Z, yy))      # (c, phi1 global, phi2)
  y_aj <- yy - b[1] - b[3] * y[1:(n - 2)]          # parte no explicada por c y phi2
  x1   <- y[2:(n - 1)]
  m    <- length(x1)
  num <- 0; den <- 0
  res <- rep(NA_real_, m)
  for (s in 1:m) {
    if (den > 0) res[s] <- y_aj[s] - (num / den) * x1[s]   # error a un paso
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
  s2 <- mean(e^2)
  for (x in e) s2 <- lambda * s2 + (1 - lambda) * x^2
  s2
}

# Versión parametrizada (se usa para elegir p, lambda_X3 y lambda_X4).
# lambda_X3 = NA: X3 con el VAR común; lambda_X4 = NA: varianza de X4 constante.
prediccion_cartera <- function(X_train, X_test_past = NULL, p = 1,
                               lambda_X3 = 0.93, lambda_X4 = 0.95) {
  activos <- paste0("X", 1:5)
  a_matriz <- function(x) {
    if (is.null(x)) return(NULL)
    if (is.data.frame(x) && all(activos %in% names(x))) x <- x[activos]
    x <- as.matrix(x)
    if (nrow(x) == 0) return(NULL)
    storage.mode(x) <- "double"
    x
  }
  Y <- rbind(a_matriz(X_train), a_matriz(X_test_past))
  colnames(Y) <- activos

  # Media
  modelo <- ajustar_VAR(Y, p)
  E      <- modelo$residuos
  mu     <- modelo$pred
  if (!is.na(lambda_X3)) {
    x3 <- ajustar_X3_local(Y[, 3], lambda_X3)
    mu[3]  <- x3$pred
    k <- min(nrow(E), length(x3$residuos))          # alinear por el final
    E[(nrow(E) - k + 1):nrow(E), 3] <- tail(x3$residuos, k)
    E <- E[stats::complete.cases(E), , drop = FALSE] # quitar el arranque
  }

  # Covarianza: correlación constante de las innovaciones (divisor n)
  Ec <- sweep(E, 2, colMeans(E))
  S  <- crossprod(Ec) / nrow(Ec)
  R  <- cov2cor(S)
  s  <- sqrt(diag(S))
  if (!is.na(lambda_X4)) s[4] <- sqrt(suavizar_varianza(E[, 4], lambda_X4))
  Sigma <- diag(s) %*% R %*% diag(s)
  Sigma <- (Sigma + t(Sigma)) / 2
  dimnames(Sigma) <- list(activos, activos)

  list(mu_hat = setNames(as.numeric(mu), activos), Sigma_hat = Sigma)
}

# Función de entrega: parámetros fijados tras la validación (Paso 8)
getPred <- function(X_train, X_test_past = NULL) {
  prediccion_cartera(X_train, X_test_past, p = 1,
                     lambda_X3 = 0.93, lambda_X4 = 0.95)
}


## ---- utilidadU ----
# Inciso 3: utilidad logarítmica penalizada con aversión gamma_U elegida en
# validación. gamma_U = 1 es la aproximación de E[log(1 + R)] [enunciado, p. 2];
# un gamma_U mayor protege frente a errores en la predicción de mu.
utilidadU <- function(w, mu, Sigma) {
  gamma_U <- 50
  a <- 1 + sum(w * mu)
  if (a <= 0) return(-Inf)
  v <- drop(crossprod(w, Sigma %*% w))
  log(a) - gamma_U * v / (2 * a^2)
}


## ---- getAlphaU ----
# Maximiza utilidadU por SQP. Gradiente y hessiano por diferencias centradas,
# para que getAlphaU optimice exactamente la función utilidadU definida arriba.
getAlphaU <- function(mu, Sigma) {
  mu    <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  Sigma <- (Sigma + t(Sigma)) / 2
  n <- length(mu)
  f <- function(w) -utilidadU(w, mu, Sigma)
  h <- 1e-5
  E <- diag(h, n)
  gr <- function(w) vapply(1:n, function(i) (f(w + E[, i]) - f(w - E[, i])) / (2 * h), 0)
  he <- function(w) {
    H <- sapply(1:n, function(i) (gr(w + E[, i]) - gr(w - E[, i])) / (2 * h))
    (H + t(H)) / 2
  }
  sqp_simplex(f, gr, he, w0 = getAlphaMV(mu, Sigma), tol = 1e-10)$w
}
