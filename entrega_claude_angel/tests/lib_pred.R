# Componentes de predicción para los tests (candidatos a la entrega). Solo R base + stats.

# ---------------------------------------------------------------------------
# X3: AR(1) con signo de phi que alterna entre dos regímenes (+phi / -phi).
# 1) EM de un HMM de 2 estados con transición fija (p_stay) para estimar c, phi, sigma
#    y clasificar el pasado (suavizado de Kim / forward-backward).
# 2) Duraciones de los regímenes completos -> riesgo (hazard) de cambio según los días
#    que lleva el régimen actual (modelo semi-Markov, HSMM).
# 3) Filtro hacia delante del HSMM -> probabilidad del régimen de mañana.
# ---------------------------------------------------------------------------
hmm_fb <- function(y, x, c0, phi, sig, p_stay) {
  m <- length(y)
  f <- cbind(dnorm(y, c0 + phi * x, sig), dnorm(y, c0 - phi * x, sig)) + 1e-300
  P <- matrix(c(p_stay, 1 - p_stay, 1 - p_stay, p_stay), 2, 2)
  filt <- pred <- matrix(0, m, 2); pr <- c(.5, .5); ll <- 0
  for (t in 1:m) { pred[t, ] <- pr; a <- pr * f[t, ]; s <- sum(a); ll <- ll + log(s)
    filt[t, ] <- a / s; pr <- drop(filt[t, ] %*% P) }
  G <- filt
  for (t in (m - 1):1) G[t, ] <- filt[t, ] * drop(P %*% (G[t + 1, ] / pred[t + 1, ]))
  G <- G / rowSums(G)
  list(G = G, filt = filt, ll = ll)
}

x3_regimen_em <- function(y, x, p_stay = 0.97, iters = 30) {
  # arranque: |phi| ~ sqrt(autocorrelación de orden 2) (en un AR(1) con signo alternante rho2 = phi^2)
  r2 <- sum(y[-1] * x[-length(x)]) / sum(x^2)
  phi <- sqrt(max(min(r2, 0.95), 0.05)); c0 <- mean(y); sig <- sd(y) * 0.8
  for (it in 1:iters) {
    fb <- hmm_fb(y, x, c0, phi, sig, p_stay)
    w <- c(fb$G[, 1], fb$G[, 2]); Zs <- cbind(1, c(x, -x)); ys <- c(y, y)
    b <- solve(crossprod(Zs * w, Zs), crossprod(Zs * w, ys))
    c0 <- b[1]; phi <- b[2]
    sig <- sqrt(sum(w * (ys - Zs %*% b)^2) / length(y))
  }
  if (phi < 0) { phi <- -phi; fb$G <- fb$G[, 2:1]; fb$filt <- fb$filt[, 2:1] }
  fb <- hmm_fb(y, x, c0, phi, sig, p_stay)
  list(c0 = c0, phi = phi, sig = sig, G = fb$G, filt = fb$filt)
}

# Duraciones de los regímenes completos a partir del camino suavizado.
duraciones <- function(G, min_run = 8) {
  r <- ifelse(G[, 1] >= 0.5, 1, 2)
  rl <- rle(r)
  # fusionar rachas muy cortas (parpadeos) con la anterior
  while (length(rl$lengths) > 1 && any(rl$lengths < min_run)) {
    i <- which(rl$lengths < min_run)[1]
    j <- if (i == 1) 2 else i - 1
    rl$lengths[j] <- rl$lengths[j] + rl$lengths[i]
    rl$lengths <- rl$lengths[-i]; rl$values <- rl$values[-i]
    rl <- rle(inverse.rle(rl))
  }
  L <- rl$lengths
  list(completas = if (length(L) > 2) L[2:(length(L) - 1)] else integer(0),
       actual = L[length(L)], primera = L[1], n_reg = length(L))
}

# Filtro hacia delante del HSMM con hazard h(d); devuelve P(s_{m+1} = +).
hsmm_pred <- function(y, x, c0, phi, sig, haz, Dmax) {
  m <- length(y)
  f <- cbind(dnorm(y, c0 + phi * x, sig), dnorm(y, c0 - phi * x, sig)) + 1e-300
  A <- matrix(1 / (2 * Dmax), Dmax, 2)          # alfa(d, s), d = días en el régimen
  for (t in 1:m) {
    A <- sweep(A, 2, f[t, ], "*"); A <- A / sum(A)
    # transición a t+1
    sw <- A * haz                                 # masa que cambia de régimen
    st <- A * (1 - haz)                           # masa que continúa
    An <- matrix(0, Dmax, 2)
    An[2:Dmax, ] <- st[1:(Dmax - 1), ]; An[Dmax, ] <- An[Dmax, ] + st[Dmax, ]
    An[1, 1] <- sum(sw[, 2]); An[1, 2] <- sum(sw[, 1])
    A <- An
  }
  p <- colSums(A); p[1] / sum(p)
}

x3_predict <- function(y3, sd_min = 3, h_min = 0.005, h_max = 0.5, p_stay = 0.97,
                       usar_calendario = TRUE) {
  n <- length(y3); y <- y3[2:n]; x <- y3[1:(n - 1)]
  em <- x3_regimen_em(y, x, p_stay)
  du <- duraciones(em$G)
  Dmax <- 400
  if (usar_calendario && length(du$completas) >= 1) {
    Dm <- mean(du$completas)
    Ds <- if (length(du$completas) >= 2) max(sd(du$completas), sd_min) else 2 * sd_min
    d <- 1:Dmax
    sup <- pnorm((d - 0.5 - Dm) / Ds, lower.tail = FALSE)
    haz <- (sup - pnorm((d + 0.5 - Dm) / Ds, lower.tail = FALSE)) / pmax(sup, 1e-12)
    haz <- pmin(pmax(haz, h_min), h_max)
    haz[d > Dm + 4 * Ds] <- 1 - p_stay            # régimen más largo de lo esperado: Markov
  } else haz <- rep(1 - p_stay, Dmax)
  pp <- hsmm_pred(y, x, em$c0, em$phi, em$sig, haz, Dmax)
  e <- 2 * pp - 1
  mu <- em$c0 + em$phi * e * y3[n]
  v <- em$sig^2 + em$phi^2 * y3[n]^2 * (1 - e^2)
  # residuos a un paso (filtrados, aproximación Markov) para la covarianza
  pf <- rbind(c(.5, .5), em$filt[-length(y), ] %*% matrix(c(p_stay, 1 - p_stay, 1 - p_stay, p_stay), 2))
  res <- y - (em$c0 + em$phi * (pf[, 1] - pf[, 2]) * x)
  list(mu = mu, var = v, p_mas = pp, res = res, em = em, du = du)
}

# ---------------------------------------------------------------------------
# Utilidades generales
# ---------------------------------------------------------------------------
a_matriz <- function(x) {
  activos <- paste0("X", 1:5)
  if (is.null(x)) return(NULL)
  if (is.data.frame(x) && all(activos %in% names(x))) x <- x[activos]
  x <- as.matrix(x); if (nrow(x) == 0) return(NULL)
  storage.mode(x) <- "double"; x
}

ols_pred <- function(y, Z, z_new, w = NULL) {
  if (is.null(w)) w <- rep(1, length(y))
  b <- solve(crossprod(Z * w, Z), crossprod(Z * w, y))
  list(pred = sum(z_new * b), res = drop(y - Z %*% b), b = b)
}

garch_filter <- function(e, pars) {   # pars = c(omega, alpha, beta); devuelve h_1..h_{m+1}
  m <- length(e); h <- numeric(m + 1); h[1] <- var(e)
  for (t in 1:m) h[t + 1] <- pars[1] + pars[2] * e[t]^2 + pars[3] * h[t]
  h
}
garch_fit <- function(e) {
  v0 <- var(e)
  nll <- function(th) {
    a <- plogis(th[2]) * 0.3; b <- plogis(th[3]) * (0.999 - a); om <- v0 * (1 - a - b)
    h <- garch_filter(e, c(om, a, b))[1:length(e)]
    0.5 * sum(log(h) + e^2 / h)
  }
  o <- optim(c(0, qlogis(0.2), qlogis(0.9)), nll, method = "Nelder-Mead", control = list(maxit = 400))
  a <- plogis(o$par[2]) * 0.3; b <- plogis(o$par[3]) * (0.999 - a)
  c(v0 * (1 - a - b), a, b)
}

# ---------------------------------------------------------------------------
# X4: AR(1) con phi que cambia entre dos valores (régimen alto / bajo), por EM de un HMM
# de 2 estados con regresiones distintas (c_k, phi_k) y varianza común (o ponderada GARCH).
# ---------------------------------------------------------------------------
ms_ar1 <- function(y, x, p_stay = 0.99, iters = 40, w = rep(1, length(y))) {
  m <- length(y)
  # arranque: mitades de la muestra según phi local (producto y*x suavizado)
  sm <- as.numeric(stats::filter(y * x, rep(1 / 41, 41), sides = 2)); sm[is.na(sm)] <- mean(y * x)
  G <- cbind(sm > median(sm), sm <= median(sm)) * 0.9 + 0.05
  P <- matrix(c(p_stay, 1 - p_stay, 1 - p_stay, p_stay), 2, 2)
  for (it in 1:iters) {
    B <- sapply(1:2, function(k) { ww <- G[, k] * w; solve(crossprod(cbind(1, x) * ww, cbind(1, x)), crossprod(cbind(1, x) * ww, y)) })
    M <- cbind(B[1, 1] + B[2, 1] * x, B[1, 2] + B[2, 2] * x)
    sig <- sqrt(sum(G * (y - M)^2 * w) / m)
    sd_t <- sig / sqrt(w)
    f <- cbind(dnorm(y, M[, 1], sd_t), dnorm(y, M[, 2], sd_t)) + 1e-300
    filt <- pred <- matrix(0, m, 2); pr <- c(.5, .5)
    for (t in 1:m) { pred[t, ] <- pr; a <- pr * f[t, ]; filt[t, ] <- a / sum(a); pr <- drop(filt[t, ] %*% P) }
    G <- filt; for (t in (m - 1):1) G[t, ] <- filt[t, ] * drop(P %*% (G[t + 1, ] / pred[t + 1, ]))
    G <- G / rowSums(G)
  }
  list(B = B, sig = sig, filt = filt, G = G, P = P)
}

# ---------------------------------------------------------------------------
# Predictor completo parametrizable
#   x4: "AR1" | "VAR1" | "AR1_rls" (con olvido lam4) | "cero" (media 0) ; pesos GARCH
#   otros (X1, X2, X5): "VAR1" | "AR1"
# ---------------------------------------------------------------------------
pred_v1 <- function(X_train, X_test_past = NULL, x4 = "AR1", otros = "VAR1", lam4 = 0.98,
                    garch4 = TRUE, shrink = 1, calendario = TRUE) {
  Y <- rbind(a_matriz(X_train), a_matriz(X_test_past)); n <- nrow(Y)
  activos <- paste0("X", 1:5); colnames(Y) <- activos
  Zf <- cbind(1, Y[1:(n - 1), ]); zf <- c(1, Y[n, ])
  mu <- numeric(5); E <- matrix(NA, n - 1, 5)
  for (j in c(1, 2, 5)) {
    r <- if (otros == "VAR1") ols_pred(Y[2:n, j], Zf, zf) else ols_pred(Y[2:n, j], Zf[, c(1, j + 1)], zf[c(1, j + 1)])
    mu[j] <- r$pred; E[, j] <- r$res
  }
  r3 <- x3_predict(Y[, 3], usar_calendario = calendario); mu[3] <- r3$mu; E[, 3] <- r3$res
  y4 <- Y[2:n, 4]; Z4 <- cbind(1, Y[1:(n - 1), 4]); z4 <- c(1, Y[n, 4])
  r4 <- ols_pred(y4, Z4, z4)
  gp <- garch_fit(r4$res); h <- garch_filter(r4$res, gp)
  w4 <- if (garch4) 1 / h[1:(n - 1)] else rep(1, n - 1)
  r4 <- switch(x4,
    AR1 = ols_pred(y4, Z4, z4, w4),
    VAR1 = ols_pred(y4, Zf, zf, w4),
    AR1_rls = ols_pred(y4, Z4, z4, w4 * lam4^((n - 2):0)),
    cero = list(pred = 0, res = y4))
  mu[4] <- r4$pred; E[, 4] <- r4$res
  mu <- mu * shrink
  # covarianza: correlación constante de residuos, varianzas: X4 GARCH, X3 predictiva HSMM
  E <- E[complete.cases(E), , drop = FALSE]
  S <- cov(E); R <- cov2cor(S); s <- sqrt(diag(S))
  s[3] <- sqrt(r3$var)
  gp4 <- garch_fit(E[, 4]); s[4] <- sqrt(garch_filter(E[, 4], gp4)[nrow(E) + 1])
  Sigma <- diag(s) %*% R %*% diag(s); Sigma <- (Sigma + t(Sigma)) / 2
  dimnames(Sigma) <- list(activos, activos)
  list(mu_hat = setNames(mu, activos), Sigma_hat = Sigma)
}

# ---------------------------------------------------------------------------
# X4: HSMM de 2 regímenes con (c_k, phi_k) propios y errores GARCH (pesos 1/h).
# ---------------------------------------------------------------------------
hsmm_pred_gen <- function(fmat, haz, Dmax) {   # fmat: m x 2 verosimilitudes; devuelve P(reg_{m+1})
  m <- nrow(fmat); A <- matrix(1 / (2 * Dmax), Dmax, 2)
  for (t in 1:m) {
    A <- sweep(A, 2, fmat[t, ], "*"); A <- A / sum(A)
    sw <- A * haz; st <- A * (1 - haz); An <- matrix(0, Dmax, 2)
    An[2:Dmax, ] <- st[1:(Dmax - 1), ]; An[Dmax, ] <- An[Dmax, ] + st[Dmax, ]
    An[1, 1] <- sum(sw[, 2]); An[1, 2] <- sum(sw[, 1]); A <- An
  }
  p <- colSums(A); p / sum(p)
}
hazard_dur <- function(completas, Dmax, p_stay, sd_min = 4, h_min = 0.003, h_max = 0.5) {
  if (length(completas) == 0) return(rep(1 - p_stay, Dmax))
  Dm <- mean(completas); Ds <- if (length(completas) >= 2) max(sd(completas), sd_min) else 2 * sd_min
  d <- 1:Dmax; sup <- pnorm((d - 0.5 - Dm) / Ds, lower.tail = FALSE)
  haz <- (sup - pnorm((d + 0.5 - Dm) / Ds, lower.tail = FALSE)) / pmax(sup, 1e-12)
  haz <- pmin(pmax(haz, h_min), h_max); haz[d > Dm + 4 * Ds] <- 1 - p_stay; haz
}
x4_predict <- function(Y, p_stay = 0.99, min_run = 15, calendario = TRUE, iters = 40) {
  n <- nrow(Y); y <- Y[2:n, 4]; x <- Y[1:(n - 1), 4]; m <- length(y)
  r <- ols_pred(y, cbind(1, x), c(1, Y[n, 4])); gp <- garch_fit(r$res); hh <- garch_filter(r$res, gp)
  h <- hh[1:m]; h_next <- hh[m + 1]; w <- mean(h) / h
  ms <- ms_ar1(y, x, p_stay = p_stay, iters = iters, w = w)
  if (ms$B[2, 1] < ms$B[2, 2]) { ms$B <- ms$B[, 2:1]; ms$G <- ms$G[, 2:1]; ms$filt <- ms$filt[, 2:1] }  # 1 = phi alto
  du <- duraciones(ms$G, min_run)
  Dmax <- 500
  haz <- if (calendario) hazard_dur(du$completas, Dmax, p_stay) else rep(1 - p_stay, Dmax)
  M <- cbind(ms$B[1, 1] + ms$B[2, 1] * x, ms$B[1, 2] + ms$B[2, 2] * x)
  sd_t <- ms$sig / sqrt(w)
  f <- cbind(dnorm(y, M[, 1], sd_t), dnorm(y, M[, 2], sd_t)) + 1e-300
  pn <- hsmm_pred_gen(f, haz, Dmax)
  mk <- ms$B[1, ] + ms$B[2, ] * Y[n, 4]; mu <- sum(pn * mk)
  pf <- rbind(c(.5, .5), ms$filt[-m, ] %*% ms$P)
  res <- y - rowSums(pf * M)
  list(mu = mu, var = h_next + sum(pn * (mk - mu)^2), p_alto = pn[1], res = res, B = ms$B, du = du, h_next = h_next)
}

# Predictor v2: como v1 pero X4 con HSMM de 2 regímenes de phi (x4_predict)
pred_v2 <- function(X_train, X_test_past = NULL, x4_cal = TRUE, otros = "VAR1") {
  Y <- rbind(a_matriz(X_train), a_matriz(X_test_past)); n <- nrow(Y)
  activos <- paste0("X", 1:5); colnames(Y) <- activos
  Zf <- cbind(1, Y[1:(n - 1), ]); zf <- c(1, Y[n, ])
  mu <- numeric(5); E <- matrix(NA, n - 1, 5)
  for (j in c(1, 2, 5)) {
    r <- if (otros == "VAR1") ols_pred(Y[2:n, j], Zf, zf) else ols_pred(Y[2:n, j], Zf[, c(1, j + 1)], zf[c(1, j + 1)])
    mu[j] <- r$pred; E[, j] <- r$res }
  r3 <- x3_predict(Y[, 3]); mu[3] <- r3$mu; E[, 3] <- r3$res
  r4 <- x4_predict(Y, calendario = x4_cal); mu[4] <- r4$mu; E[, 4] <- r4$res
  S <- cov(E); R <- cov2cor(S); s <- sqrt(diag(S)); s[3] <- sqrt(r3$var); s[4] <- sqrt(r4$var)
  Sigma <- diag(s) %*% R %*% diag(s); Sigma <- (Sigma + t(Sigma)) / 2; dimnames(Sigma) <- list(activos, activos)
  list(mu_hat = setNames(mu, activos), Sigma_hat = Sigma)
}

# Predictor mixto: media de X4 = promedio de AR(1)-GARCH (v1) y HSMM (v2); varianza = la mayor
pred_mix <- function(X_train, X_test_past = NULL, peso_hsmm = 0.5) {
  a <- pred_v1(X_train, X_test_past); b <- pred_v2(X_train, X_test_past)
  mu <- a$mu_hat; mu[4] <- (1 - peso_hsmm) * a$mu_hat[4] + peso_hsmm * b$mu_hat[4]
  S <- a$Sigma_hat; s4 <- sqrt(max(a$Sigma_hat[4, 4], b$Sigma_hat[4, 4])) / sqrt(a$Sigma_hat[4, 4])
  S[4, ] <- S[4, ] * s4; S[, 4] <- S[, 4] * s4
  list(mu_hat = mu, Sigma_hat = S)
}
