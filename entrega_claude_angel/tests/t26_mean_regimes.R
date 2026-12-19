# Test 26: ¿regímenes en la MEDIA (intercepto) de X1, X2, X5 (y X4)? HMM de 2 estados
# y = c_k + phi*x + e (phi común), EM con p_stay = 0.99. Razón de verosimilitudes frente a
# AR(1) sin cambios; nula por bootstrap paramétrico (AR(1) gaussiano, 30 réplicas).
source("tests/harness.R")
X <- XALL; n <- nrow(X)
em_mean <- function(y, x, p_stay = 0.99, iters = 60) {
  m <- length(y); f0 <- lm.fit(cbind(1, x), y); sig <- sd(f0$residuals); phi <- f0$coefficients[2]
  cc <- f0$coefficients[1] + c(-1, 1) * sig * 0.3
  P <- matrix(c(p_stay, 1 - p_stay, 1 - p_stay, p_stay), 2)
  for (it in 1:iters) {
    f <- cbind(dnorm(y, cc[1] + phi * x, sig), dnorm(y, cc[2] + phi * x, sig)) + 1e-300
    filt <- pred <- matrix(0, m, 2); pr <- c(.5, .5); ll <- 0
    for (t in 1:m) { pred[t, ] <- pr; a <- pr * f[t, ]; ll <- ll + log(sum(a)); filt[t, ] <- a / sum(a); pr <- drop(filt[t, ] %*% P) }
    G <- filt; for (t in (m - 1):1) G[t, ] <- filt[t, ] * drop(P %*% (G[t + 1, ] / pred[t + 1, ])); G <- G / rowSums(G)
    D <- rbind(cbind(1, 0, x), cbind(0, 1, x)); ww <- c(G[, 1], G[, 2]); yy <- c(y, y)
    b <- solve(crossprod(D * ww, D), crossprod(D * ww, yy)); cc <- b[1:2]; phi <- b[3]
    sig <- sqrt(sum(ww * (yy - D %*% b)^2) / m)
  }
  ll0 <- sum(dnorm(f0$residuals, 0, sqrt(mean(f0$residuals^2)), log = TRUE))
  list(LR = 2 * (ll - ll0), cc = cc, phi = phi, G = G)
}
set.seed(7)
for (j in c(5, 1, 2, 4)) {
  y <- X[2:n, j]; x <- X[1:(n - 1), j]; o <- em_mean(y, x)
  f0 <- lm(y ~ x); nul <- replicate(30, { z <- numeric(n); e <- rnorm(n, 0, sd(resid(f0)))
    for (t in 2:n) z[t] <- coef(f0)[1] + coef(f0)[2] * z[t - 1] + e[t]; em_mean(z[2:n], z[1:(n - 1)], iters = 30)$LR })
  rl <- rle(ifelse(o$G[, 1] > .5, 1, 2))
  cat(sprintf("X%d: LR=%.2f  nula media=%.2f p95=%.2f p=%.2f | c=%s phi=%.2f | rachas: %s\n", j, o$LR, mean(nul), quantile(nul, .95),
              mean(nul >= o$LR), paste(round(o$cc, 4), collapse = "/"), o$phi, paste(rl$lengths, collapse = ",")))
}
