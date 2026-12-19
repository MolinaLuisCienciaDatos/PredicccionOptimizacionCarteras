# Test 38: robustez de la entrega.
# (1) getAlphaMV frente a quadprog::solve.QP en 2000 casos aleatorios.
# (2) getAlphaLog y getAlphaU: KKT aproximado (ningún vértice/dirección factible mejora) en casos aleatorios.
# (3) Entradas: data.frame con columnas extra, matriz sin nombres, X_test_past NULL / 0 filas, entrenamiento corto.
# (4) Tiempo de una llamada con 497 filas y estado del modelo al empezar la prueba real (t = 379).
source("eval_funcs.R"); source("funciones_entrega.R")
suppressMessages(library(quadprog))
set.seed(3); err <- 0
for (i in 1:2000) {
  A <- matrix(rnorm(25), 5) * runif(1, 0.001, 0.05); S <- crossprod(A) + diag(runif(5, 1e-6, 1e-4))
  mu <- rnorm(5, 0, runif(1, 0.001, 0.02))
  w1 <- getAlphaMV(mu, S)
  q <- solve.QP(30 * S, mu, cbind(rep(1, 5), diag(5)), c(1, rep(0, 5)), meq = 1)$solution
  err <- max(err, abs(Umv(w1, mu, S) - Umv(pmax(q, 0) / sum(pmax(q, 0)), mu, S)))
}
cat("(1) Máx. diferencia de utilidad MV frente a quadprog:", signif(err, 3), "\n")
viol <- c(log = 0, U = 0)
for (i in 1:300) {
  A <- matrix(rnorm(25), 5) * runif(1, 0.001, 0.05); S <- crossprod(A) + diag(runif(5, 1e-6, 1e-4)); mu <- rnorm(5, 0, 0.01)
  wl <- getAlphaLog(mu, S); wu <- getAlphaU(mu, S)
  stopifnot(getChecks(wl), getChecks(wu))
  cand <- c(lapply(1:5, function(j) diag(5)[j, ]), replicate(50, { z <- rexp(5); z / sum(z) }, simplify = FALSE))
  for (w in cand) for (a in c(1e-3, 1e-2)) {
    viol["log"] <- max(viol["log"], Ulog((1 - a) * wl + a * w, mu, S) - Ulog(wl, mu, S))
    viol["U"] <- max(viol["U"], utilidadU((1 - a) * wu + a * w, mu, S) - utilidadU(wu, mu, S)) }
}
cat("(2) Mejora máxima encontrada alrededor del óptimo (debe ser ~0): Log", signif(viol["log"], 3), " U", signif(viol["U"], 3), "\n")
datos <- read.csv("datos/stock_returns_train.csv")
p1 <- getPred(datos[1:300, ], NULL)
p2 <- getPred(as.matrix(datos[1:300, 3:7]), datos[0, 3:7])
p3 <- getPred(unname(as.matrix(datos[1:250, 3:7])), unname(as.matrix(datos[251:300, 3:7])))
cat("(3) Coinciden data.frame / matriz / partido:", isTRUE(all.equal(p1, p2)), isTRUE(all.equal(unname(p1$mu_hat), unname(p3$mu_hat))), "\n")
for (nn in c(40, 80, 138)) { p <- getPred(datos[1:nn, 3:7]); .eval_moments(p$mu_hat, p$Sigma_hat)
  cat(sprintf("    entrenamiento de %d filas: OK, mu = %s\n", nn, paste(sprintf("%.4f", p$mu_hat), collapse = " "))) }
Xb <- rbind(as.matrix(datos[, 3:7]), as.matrix(datos[260:378, 3:7]))   # 497 filas (relleno para medir tiempo)
cat("(4) Tiempo con 497 filas:", system.time(getPred(Xb[1:378, ], Xb[379:497, ]))["elapsed"], "s\n")
Y <- as.matrix(datos[, 3:7]); n <- nrow(Y)
r3 <- .x3_prediccion(Y[, 3]); em3 <- .x3_em(Y[2:n, 3], Y[1:(n - 1), 3]); d3 <- .duraciones(em3$prob_suavizadas)
cat(sprintf("    X3 al empezar la prueba: phi=%.3f, duraciones completas=%s, E[s]=%.3f\n", em3$phi, paste(d3, collapse = ","), (r3$media - em3$intercepto) / (em3$phi * Y[n, 3])))
y4 <- Y[, 4]; r <- .mcp(y4[-1], cbind(1, y4[-n]), c(1, y4[n])); h <- .garch_filtro(r$residuos, .garch_ajuste(r$residuos))
em4 <- .x4_em(y4[-1], y4[-n], mean(h[1:(n - 1)]) / h[1:(n - 1)])
cat("    X4: phi por régimen (alto, bajo) =", round(em4$coeficientes[2, ], 3), " duraciones completas =", .duraciones(em4$prob_suavizadas, 15), "\n")
p <- getPred(datos[, 3:7]); cat("    Predicción para el día 379: mu =", round(p$mu_hat, 4), " sd =", round(sqrt(diag(p$Sigma_hat)), 4), "\n")
cat("    Pesos día 379: MV", round(getAlphaMV(p$mu_hat, p$Sigma_hat), 3), "| Log", round(getAlphaLog(p$mu_hat, p$Sigma_hat), 3), "| U", round(getAlphaU(p$mu_hat, p$Sigma_hat), 3), "\n")
