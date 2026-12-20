# =============================================================================
# 06_cifras.R — Cifras citadas en el texto del informe (se guardan en
# cache/cifras.txt) y tablas en LaTeX (figuras/tabla_*.tex).
# =============================================================================
source("00_comun.R")
r <- readRDS(file.path(dir_cache, "resultados.rds"))
X <- Y[1:n_aj, ]; nX <- nrow(X)
sink(file.path(dir_cache, "cifras.txt"), split = TRUE)

cat("== Exploratorio (ajuste 1-258) ==\n")
cat("Ljung-Box (10 retardos), p:\n")
print(signif(sapply(activos, function(a) Box.test(X[, a], lag = 10, type = "Ljung-Box")$p.value), 3))
dia <- factor(format(as.Date(datos$fecha[1:n_aj]), "%u"))
cat("ANOVA de Welch por día de la semana, p:\n")
print(round(sapply(activos, function(a) oneway.test(X[, a] ~ dia)$p.value), 3))
curt <- function(x) { m2 <- mean((x - mean(x))^2); mean((x - mean(x))^4) / m2^2 - 3 }
cat("Curtosis en exceso:\n"); print(round(apply(X, 2, curt), 2))
cat("Obs. con |z| > 3 (esperado normal: ", round(nX * 2 * pnorm(-3), 2), "):\n")
print(colSums(abs(scale(X)) > 3))
cat("Correlación contemporánea:\n"); print(round(cor(X), 2))
cat("Autocorrelación orden 1:\n"); print(round(diag(cor(X[-1, ], X[-nX, ])), 2))
Z1 <- cbind(1, X[2:(nX - 1), ]); Z2 <- cbind(Z1, X[1:(nX - 2), ]); Yt <- X[3:nX, ]
contraste_F <- function(Zr, Zu, y) {
  rr <- sum(lm.fit(Zr, y)$residuals^2); ru <- sum(lm.fit(Zu, y)$residuals^2)
  q <- ncol(Zu) - ncol(Zr); gl <- length(y) - ncol(Zu); Fv <- ((rr - ru) / q) / (ru / gl)
  c(F = Fv, p = pf(Fv, q, gl, lower.tail = FALSE))
}
cat("F de añadir el retardo 2 al VAR(1), por ecuación:\n")
print(round(sapply(1:5, function(j) contraste_F(Z1, Z2, Yt[, j])), 4))
cat("F de los retardos cruzados (VAR(1) frente a AR(1)), por ecuación:\n")
print(round(sapply(1:5, function(j) contraste_F(cbind(1, X[2:(nX - 1), j]), Z1, Yt[, j])), 4))
cat("Orden del VAR (AIC/BIC, muestra común):\n"); print(r$orden_var)
vol40 <- sapply(activos, function(a) ventana_movil(Y[, a], 40, sd))
cat("Volatilidad móvil 40 (%), rango en ajuste y valor final:\n")
print(round(100 * rbind(min_aj = apply(vol40[40:n_aj, ], 2, min),
                        max_aj = apply(vol40[40:n_aj, ], 2, max),
                        fin_aj = vol40[n_aj, ], fin = vol40[378, ]), 2))
rho40 <- sapply(activos, function(a) ventana_movil(Y[, a], 40, function(z) cor(z[-1], z[-length(z)])))
cat("Autocorrelación móvil 40: rango y media (ajuste):\n")
print(round(rbind(apply(rho40[40:n_aj, ], 2, range), media = colMeans(rho40[40:n_aj, ])), 2))

cat("\n== VAR(1) frente a AR(1) en validación (RMSE %, mismo esquema a un paso) ==\n")
pr <- t(vapply(dias_val, function(t) {
  H <- Y[seq_len(t - 1L), ]
  ar <- sapply(1:5, function(j) {
    z <- cbind(1, H[-nrow(H), j]); b <- solve(crossprod(z), crossprod(z, H[-1, j]))
    b[1] + b[2] * H[nrow(H), j] })
  c(ajustar_VAR(H)$pred, ar)
}, numeric(10)))
obs <- Y[dias_val, ]
rm_var <- sqrt(colMeans((pr[, 1:5] - obs)^2)); rm_ar <- sqrt(colMeans((pr[, 6:10] - obs)^2))
print(round(100 * rbind(VAR1 = rm_var, AR1 = rm_ar, dif_rel = rm_var / rm_ar - 1), 3))

cat("\n== X3: regímenes ==\n")
for (k in c("x3_ajuste", "x3_total")) {
  a <- r[[k]]; cat(k, ": phi =", round(a$fit$B[4, ], 3), " const =", signif(a$fit$B[1, ], 3),
                   " P diag =", round(diag(a$fit$P), 4), " dur =", a$dur,
                   " inicio (sesión) =", a$dia[a$ini], "\n")
}
cat("RMSE X3 (%):\n"); print(round(100 * r$rmse_x3, 3))

cat("\n== Covarianza X4 ==\n")
print(r$val$calibracion[c("lambda_var_X4", "lambda_cov_X4", "regla")])
print(r$val$calibracion$candidatos)
cat("NLL calibración: base", r$perfil$nll_base, " EWMA", min(r$perfil$perfil$nll), "\n")
cat("alpha (control PD) en validación: min", min(r$cov_x4[, "alpha"]), "\n")
cat("NLL media validación base / EWMA:", colMeans(r$cov_x4[, c("nll_base", "nll_ewma")]), "\n")
tr <- r$trayectoria_x4
cat("sigma EWMA X4 (%): inicio", 100 * tr$sigma_ewma[1], " fin ajuste", 100 * tr$sigma_ewma[n_aj - 1],
    " min", 100 * min(tr$sigma_ewma), " fin", 100 * tail(tr$sigma_ewma, 1),
    " constante", 100 * tr$sigma_const[1], "\n")

cat("\n== Carteras en validación ==\n")
print(round(r$val$resumen, 4))
cat("Máx. diferencia de pesos MV-Log:", max(abs(r$val$pesos$MV - r$val$pesos$Log)), "\n")
cat("Peso medio en X4:\n"); print(round(sapply(r$val$pesos, function(w) mean(w[, 4])), 4))
cat("Rendimiento de X4 en validación (acumulado):", prod(1 + Y[dias_val, 4]) - 1, "\n")
cat("Nº medio de activos con peso > 1 %:\n"); print(sapply(r$val$pesos, function(w) mean(rowSums(w > 0.01))))
cat("Media diaria prevista media (cartera MV):",
    mean(rowSums(r$val$pesos$MV * r$val$pred$mu_hat)), "\n")
cat("Criterios inciso 3:\n"); print(r$crit_val)
sink()

# ---- Tablas LaTeX -----------------------------------------------------------
m <- r$val$metricas
reduccion <- 1 - (m$RMSE / m$RMSE_media_train)^2
filas <- sprintf("%s & %s & %s & %s & %s \\\\", m$activo, num(100 * m$RMSE, 2),
                 num(100 * m$RMSE_media_train, 2), num(100 * reduccion, 0),
                 num(100 * m$cobertura_95, 1))
writeLines(c("\\begin{tabular}{@{}lrrrr@{}}", "\\toprule",
             "Activo & RMSE & RMSE media & Reducción & Cobertura \\\\",
             " & modelo (\\%) & histórica (\\%) & error$^2$ (\\%) & 95\\,\\% (\\%) \\\\",
             "\\midrule", filas, "\\bottomrule", "\\end{tabular}"),
           file.path(dir_figuras, "tabla_prediccion.tex"))

s <- r$val$resumen
orden <- c("MV", "Log", "RENT", "Pesos iguales")
filas <- sprintf("%s & %s & %s & %s & %s \\\\", orden,
                 num(100 * s[orden, "rendimiento_acumulado"], 1),
                 num(100 * s[orden, "media"], 2), num(100 * s[orden, "desviacion"], 2),
                 num(100 * s[orden, "max_drawdown"], 1))
writeLines(c("\\begin{tabular}{@{}lrrrr@{}}", "\\toprule",
             "Cartera & Rentab. & Media & Volat. & Caída \\\\",
             " & acum. (\\%) & diaria (\\%) & diaria (\\%) & máx. (\\%) \\\\",
             "\\midrule", filas, "\\bottomrule", "\\end{tabular}"),
           file.path(dir_figuras, "tabla_carteras.tex"))
message("Tablas y cifras guardadas.")
