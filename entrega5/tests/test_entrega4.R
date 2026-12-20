# Ejecutar desde la raíz del repositorio.
source("entrega5/funciones_entrega.R", chdir = TRUE)
source("source/eval_funcs.R")

stopifnot(suavizar_producto_covarianza(c(1, 2, -1), c(2, -1, 3), 0.5) == -1.5,
          suavizar_varianza(c(2, 1, -2), 0.5) == 3.25)

# Una actualización extrema acopla X1 y X4 demasiado: el ajuste debe reducirla
# sin tocar el subbloque que no involucra a X4.
base <- diag(5L)
x <- c(-1, 1, -1, 1)
E <- cbind(10 * x, 0, 0, x, 0)
ajuste <- construir_covarianza_ewma_x4(base, E, lambda = 0.5)
no_x4 <- c(1L, 2L, 3L, 5L)
stopifnot(identical(ajuste$Sigma[no_x4, no_x4], base[no_x4, no_x4]),
          identical(ajuste$Sigma, t(ajuste$Sigma)),
          ajuste$Sigma[1L, 4L] > 0, ajuste$Sigma[1L, 4L] < 1,
          min(eigen(ajuste$Sigma, symmetric = TRUE, only.values = TRUE)$values) > 0)

# Sharpe tiene un máximo analítico en el tope: el 5 % restante se reparte
# por igual para minimizar su aportación al riesgo.
Sigma <- diag(5L)
mu <- c(0.1, 0, 0, 0, 0)
w <- getAlpha(mu, Sigma, getAlphaU)
stopifnot(isTRUE(all.equal(w, c(0.95, rep(0.0125, 4L)))),
          isTRUE(all.equal(utilidadU(w, mu, Sigma), 0.095 / sqrt(sum(w^2)))),
          isTRUE(all.equal(getAlpha(rep(0.1, 5L), Sigma, getAlphaU), rep(0.2, 5L))),
          isTRUE(all.equal(sort(getAlpha(rep(-0.1, 5L), Sigma, getAlphaU)),
                           c(0, 0, 0, 0.05, 0.95))))
# El evaluador también admite matrices semidefinidas; el criterio debe ser
# finito y dar preferencia al activo de media positiva y varianza nula.
singular <- diag(c(0, 1, 1, 1, 1))
w <- getAlpha(mu, singular, getAlphaU)
stopifnot(isTRUE(all.equal(w, c(0.95, rep(0.0125, 4L)))),
          is.finite(utilidadU(w, mu, singular)))
# Con una única dirección de riesgo, los dos incisos fijos pueden evitarla
# por completo. Las unidades no deben afectar a la factibilidad del KKT.
for (varianza in c(1e-6, 1e-10)) {
  singular <- diag(c(varianza, 0, 0, 0, 0))
  for (optimizador in list(getAlphaMV, getAlphaLog)) {
    stopifnot(getAlpha(rep(0, 5L), singular, optimizador)[1L] < 1e-8)
  }
}
stopifnot(identical(utilidadU(c(1, 0, 0, 0, 0), mu, Sigma), -Inf))
cat("EWMA, covarianzas semidefinidas y Sharpe al 95 % verificados con el evaluador oficial.\n")
