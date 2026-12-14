# Plantilla mínima: media y covarianza históricas, con pesos iguales.

#' Predice con la media y la covarianza históricas del entrenamiento.
#' @param X_train Tabla o matriz con las cinco columnas nombradas X1 a X5.
#' @param X_test_past Observaciones anteriores del bloque de prueba; esta plantilla no las usa.
#' @return Lista con mu_hat (cinco medias) y Sigma_hat (matriz 5 × 5).
getPred <- function(X_train, X_test_past = NULL) {
  activos <- paste0("X", 1:5)
  train <- as.matrix(X_train[, activos, drop = FALSE])
  list(mu_hat = colMeans(train), Sigma_hat = stats::cov(train))
}


#' Método de conjunto activo (Tema 10, diap. 15-23) para el problema cuadrático
#'   min f(w) = 1/2 w' Q w + q' w   s.a.  sum(w) = 1,  w >= 0.
#' Q debe ser definida positiva (problema estrictamente convexo: óptimo único).
#' @param Q Matriz n x n simétrica definida positiva.
#' @param q Vector de longitud n.
#' @param w0 Punto inicial factible (por defecto, pesos iguales).
#' @param tol Tolerancia para decidir d = 0 y multiplicadores negativos.
#' @param max_iter Número máximo de iteraciones.
#' @param traza Si es TRUE, imprime cada iteración.
#' @return Vector de pesos óptimo.
qp_conjunto_activo <- function(Q, q, w0 = rep(1 / length(q), length(q)),
                               tol = 1e-10, max_iter = 100, traza = FALSE) {
  n <- length(q)
  w <- w0
  activo <- which(w <= tol)  # restricciones w_j >= 0 activas en el punto inicial
  
  for (k in 0:max_iter) {
    v <- drop(Q %*% w) + q   # gradiente de f en w_k
    
    # Subproblema con igualdades (diap. 18): min 1/2 d'Qd + v'd
    #   s.a. 1'd = 0 y d_j = 0 para j activo. Se resuelve con su sistema KKT
    #   Q d + v + C' (mu, lambda) = 0,  C d = 0  (diap. 13 y 19).
    C <- rbind(rep(1, n), -diag(n)[activo, , drop = FALSE])
    m <- nrow(C)
    K <- rbind(cbind(Q, t(C)), cbind(C, matrix(0, m, m)))
    sol <- solve(K, c(-v, rep(0, m)))
    d <- sol[1:n]
    mu <- sol[n + 1]
    lambda <- sol[-(1:(n + 1))]  # multiplicadores de las restricciones activas
    
    if (traza) {
      cat(sprintf("Iteración %d | activas: {%s}\n", k, paste(activo, collapse = ",")))
      cat("  w      =", sprintf("%.6f", w), "\n")
      cat("  d      =", sprintf("%.6f", d), "\n")
      cat("  mu     =", sprintf("%.6f", mu), "\n")
      if (length(activo)) cat("  lambda =", sprintf("%.6f", lambda), "\n")
    }
    
    if (max(abs(d)) < tol) {
      # Caso 1 (diap. 20-21): d = 0
      if (length(activo) == 0 || min(lambda) >= -tol) break  # 1A: punto KKT
      activo <- activo[-which.min(lambda)]                     # 1B: quitar la de lambda más negativo
    } else {
      # Caso 2 (diap. 22-23): paso más largo en [0, 1] que mantiene w >= 0
      candidatas <- setdiff(which(d < 0), activo)
      pasos <- -w[candidatas] / d[candidatas]
      alpha <- min(1, pasos)
      w <- w + alpha * d
      if (alpha < 1) activo <- sort(c(activo, candidatas[which.min(pasos)]))  # restricción bloqueante
      if (traza) cat(sprintf("  alpha  = %.6f\n", alpha))
    }
  }
  if (k == max_iter) warning("qp_conjunto_activo: se alcanzó max_iter")
  w
}

#' Pesos de la cartera media-varianza con gamma = 30 (inciso 1).
#' max  mu'w - (30/2) w' Sigma w   s.a.  sum(w) = 1, w >= 0
#' equivale a  min 1/2 w' (30 Sigma) w - mu'w  con las mismas restricciones.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 x 5 (definida positiva).
#' @return Vector de cinco pesos no negativos que suman uno, en el orden de mu.
getAlphaMV <- function(mu, Sigma) {
  gamma <- 30
  w <- qp_conjunto_activo(Q = gamma * Sigma, q = -mu)
  w[w < 0] <- 0  # elimina residuos numéricos del orden de la precisión de máquina
  w / sum(w)
}


#' Plantilla del optimizador de Log. Sustituid los pesos iguales por vuestra solución. El objetivo del inciso usa gamma = 30.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos iguales, en el orden de mu.
getAlphaLog <- function(mu, Sigma) {
  rep(1 / length(mu), length(mu))
}

# Inciso 3: ejemplo de utilidad elegida por el equipo.

#' Ejemplo de objetivo para el inciso 3: media-varianza con gamma = 10,
#' fijado dentro de la función.
#' @param w Vector de cinco pesos.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Valor escalar de utilidad, mayor para una cartera preferida según el criterio.
utilidadU <- function(w, mu, Sigma) {
  gamma <- 10
  sum(w * mu) - gamma * drop(crossprod(w, Sigma %*% w)) / 2
}


#' Plantilla del optimizador de rentabilidad. Sustituid los pesos iguales por vuestra solución. Debe usar utilidadU.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos iguales, en el orden de mu.
getAlphaU <- function(mu, Sigma) {
  # Plantilla: el equipo debe reemplazar los pesos iguales por su optimizador.
  rep(1 / length(mu), length(mu))
}