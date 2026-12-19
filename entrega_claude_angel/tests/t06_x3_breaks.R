# Test 06: puntos de cambio del coeficiente AR(1) de X3 (mínimos cuadrados con k cortes),
# para entender la duración de los regímenes. EDA con toda la muestra.
datos <- read.csv("datos/stock_returns_train.csv")
X <- as.matrix(datos[, paste0("X", 1:5)]); n <- nrow(X)
y <- X[2:n, 3]; x <- X[1:(n - 1), 3]; tt <- 2:n
# Ajuste segmentado: en cada segmento y = c + phi x (c común o por segmento)
sse_seg <- function(a, b) { i <- a:b; f <- lm.fit(cbind(1, x[i]), y[i]); sum(f$residuals^2) }
m <- length(y); minlen <- 20
# Programación dinámica para k cortes
S <- matrix(Inf, m, m)
for (a in 1:m) for (b in (a + minlen - 1):m) if (b <= m) S[a, b] <- sse_seg(a, b)
for (k in 1:6) {
  D <- matrix(Inf, k + 1, m); arg <- matrix(NA, k + 1, m)
  D[1, ] <- S[1, ]
  for (s in 2:(k + 1)) for (b in 2:m) {
    cand <- vapply(1:(b - 1), function(a) D[s - 1, a] + S[a + 1, b], 0)
    if (length(cand)) { D[s, b] <- min(cand); arg[s, b] <- which.min(cand) }
  }
  # reconstruir
  cuts <- c(); b <- m
  for (s in (k + 1):2) { a <- arg[s, b]; cuts <- c(a, cuts); b <- a }
  segs <- cbind(c(1, cuts + 1), c(cuts, m))
  phis <- apply(segs, 1, function(r) coef(lm.fit(cbind(1, x[r[1]:r[2]]), y[r[1]:r[2]]))[2])
  cs <- apply(segs, 1, function(r) coef(lm.fit(cbind(1, x[r[1]:r[2]]), y[r[1]:r[2]]))[1])
  bic <- m * log(D[k + 1, m] / m) + (3 * k + 2) * log(m)
  cat(sprintf("k=%d SSE=%.5f BIC=%.1f  cortes (día t del primer punto nuevo): %s\n", k, D[k + 1, m], bic,
              paste(tt[cuts + 1], collapse = ",")))
  cat("   phi por segmento:", round(phis, 2), " c:", round(cs, 4), " longitudes:", segs[, 2] - segs[, 1] + 1, "\n")
}
