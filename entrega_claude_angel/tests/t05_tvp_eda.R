# Test 05: EDA de parámetros variables en el tiempo (ventanas centradas con kernel gaussiano,
# bidireccional: solo para entender la estructura, NO se usa para predecir).
datos <- read.csv("datos/stock_returns_train.csv")
X <- as.matrix(datos[, paste0("X", 1:5)]); n <- nrow(X)
bw <- 15
loc <- function(j, t, regs) {
  y <- X[3:n, j]; Z <- cbind(1, regs[3:n, , drop = FALSE]); tt <- 3:n
  w <- dnorm((tt - t) / bw)
  b <- solve(crossprod(Z * w, Z), crossprod(Z * w, y))
  r <- y - Z %*% b
  c(b, sd = sqrt(sum(w * r^2) / sum(w)))
}
L1 <- rbind(NA, X[-n, ]); L2 <- rbind(NA, NA, X[-c(n - 1, n), ])
png("tests/t05_tvp.png", 1400, 1600)
par(mfrow = c(5, 3), mar = c(3, 4, 2, 1))
res <- list()
for (j in 1:5) {
  est <- t(sapply(3:n, function(t) loc(j, t, cbind(L1[, j]))))
  res[[j]] <- est
  plot(3:n, est[, 1], type = "l", main = paste0("X", j, " intercepto local (AR1)"), ylab = ""); abline(h = 0, lty = 2); abline(v = 258.5, col = 2)
  plot(3:n, est[, 2], type = "l", main = paste0("X", j, " phi1 local (AR1)"), ylab = "", ylim = c(-1, 1.1)); abline(h = 0, lty = 2); abline(v = 258.5, col = 2)
  plot(3:n, est[, 3], type = "l", main = paste0("X", j, " sd local"), ylab = ""); abline(v = 258.5, col = 2)
}
dev.off()
for (j in 1:5) {
  cat("\nX", j, ": t, intercepto, phi1, sd (cada 10 días)\n")
  idx <- seq(1, nrow(res[[j]]), by = 10)
  print(round(cbind(t = (3:n)[idx], res[[j]][idx, ]), 4))
}
