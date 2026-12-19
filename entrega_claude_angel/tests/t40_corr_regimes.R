# Test 40: ¿cambian las correlaciones de los residuos con el régimen de X3 o de X4?
# Residuos del VAR(1) + X3 por régimen (cortes de t06); regímenes de X4 del HMM (t23).
source("tests/harness.R"); source("tests/lib_pred.R")
X <- XALL; n <- nrow(X)
cortes <- c(87, 168, 251, 336); s3 <- rep(1, n); for (k in seq_along(cortes)) s3[cortes[k]:n] <- ifelse(k %% 2 == 1, -1, 1)
Z <- cbind(1, X[1:(n - 1), ], X[1:(n - 1), 3] * s3[2:n]); Y <- X[2:n, ]
B <- matrix(0, 7, 5); for (j in 1:5) { cols <- if (j == 3) c(1, 4, 7) else 1:6; B[cols, j] <- solve(crossprod(Z[, cols]), crossprod(Z[, cols], Y[, j])) }
E <- Y - Z %*% B
y <- X[2:n, 4]; x <- X[1:(n - 1), 4]; r <- ols_pred(y, cbind(1, x), c(1, X[n, 4])); h <- garch_filter(r$res, garch_fit(r$res))[1:(n - 1)]
ms <- ms_ar1(y, x, w = mean(h) / h); r4 <- if (ms$B[2, 1] > ms$B[2, 2]) ms$G[, 1] > .5 else ms$G[, 2] > .5
Es <- E; Es[, 4] <- E[, 4] / sqrt(h) * sqrt(mean(h))      # X4 estandarizado por GARCH
tri <- function(M) round(M[upper.tri(M)], 2)
cat("Pares: 12 13 23 14 24 34 15 25 35 45\n")
cat("Global        :", tri(cor(Es)), "\n")
cat("X3 régimen +  :", tri(cor(Es[s3[2:n] == 1, ])), "\n")
cat("X3 régimen -  :", tri(cor(Es[s3[2:n] == -1, ])), "\n")
cat("X4 phi alto   :", tri(cor(Es[r4, ])), "\n")
cat("X4 phi bajo   :", tri(cor(Es[!r4, ])), "\n")
cat("Primera mitad :", tri(cor(Es[1:188, ])), "\n")
cat("Segunda mitad :", tri(cor(Es[189:(n - 1), ])), "\n")
cat("EE aprox de una correlación con ~180 obs: ", round(1 / sqrt(180), 2), "\n")
