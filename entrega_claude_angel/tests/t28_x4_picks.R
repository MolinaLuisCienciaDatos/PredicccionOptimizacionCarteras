# Test 28: diagnóstico de la elección de X4 con argmax (g0) y g2: veces elegido, rentabilidad realizada
# de X4 cuando se elige y media prevista, para v1 y v2 en F1/F2.
source("tests/harness.R")
for (nm in c("v1", "v2")) { r <- readRDS(sprintf("tests/cache_%s.rds", nm))
  for (fn in names(r)) { P <- r[[fn]]$P
    for (g in c(0, 2)) { W <- weights_ts(P, function(m, S) alpha_mv(m, S, g)); ret <- rowSums(W * P$X)
      contrib <- sapply(1:5, function(j) sum(W[, j] * P$X[, j]))
      cat(sprintf("%s %s g%d: peso medio=%s | aporte (suma w*r)=%s | total=%.3f\n", nm, fn, g, paste(sprintf("%.2f", colMeans(W)), collapse = " "),
                  paste(sprintf("%.3f", contrib), collapse = " "), prod(1 + ret) - 1)) }
    cat(sprintf("   %s %s: corr mu4~x4=%.3f, sd(mu4)=%.4f, media mu4=%.4f, media x4=%.4f\n", nm, fn, cor(P$mu[, 4], P$X[, 4]), sd(P$mu[, 4]), mean(P$mu[, 4]), mean(P$X[, 4]))) } }
