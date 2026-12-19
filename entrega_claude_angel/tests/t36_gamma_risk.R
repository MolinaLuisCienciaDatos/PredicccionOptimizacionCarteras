# Test 36: distribución de la rentabilidad acumulada (banco ronda 2) para la mezcla según gamma:
# media del log-crecimiento, cuantiles y probabilidad de superar 1.11 (entrega2 en validación).
for (v in c("D1", "D2")) { M <- readRDS(sprintf("tests/t30_bench_%s.rds", v))
  for (p in c("mix", "v1")) { cols <- grep(paste0("^", p, "\\|cum_"), colnames(M), value = TRUE)
    t <- t(sapply(cols, function(cl) { x <- M[, cl]; c(logmedia = mean(log1p(x)), q10 = quantile(x, .1), q25 = quantile(x, .25), mediana = median(x), q75 = quantile(x, .75), P_1.11 = mean(x > 1.11), P_2.5 = mean(x > 2.5)) }))
    rownames(t) <- sub(".*cum_", paste0(v, " ", p, " "), rownames(t)); print(round(t, 3)) } }
