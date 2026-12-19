# Test 44: diagnóstico del HSMM de X4 al inicio de F2 (t = 259..300): duraciones completas
# detectadas, duración del régimen actual, phi por régimen y P(phi alto) de mañana.
source("tests/harness.R")
ent <- new.env(); sys.source("funciones_entrega.R", envir = ent)
X <- XALL
for (t in c(240, 250, 259, 262, 266, 270, 275, 280, 290, 300, 330, 360, 379)) {
  Y <- X[1:(t - 1), ]; n <- nrow(Y); y4 <- Y[, 4]
  r <- ent$.mcp(y4[-1], cbind(1, y4[-n]), c(1, y4[n])); h <- ent$.garch_filtro(r$res, ent$.garch_ajuste(r$res))[1:(n - 1)]
  em <- ent$.x4_em(y4[-1], y4[-n], mean(h) / h)
  rl <- rle(ifelse(em$G[, 1] >= .5, "A", "B"))
  pr <- ent$.x4_prediccion(y4, h)
  haz <- ent$.hazard(ent$.duraciones(em$G, 15), 500, 0.99, sd_min = 4, h_min = 0.003)
  p <- ent$.hsmm_filtro(em$f, haz, 500)
  cat(sprintf("t=%3d phi=(%.2f,%.2f) c=(%.4f,%.4f) rachas=%s completas=%s P(alto)=%.2f filtroMarkov=%.2f\n", t, em$B[2, 1], em$B[2, 2], em$B[1, 1], em$B[1, 2],
              paste(paste0(rl$values, rl$lengths), collapse = ","), paste(ent$.duraciones(em$G, 15), collapse = ","), p[1], em$filt[n - 1, 1]))
}
