# =============================================================================
# aux_eleccion_dia.R — Busca un día de validación en el que MV y RENT difieran de
# forma ilustrativa (se eligió el día 70 = sesión 328 para la figura 4a).
# =============================================================================
source("00_comun.R")
r <- readRDS("cache/resultados.rds")
P <- r$val$pesos
nmv <- rowSums(P$MV > 0.05); nr <- rowSums(P$RENT > 0.05)
mu <- r$val$pred$mu_hat; S <- r$val$pred$Sigma_hat
sh <- sapply(1:120, function(h) { w <- P$RENT[h,]; sum(w*mu[h,])/sqrt(drop(w%*%S[,,h]%*%w))})
cand <- which(nmv >= 2 & nr >= 3)
print(data.frame(h = cand, nmv = nmv[cand], nr = nr[cand], mu = round(100*apply(mu[cand,],1,max),3)))
for (h in head(cand, 6)) { cat("dia", h, "\n"); print(round(rbind(mu=100*mu[h,], sd=100*sqrt(diag(S[,,h])), MV=P$MV[h,], LOG=P$Log[h,], RENT=P$RENT[h,]),3)) }
