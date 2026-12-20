# =============================================================================
# aux_exploracion.R — Exploración previa (no genera figuras): perfil de calibración,
# correlaciones cruzadas, contrastes F por ecuación, volatilidades y pesos medios.
# Sus conclusiones se recogen de forma ordenada en 06_cifras.R.
# =============================================================================
source("00_comun.R")
r <- readRDS("cache/resultados.rds")
print(r$perfil$perfil[seq(1,41,4),])
X <- Y[1:n_aj,]; n <- nrow(X)
cc <- cor(X[-1,], X[-n,]); dimnames(cc) <- list(paste0(activos,"_t"), paste0(activos,"_t-1"))
print(round(cc,2)); cat("umbral", 1.96/sqrt(n-1), "\n")
print(round(cor(X),2))
# F de retardo 2 por ecuación y F de retardos cruzados (VAR(1) vs AR(1))
Z1 <- cbind(1, X[2:(n-1),]); Z2 <- cbind(Z1, X[1:(n-2),]); Yt <- X[3:n,]
Ff <- function(Zr, Zu, y){ rr <- sum(lm.fit(Zr,y)$residuals^2); ru <- sum(lm.fit(Zu,y)$residuals^2)
  q <- ncol(Zu)-ncol(Zr); df <- length(y)-ncol(Zu); Fv <- ((rr-ru)/q)/(ru/df); c(F=Fv, p=pf(Fv,q,df,lower.tail=FALSE))}
print(round(sapply(1:5, function(j) Ff(Z1, Z2, Yt[,j])),4))
print(round(sapply(1:5, function(j) Ff(cbind(1, X[2:(n-1), j]), Z1, Yt[,j])),4))
# BIC por ecuación AR(1) vs VAR(1)
print(sapply(1:5, function(j){ y<-X[-1,j]; c(AR=BIC(lm(y~X[-n,j])), VAR=BIC(lm(y~X[-n,])))}))
# volatilidad X4 por tramos
v <- ventana_movil(Y[,4], 40, sd); print(round(100*v[c(40,100,150,200,258,300,378)],2))
print(sapply(activos, function(a) round(100*range(ventana_movil(Y[,a],40,sd),na.rm=TRUE),2)))
ac <- sapply(activos, function(a) ventana_movil(Y[,a], 40, function(x) cor(x[-1], x[-length(x)])))
print(round(apply(ac,2,range,na.rm=TRUE),2))
print(round(apply(ac,2,mean,na.rm=TRUE),2))
print(head(r$trayectoria_x4)); print(round(100*r$trayectoria_x4$sigma_ewma[c(1,50,100,150,200,257,300,377)],2)); print(100*r$trayectoria_x4$sigma_const[1])
# pesos medios
print(sapply(r$val$pesos, colMeans))
print(sapply(r$val$pesos, function(w) mean(apply(w,1,max))))
# Diferencia MV vs Log
print(max(abs(r$val$pesos$MV - r$val$pesos$Log)))
# num activos con peso > 1%
print(sapply(r$val$pesos, function(w) mean(rowSums(w>0.01))))
