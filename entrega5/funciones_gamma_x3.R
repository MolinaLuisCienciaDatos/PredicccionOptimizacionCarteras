gamma_por_probabilidad_x3 <- function(prob_favorable_X3) {
  if (!is.numeric(prob_favorable_X3) || !is.null(dim(prob_favorable_X3)) ||
      any(is.nan(prob_favorable_X3)) || any(is.infinite(prob_favorable_X3)) ||
      any(is.finite(prob_favorable_X3) &
            (prob_favorable_X3 < 0 | prob_favorable_X3 > 1))) {
    stop("La probabilidad favorable de X3 debe estar en [0, 1] o ser NA.",
         call. = FALSE)
  }
  gamma_U <- rep(50, length(prob_favorable_X3))
  names(gamma_U) <- names(prob_favorable_X3)
  disponible <- is.finite(prob_favorable_X3)
  gamma_U[disponible] <- 30 + 34 * prob_favorable_X3[disponible]
  gamma_U
}
