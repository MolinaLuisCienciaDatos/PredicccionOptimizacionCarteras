# Artefactos que alimentan el informe R Markdown.
# Estas matrices se regeneran en comparar_modelos.R para todas las fechas
# de validación y se guardan aparte de los CSV de resumen.

modelos <- list(
  actual = function(X_train, X_test_past = NULL) getPred(X_train, X_test_past),
  VAR_1 = function(X_train, X_test_past = NULL) predictor_VAR(1L)(rbind(X_train, X_test_past)),
  VAR_2 = function(X_train, X_test_past = NULL) predictor_VAR(2L)(rbind(X_train, X_test_past)),
  AR_independiente_1 = function(X_train, X_test_past = NULL) predictor_AR_independiente(1L)(rbind(X_train, X_test_past)),
  AR_independiente_2 = function(X_train, X_test_past = NULL) predictor_AR_independiente(2L)(rbind(X_train, X_test_past)),
  VAR_1_AR2_X3 = function(X_train, X_test_past = NULL) predictor_VAR1_AR_X3(2L)(rbind(X_train, X_test_past))
)

predicciones <- lapply(modelos, function(predictor) {
  predecir_modelo_proyecto(predictor, train, test)
})

evaluaciones <- lapply(predicciones, function(pred) {
  evaluar_carteras_proyecto(pred, train, test)
})

resumen_modelos <- do.call(rbind, lapply(names(evaluaciones), function(nombre) {
  e <- evaluaciones[[nombre]]
  data.frame(
    modelo = nombre,
    NLL_multivariante_media = e$NLL_multivariante_media,
    RMSE_medio = mean(e$metricas_prediccion$RMSE),
    MAE_medio = mean(e$metricas_prediccion$MAE),
    cobertura_95_media = mean(e$metricas_prediccion$cobertura_95),
    row.names = NULL
  )
}))

metricas_por_activo <- do.call(rbind, lapply(names(evaluaciones), function(nombre) {
  cbind(modelo = nombre, evaluaciones[[nombre]]$metricas_prediccion,
        row.names = NULL)
}))

resumen_carteras <- do.call(rbind, lapply(names(evaluaciones), function(nombre) {
  e <- evaluaciones[[nombre]]
  do.call(rbind, lapply(names(e$resumenes), function(cartera) {
    data.frame(modelo = nombre, cartera = cartera,
               as.list(e$resumenes[[cartera]]),
               retorno_acumulado_validado = e$retornos_acumulados[[cartera]],
               row.names = NULL, check.names = FALSE)
  }))
}))

comparacion_carteras <- do.call(rbind, lapply(setdiff(names(evaluaciones), "actual"), function(nombre) {
  nuevo <- evaluaciones[[nombre]]
  base <- evaluaciones$actual
  do.call(rbind, lapply(names(base$retornos_diarios), function(cartera) {
    delta <- nuevo$retornos_diarios[[cartera]] - base$retornos_diarios[[cartera]]
    data.frame(modelo = nombre, cartera = cartera,
               retorno_acumulado = nuevo$retornos_acumulados[[cartera]],
               retorno_acumulado_actual = base$retornos_acumulados[[cartera]],
               diferencia_media_diaria = mean(delta),
               p_diferencia_media = t.test(delta)$p.value,
               row.names = NULL)
  }))
}))

pesos_finales <- do.call(rbind, lapply(names(evaluaciones), function(nombre) {
  e <- evaluaciones[[nombre]]
  do.call(rbind, lapply(names(e$pesos), function(cartera) {
    data.frame(modelo = nombre, cartera = cartera,
               activo = paste0("X", 1:5),
               peso_ultimo_dia = e$pesos[[cartera]][nrow(test), ],
               row.names = NULL)
  }))
}))

# Predicciones y observaciones en formato largo: una fila por día/activo/modelo.
predicciones_walk_forward <- do.call(rbind, lapply(names(predicciones), function(nombre) {
  mu <- predicciones[[nombre]]$mu_hat
  do.call(rbind, lapply(seq_len(5L), function(j) {
    data.frame(modelo = nombre, periodo = 259:378,
               fecha = as.character(datos$fecha[259:378]), activo = paste0("X", j),
               observado = test[[j]], predicho = mu[, j],
               stringsAsFactors = FALSE)
  }))
}))

# Retornos diarios y trayectorias de riqueza de las tres carteras.
retornos_diarios_carteras <- do.call(rbind, lapply(names(evaluaciones), function(nombre) {
  e <- evaluaciones[[nombre]]
  do.call(rbind, lapply(names(e$retornos_diarios), function(cartera) {
    r <- e$retornos_diarios[[cartera]]
    data.frame(modelo = nombre, cartera = cartera, periodo = 259:378,
               fecha = as.character(datos$fecha[259:378]), retorno_diario = r,
               riqueza = cumprod(1 + r), stringsAsFactors = FALSE)
  }))
}))

# Pesos diarios calculados antes de cada retorno.
pesos_walk_forward <- do.call(rbind, lapply(names(evaluaciones), function(nombre) {
  e <- evaluaciones[[nombre]]
  do.call(rbind, lapply(names(e$pesos), function(cartera) {
    data.frame(modelo = nombre, cartera = cartera, periodo = 259:378,
               fecha = as.character(datos$fecha[259:378]),
               setNames(as.data.frame(e$pesos[[cartera]]), paste0("X", 1:5)),
               check.names = FALSE, stringsAsFactors = FALSE)
  }))
}))

# Guarda resultados numéricos y matrices para el informe reproducible.
salida <- "experimentos_series/resultados"
dir.create(salida, showWarnings = FALSE, recursive = TRUE)
write.csv(resumen_modelos, file.path(salida, "resumen_modelos.csv"), row.names = FALSE)
write.csv(metricas_por_activo, file.path(salida, "metricas_por_activo.csv"), row.names = FALSE)
write.csv(resumen_carteras, file.path(salida, "resumen_carteras.csv"), row.names = FALSE)
write.csv(comparacion_carteras, file.path(salida, "comparacion_carteras.csv"), row.names = FALSE)
write.csv(predicciones_walk_forward, file.path(salida, "predicciones_walk_forward.csv"), row.names = FALSE)
write.csv(retornos_diarios_carteras, file.path(salida, "retornos_diarios_carteras.csv"), row.names = FALSE)
write.csv(pesos_finales, file.path(salida, "pesos_finales.csv"), row.names = FALSE)
write.csv(pesos_walk_forward, file.path(salida, "pesos_walk_forward.csv"), row.names = FALSE)

saveRDS(list(
  datos = datos,
  test = test,
  evaluaciones = evaluaciones,
  resumen_modelos = resumen_modelos,
  metricas_por_activo = metricas_por_activo,
  resumen_carteras = resumen_carteras,
  comparacion_carteras = comparacion_carteras,
  pesos_finales = pesos_finales,
  predicciones_walk_forward = predicciones_walk_forward,
  retornos_diarios_carteras = retornos_diarios_carteras,
  pesos_walk_forward = pesos_walk_forward
), file.path(salida, "informe_datos.rds"))

cat("Generados:", nrow(predicciones_walk_forward), "filas de predicción;",
    nrow(retornos_diarios_carteras), "retornos cartera-día;",
    nrow(pesos_walk_forward), "pesos cartera-día.\n")
