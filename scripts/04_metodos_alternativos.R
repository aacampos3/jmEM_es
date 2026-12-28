# =====================================================================
# Métodos alternativos para la censura en y, sobre las MISMAS muestras
#
#   Se leen las R muestras guardadas por 09_MC_paralelo.R y, para cada una,
#   se ajusta el modelo sin tratar la censura (cens_y = NULL) bajo tres
#   supuestos habituales:
#     1. eliminacion  : se borran las y censuradas (y los sujetos sin datos)
#     2. sust_kappa   : la y censurada se trata como si valiera kappa
#     3. sust_kappa2  : la y censurada se reemplaza por kappa / 2
#
#   Al final se comparan con el EM con censura (ya estimado en 09_MC_paralelo.R).
# =====================================================================

source("R/em_jm_censura.R")   # solo funciones (sin ejecuciones)


# ---- 0. Configuración --------------------------------------------------
carpeta_em  <- "V1_resultados_10p"   # carpeta con las muestras de 09_MC_paralelo.R
tol_ajuste  <- 1e-4                        # la misma tolerancia que el EM con censura
archivo_out <- "metodos_alternativos_10p.rds"

nombres <- c("beta0", "beta1", "beta2", "sigma2", "D11", "D21", "D22",
             "phi1", "phi2", "gamma0", "gamma1", "tau2")

theta_real <- c(param$beta, param$sigma2,
                param$D[lower.tri(param$D, diag = TRUE)],
                param$phi, param$gamma, param$tau2)
names(theta_real) <- nombres

metodos <- c("eliminacion", "sust_kappa", "sust_kappa2")


# ---- 1. Funciones auxiliares -------------------------------------------

extraer_parametros <- function(fit) {
  c(as.vector(fit$beta), fit$sigma2,
    fit$D[lower.tri(fit$D, diag = TRUE)],
    as.vector(fit$phi), as.vector(fit$gamma), fit$tau2)
}

# Ajuste SIN censura en y: cens_y = NULL trata todas las y como observadas
ajustar_sin_censura <- function(long, surv) {
  em_jm(y ~ tiempo + trt,
        random       = ~ tiempo,
        group        = "id",
        data         = long,
        cens_y       = NULL,
        formula_surv = Surv(Time, delta) ~ trt,
        data_surv    = surv,
        tol          = tol_ajuste,
        calcular_se  = TRUE)
}

# Arma los datos de cada método a partir de la muestra censurada
preparar_datos <- function(datos, metodo) {

  long  <- datos$long
  surv  <- datos$surv
  cens  <- long$cens_y == 0                       # TRUE = y censurada
  kappa <- long$y[cens][1]                        # en las censuradas, y guarda kappa

  if (metodo == "eliminacion") {
    long <- long[!cens, ]                         # solo las y observadas
    surv <- surv[surv$id %in% long$id, ]          # sujetos que siguen teniendo datos
  }

  if (metodo == "sust_kappa") {
    # nada que cambiar: y ya vale kappa en las censuradas
  }

  if (metodo == "sust_kappa2") {
    long$y[cens] <- kappa / 2
  }

  list(long = long, surv = surv,
       excluidos = nrow(datos$surv) - nrow(surv))
}

# Ajusta un método en una muestra y devuelve estimación, error estándar e intervalo
ajustar_metodo <- function(datos, metodo) {

  d <- preparar_datos(datos, metodo)

  t0  <- Sys.time()
  fit <- tryCatch(ajustar_sin_censura(d$long, d$surv),
                  error = function(e) conditionMessage(e))
  seg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  ok    <- !is.character(fit)
  est_r <- if (ok) extraer_parametros(fit) else rep(NA, length(nombres))
  se_r  <- if (ok && !is.null(fit$se)) as.vector(fit$se$se) else rep(NA, length(nombres))

  list(estimacion  = est_r,
       se          = se_r,
       li_95       = est_r - 1.96 * se_r,
       ls_95       = est_r + 1.96 * se_r,
       iteraciones = if (ok) fit$iter else NA,
       tiempo      = seg,
       excluidos   = d$excluidos,
       error       = if (ok) NA else fit)
}


# ---- 2. Leer las muestras guardadas ------------------------------------
archivos   <- sort(list.files(carpeta_em, pattern = "^muestra_.*\\.rds$", full.names = TRUE))
guardados  <- lapply(archivos, readRDS)
R          <- length(guardados)
cat("Muestras leídas:", R, "\n")


# ---- 3. Ajustar los tres métodos en cada muestra -----------------------
resultados <- vector("list", R)

inicio <- Sys.time()

for (r in 1:R) {

  datos <- guardados[[r]]$muestra
  resultados[[r]] <- lapply(setNames(metodos, metodos),
                            function(m) ajustar_metodo(datos, m))

  cat(sprintf("muestra %d de %d | %s\n", r, R,
              paste(sprintf("%s: %.0f s", metodos,
                            sapply(resultados[[r]], `[[`, "tiempo")), collapse = " | ")))

  saveRDS(resultados, archivo_out)                     # guarda el avance
}

Sys.time() - inicio


# ---- 4. Juntar en matrices R x 12 por método ---------------------------
juntar <- function(lista, campo) {
  M <- do.call(rbind, lapply(lista, `[[`, campo))
  colnames(M) <- nombres
  M
}

por_metodo <- lapply(setNames(metodos, metodos), function(m) {
  lista_m <- lapply(resultados, `[[`, m)
  list(estimaciones = juntar(lista_m, "estimacion"),
       se           = juntar(lista_m, "se"),
       li_95        = juntar(lista_m, "li_95"),
       ls_95        = juntar(lista_m, "ls_95"),
       excluidos    = sapply(lista_m, `[[`, "excluidos"),
       errores      = sapply(lista_m, `[[`, "error"))
})

# EM con censura: se lee de las mismas muestras guardadas
por_metodo$em_censura <- list(
  estimaciones = juntar(guardados, "estimacion"),
  se           = juntar(guardados, "se"),
  li_95        = juntar(guardados, "li_95"),
  ls_95        = juntar(guardados, "ls_95")
)

# Chequeos
summary(por_metodo$eliminacion$excluidos)              # sujetos perdidos al eliminar
sapply(metodos, function(m) sum(!is.na(por_metodo[[m]]$errores)))   # ajustes con error


# ---- 5. Resumen por método ---------------------------------------------
resumir <- function(x) {
  desvio <- sweep(x$estimaciones, 2, theta_real)
  cubre  <- sweep(x$li_95, 2, theta_real, "<=") & sweep(x$ls_95, 2, theta_real, ">=")

  data.frame(real         = theta_real,
             media        = colMeans(x$estimaciones, na.rm = TRUE),
             sesgo        = colMeans(desvio, na.rm = TRUE),
             sd_mc        = apply(x$estimaciones, 2, sd, na.rm = TRUE),
             se_meilijson = colMeans(x$se, na.rm = TRUE),
             rmse         = sqrt(colMeans(desvio^2, na.rm = TRUE)),
             cobertura    = colMeans(cubre, na.rm = TRUE))
}

orden   <- c("em_censura", "eliminacion", "sust_kappa", "sust_kappa2")
resumen <- lapply(por_metodo[orden], resumir)

for (m in orden) {
  cat("\n=====", m, "=====\n")
  print(round(resumen[[m]], 4))
}


# ---- 6. Tabla comparativa: sesgo, RMSE y cobertura lado a lado ---------
comparar <- function(medida) {
  sapply(resumen, `[[`, medida)
}

tabla_sesgo     <- comparar("sesgo");     rownames(tabla_sesgo)     <- nombres
tabla_rmse      <- comparar("rmse");      rownames(tabla_rmse)      <- nombres
tabla_cobertura <- comparar("cobertura"); rownames(tabla_cobertura) <- nombres

round(tabla_sesgo, 4)
round(tabla_rmse, 4)
round(tabla_cobertura, 2)

saveRDS(list(por_metodo = por_metodo, resumen = resumen,
             tabla_sesgo = tabla_sesgo, tabla_rmse = tabla_rmse,
             tabla_cobertura = tabla_cobertura),
        "comparacion_metodos_10p.rds")
