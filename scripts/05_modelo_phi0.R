# =====================================================================
# Modelo con phi = 0 (procesos independientes), sobre las MISMAS muestras
#
#   Se leen las R muestras guardadas por 09_MC_paralelo.R y, para cada una,
#   se ajusta el modelo con la censura en y (cens_y = "cens_y"), pero con
#   phi = 0 fijo (fix_phi = TRUE). Así:
#     - se mide el sesgo de ignorar la asociación entre los procesos
#     - se calcula la razón de verosimilitudes (TRV) contra el modelo completo
#       (ya estimado en 09_MC_paralelo.R), para H0: phi = 0
#
#   Como usa la normal truncada (igual que el modelo completo), es lento:
#   se corre en paralelo y cada muestra se guarda en su propio archivo.
# =====================================================================

library(parallel)

source("R/em_jm_censura.R")   # solo funciones (sin ejecuciones)


# ---- 0. Configuración --------------------------------------------------
carpeta_em  <- "V1_resultados_0p"   # muestras y ajustes del modelo completo
carpeta_out <- "V3_resultados_0p"       # un archivo por muestra (modelo phi = 0)
tol_ajuste  <- 1e-4                        # la misma tolerancia que el modelo completo
n_nucleos   <- detectCores() - 1

nombres <- c("beta0", "beta1", "beta2", "sigma2", "D11", "D21", "D22",
             "phi1", "phi2", "gamma0", "gamma1", "tau2")

theta_real <- c(param$beta, param$sigma2,
                param$D[lower.tri(param$D, diag = TRUE)],
                param$phi, param$gamma, param$tau2)
names(theta_real) <- nombres


# ---- 1. Funciones auxiliares -------------------------------------------

extraer_parametros <- function(fit) {
  c(as.vector(fit$beta), fit$sigma2,
    fit$D[lower.tri(fit$D, diag = TRUE)],
    as.vector(fit$phi), as.vector(fit$gamma), fit$tau2)
}

# Modelo con censura en y y phi = 0 fijo
ajustar_phi0 <- function(long, surv) {
  em_jm(y ~ tiempo + trt,
        random       = ~ tiempo,
        group        = "id",
        data         = long,
        cens_y       = "cens_y",                 # considera la censura en y
        formula_surv = Surv(Time, delta) ~ trt,
        data_surv    = surv,
        tol          = tol_ajuste,
        init         = list(phi = c(0, 0)),      # phi parte (y se queda) en 0
        fix_phi      = TRUE,
        calcular_se  = TRUE)
}


# ---- 2. Lo que hace cada núcleo con una muestra ------------------------
correr_muestra <- function(r) {
  
  archivo_out <- file.path(carpeta_out, sprintf("muestra_%03d.rds", r))
  if (file.exists(archivo_out)) return(readRDS(archivo_out))     # ya estaba hecha
  
  # 1. Leer la muestra y el ajuste del modelo completo
  guardado <- readRDS(file.path(carpeta_em, sprintf("muestra_%03d.rds", r)))
  datos    <- guardado$muestra
  
  # 2. Ajustar el modelo con phi = 0
  t0  <- Sys.time()
  fit <- tryCatch(ajustar_phi0(datos$long, datos$surv),
                  error = function(e) conditionMessage(e))
  seg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  
  ok    <- !is.character(fit)
  est_r <- if (ok) extraer_parametros(fit) else rep(NA, length(nombres))
  se_r  <- if (ok && !is.null(fit$se)) as.vector(fit$se$se) else rep(NA, length(nombres))
  
  # 3. Razón de verosimilitudes contra el modelo completo (df = 2)
  ll_completo <- if (!is.null(guardado$ajuste$loglik_obs)) guardado$ajuste$loglik_obs else NA
  ll_phi0     <- if (ok && !is.null(fit$loglik_obs)) fit$loglik_obs else NA
  trv         <- 2 * (ll_completo - ll_phi0)
  
  res <- list(
    r           = r,
    estimacion  = est_r,
    se          = se_r,
    li_95       = est_r - 1.96 * se_r,
    ls_95       = est_r + 1.96 * se_r,
    loglik_phi0 = ll_phi0,
    loglik_comp = ll_completo,
    trv         = trv,
    p_valor     = pchisq(trv, df = 2, lower.tail = FALSE),
    iteraciones = if (ok) fit$iter else NA,
    tiempo      = seg,
    error       = if (ok) NA else fit
  )
  
  saveRDS(res, archivo_out)
  res
}


# ---- 3. Ejecutar en paralelo -------------------------------------------
R <- length(list.files(carpeta_em, pattern = "^muestra_.*\\.rds$"))
cat("Muestras encontradas:", R, "\n")

dir.create(carpeta_out, showWarnings = FALSE)

cl <- makeCluster(n_nucleos)
invisible(clusterCall(cl, setwd, getwd()))
invisible(clusterEvalQ(cl, { source("R/em_jm_censura.R"); NULL }))
clusterExport(cl, c("carpeta_em", "carpeta_out", "tol_ajuste", "nombres",
                    "extraer_parametros", "ajustar_phi0", "correr_muestra"))

inicio <- Sys.time()
resultados <- parLapplyLB(cl, 1:R, correr_muestra)
Sys.time() - inicio

stopCluster(cl)


# ---- 4. Juntar los resultados ------------------------------------------
juntar <- function(campo) {
  M <- do.call(rbind, lapply(resultados, `[[`, campo))
  colnames(M) <- nombres
  M
}

estimaciones <- juntar("estimacion")
errores_se   <- juntar("se")
li_95        <- juntar("li_95")
ls_95        <- juntar("ls_95")
trv          <- sapply(resultados, `[[`, "trv")
p_valor      <- sapply(resultados, `[[`, "p_valor")
iteraciones  <- sapply(resultados, `[[`, "iteraciones")
errores      <- sapply(resultados, `[[`, "error")

# Chequeos
summary(iteraciones)
sum(is.na(estimaciones[, 1]))          # muestras que fallaron
errores[!is.na(errores)]


# ---- 5. Resumen del modelo con phi = 0 ---------------------------------
desvio <- sweep(estimaciones, 2, theta_real)
cubre  <- sweep(li_95, 2, theta_real, "<=") & sweep(ls_95, 2, theta_real, ">=")

resumen_phi0 <- data.frame(
  real         = theta_real,
  media        = colMeans(estimaciones, na.rm = TRUE),
  sesgo        = colMeans(desvio, na.rm = TRUE),
  sd_mc        = apply(estimaciones, 2, sd, na.rm = TRUE),
  se_meilijson = colMeans(errores_se, na.rm = TRUE),
  rmse         = sqrt(colMeans(desvio^2, na.rm = TRUE)),
  cobertura    = colMeans(cubre, na.rm = TRUE)
)

round(resumen_phi0, 4)


# ---- 6. Prueba de razón de verosimilitudes (H0: phi = 0) ----------------
summary(trv)
mean(p_valor < 0.05, na.rm = TRUE)     # proporción de muestras que rechazan H0 (potencia)

saveRDS(list(estimaciones = estimaciones, se = errores_se,
             li_95 = li_95, ls_95 = ls_95,
             trv = trv, p_valor = p_valor,
             resumen = resumen_phi0),
        "V3_simulacion_phi0_0p.rds")