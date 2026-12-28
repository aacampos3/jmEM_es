# =====================================================================
# Estudio de simulación con censura en y: R muestras, en paralelo
#
#   Para cada réplica r = 1, ..., R (repartidas entre los núcleos):
#     1. Simular una muestra nueva con los parámetros verdaderos
#        (censura del tiempo de evento ≈ 20%)
#     2. Censurar y por la izquierda en el límite de detección kappa
#        (≈ 10% de las mediciones)
#     3. Estimar con em_jm (solo estimaciones, sin errores estándar)
#     4. Guardar el resultado de la muestra en su propio archivo
#
#   Al final se resume, para cada parámetro:
#     real, media, sesgo, sd_mc (desviación estándar de los R estimadores)
#     y rmse (raíz del error cuadrático medio)
#
#   Si el proceso se interrumpe, al volver a correrlo se saltan las
#   muestras que ya tienen archivo.
# =====================================================================

library(parallel)

source("R/em_jm_censura.R")   # solo funciones (sin ejecuciones)


# ---- 0. Configuración --------------------------------------------------
R          <- 50     # número de muestras simuladas
n          <- 100     # sujetos por muestra
prop_cy    <- 0    # proporción objetivo de censura en y
tol_ajuste <- 1e-4    # tolerancia del EM
n_nucleos  <- detectCores() - 1           # deja un núcleo libre para el computador
carpeta    <- "V1_resultados_0p"            # un archivo por muestra

tasa20 <- calibrar_censura(0.20, param)   # censura del tiempo de evento

# Límite de detección kappa: se fija UNA vez, con una muestra grande,
# para que todas las muestras usen el mismo kappa (como un límite de laboratorio)
set.seed(2026)
grande <- simular_conjunto(n = 20000, param, tasa_cens = tasa20)
kappa  <- unname(quantile(grande$long$y, prop_cy))
rm(grande)

nombres <- c("beta0", "beta1", "beta2", "sigma2", "D11", "D21", "D22",
             "phi1", "phi2", "gamma0", "gamma1", "tau2")

# Valores verdaderos, en el mismo orden
theta_real <- c(param$beta, param$sigma2,
                param$D[lower.tri(param$D, diag = TRUE)],
                param$phi, param$gamma, param$tau2)
names(theta_real) <- nombres

# Censura de y por la izquierda en kappa
#   cens_y = 1 si y es observado, 0 si está censurado (y queda igual a kappa)
#   y_real guarda el valor verdadero, solo para validar
censurar_y <- function(df, kappa) {
  df$y_real <- df$y
  df$cens_y <- as.integer(df$y > kappa)
  df$y[df$cens_y == 0] <- kappa
  df
}

# Parámetros de un ajuste en un vector (mismo orden)
extraer_parametros <- function(fit) {
  c(as.vector(fit$beta), fit$sigma2,
    fit$D[lower.tri(fit$D, diag = TRUE)],
    as.vector(fit$phi), as.vector(fit$gamma), fit$tau2)
}

# Ajuste del modelo a una muestra con censura en y
ajustar <- function(long, surv, init = list(), tol) {
  em_jm(y ~ tiempo + trt,
        random       = ~ tiempo,
        group        = "id",
        data         = long,
        cens_y       = "cens_y",
        formula_surv = Surv(Time, delta) ~ trt,
        data_surv    = surv,
        tol          = tol,
        init         = init,
        calcular_se  = TRUE)
}


# ---- 1. Lo que hace cada núcleo con una muestra ------------------------
# Es el mismo contenido del bucle for, pero dentro de una función de r
correr_muestra <- function(r) {

  archivo <- file.path(carpeta, sprintf("muestra_%03d.rds", r))
  if (file.exists(archivo)) return(readRDS(archivo))     # ya estaba hecha

  # 1. Simular y censurar
  set.seed(1000 + r)                                      # semilla distinta por muestra
  datos      <- simular_conjunto(n, param, tasa_cens = tasa20)
  datos$long <- censurar_y(datos$long, kappa)

  # 2. Estimar (si falla, se guarda el mensaje de error)
  t0  <- Sys.time()
  fit <- tryCatch(ajustar(datos$long, datos$surv, tol = tol_ajuste),
                  error = function(e) conditionMessage(e))
  seg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  ok <- !is.character(fit)
  
  est_r <- if (ok) extraer_parametros(fit) else rep(NA, length(nombres))
  se_r  <- if (ok && !is.null(fit$se)) as.vector(fit$se$se) else rep(NA, length(nombres))
  
  res <- list(
    r           = r,
    muestra     = datos,
    ajuste      = if (ok) fit else NULL,
    estimacion  = est_r,
    se          = se_r,                       # error estándar de Meilijson
    li_95       = est_r - 1.96 * se_r,        # intervalo de Wald al 95%
    ls_95       = est_r + 1.96 * se_r,
    iteraciones = if (ok) fit$iter else NA,
    tiempo      = seg,
    cens_y_prop = mean(datos$long$cens_y == 0),
    cens_t_prop = mean(datos$surv$delta == 0),
    error       = if (ok) NA else fit
  )

  # 3. Guardar el resultado de esta muestra
  saveRDS(res, archivo)
  res
}


# ---- 2. Ejecutar en paralelo -------------------------------------------
dir.create(carpeta, showWarnings = FALSE)

cl <- makeCluster(n_nucleos)

# Cada núcleo es una sesión de R nueva: se le da la carpeta de trabajo,
# se cargan las funciones (incluido sourceCpp) y se le pasan los objetos
invisible(clusterCall(cl, setwd, getwd()))
invisible(clusterEvalQ(cl, { source("R/em_jm_censura.R"); NULL }))
clusterExport(cl, c("n", "param", "tasa20", "kappa", "tol_ajuste", "carpeta",
                    "nombres", "censurar_y", "extraer_parametros", "ajustar",
                    "correr_muestra"))

inicio <- Sys.time()
resultados <- parLapplyLB(cl, 1:R, correr_muestra)   # LB: reparte según quién termina primero
Sys.time() - inicio

stopCluster(cl)


# ---- 3. Juntar los resultados (mismos objetos que la versión secuencial)
muestras     <- lapply(resultados, `[[`, "muestra")
ajustes      <- lapply(resultados, `[[`, "ajuste")
estimaciones <- do.call(rbind, lapply(resultados, `[[`, "estimacion"))
colnames(estimaciones) <- nombres
iteraciones  <- sapply(resultados, `[[`, "iteraciones")
tiempos      <- sapply(resultados, `[[`, "tiempo")
cens_y_prop  <- sapply(resultados, `[[`, "cens_y_prop")
cens_t_prop  <- sapply(resultados, `[[`, "cens_t_prop")
errores      <- sapply(resultados, `[[`, "error")
errores_meilij <- do.call(rbind, lapply(resultados, `[[`, "se"))
li_95          <- do.call(rbind, lapply(resultados, `[[`, "li_95"))
ls_95          <- do.call(rbind, lapply(resultados, `[[`, "ls_95"))
colnames(errores_meilij) <- colnames(li_95) <- colnames(ls_95) <- nombres

saveRDS(list(kappa = kappa, muestras = muestras, ajustes = ajustes,
             estimaciones = estimaciones,
             errores_meilij = errores_meilij, li_95 = li_95, ls_95 = ls_95,
             iteraciones = iteraciones, tiempos = tiempos,
             cens_y_prop = cens_y_prop, cens_t_prop = cens_t_prop),
        "V1_simulacion_censura_y-0p.rds")


# ---- 4. Chequeos -------------------------------------------------------
summary(iteraciones)     # ningún ajuste debería llegar a max_iter (10000)
summary(tiempos)         # segundos por ajuste
summary(cens_y_prop)     # ≈ 10%
summary(cens_t_prop)     # ≈ 20%
sum(is.na(estimaciones[, 1]))   # muestras que fallaron
errores[!is.na(errores)]        # mensajes de error, si los hubo
sum(is.na(errores_meilij[, 1]))   # muestras sin error estándar


# ---- 5. Resumen del estudio --------------------------------------------
#estimaciones <- readRDS("simulacion_censura_y-20p_tol4.rds")

desvio <- sweep(estimaciones, 2, theta_real)          # theta_hat_r - theta real

# TRUE si el intervalo de la muestra r contiene el valor real
cubre <- sweep(li_95, 2, theta_real, "<=") & sweep(ls_95, 2, theta_real, ">=")

resumen_cy <- data.frame(
  real         = theta_real,
  media        = colMeans(estimaciones, na.rm = TRUE),
  sesgo        = colMeans(desvio, na.rm = TRUE),
  sd_mc        = apply(estimaciones, 2, sd, na.rm = TRUE),
  se_meilijson = colMeans(errores_meilij, na.rm = TRUE),
  rmse         = sqrt(colMeans(desvio^2, na.rm = TRUE)),
  cobertura    = colMeans(cubre, na.rm = TRUE),
  largo_ic     = colMeans(ls_95 - li_95, na.rm = TRUE)
)

round(resumen_cy, 4)

saveRDS(resumen_cy, "V1_simulacion_censura_y_resumen-0p.rds")
