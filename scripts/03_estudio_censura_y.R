# =====================================================================
# Estudio de simulación con censura en y: R muestras
#
#   Para cada réplica r = 1, ..., R:
#     1. Simular una muestra nueva con los parámetros verdaderos
#        (censura del tiempo de evento ≈ 20%)
#     2. Censurar y por la izquierda en el límite de detección kappa
#        (≈ 10% de las mediciones)
#     3. Estimar con em_jm (solo estimaciones, sin errores estándar)
#
#   Al final se resume, para cada parámetro:
#     real, media, sesgo, sd_mc (desviación estándar de los R estimadores)
#     y rmse (raíz del error cuadrático medio)
# =====================================================================

source("R/em_jm_censura.R")   # solo funciones (sin ejecuciones)


# ---- 0. Configuración --------------------------------------------------
R          <- 100      # número de muestras simuladas
n          <- 100     # sujetos por muestra
prop_cy    <- 0.05    # proporción objetivo de censura en y
tol_ajuste <- 1e-3    # tolerancia del EM

tasa20 <- calibrar_censura(0.20, param)   # censura del tiempo de evento

# Límite de detección kappa: se fija UNA vez, con una muestra grande,
# para que todas las muestras usen el mismo kappa (como un límite de laboratorio)
set.seed(20261211)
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
        calcular_se  = FALSE)
}

# Matriz vacía R x 12 con nombres
matriz_vacia <- function() {
  matrix(NA, R, length(nombres), dimnames = list(NULL, nombres))
}


# ---- 1. R muestras: simulación, censura y estimación -------------------
muestras     <- vector("list", R)
ajustes      <- vector("list", R)
estimaciones <- matriz_vacia()
iteraciones  <- rep(NA, R)
tiempos      <- rep(NA, R)                 # segundos por ajuste
cens_y_prop  <- rep(NA, R)                 # proporción de y censurada
cens_t_prop  <- rep(NA, R)                 # proporción de tiempos censurados

inicio <- Sys.time()

for (r in 1:R) {
  
  # 1. Simular y censurar
  set.seed(1000 + r)                                    # semilla distinta por muestra
  datos      <- simular_conjunto(n, param, tasa_cens = tasa20)
  datos$long <- censurar_y(datos$long, kappa)
  muestras[[r]] <- datos
  
  cens_y_prop[r] <- mean(datos$long$cens_y == 0)
  cens_t_prop[r] <- mean(datos$surv$delta == 0)
  
  # 2. Estimar (si falla, se muestra el error y se sigue con la siguiente)
  t0  <- Sys.time()
  fit <- tryCatch(ajustar(datos$long, datos$surv, tol = tol_ajuste),
                  error = function(e) {
                    cat("Error en muestra", r, ":", conditionMessage(e), "\n")
                    NULL
                  })
  tiempos[r] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  
  if (!is.null(fit)) {
    ajustes[[r]]      <- fit
    estimaciones[r, ] <- extraer_parametros(fit)
    iteraciones[r]    <- fit$iter
  }
  
  cat(sprintf("muestra %d de %d | censura y: %.1f%% | censura T: %.1f%% | %d iter | %.0f s\n",
              r, R, 100 * cens_y_prop[r], 100 * cens_t_prop[r],
              iteraciones[r], tiempos[r]))
  
  # 3. Guardar el avance después de cada muestra
  saveRDS(list(kappa = kappa, muestras = muestras, ajustes = ajustes,
               estimaciones = estimaciones, iteraciones = iteraciones,
               tiempos = tiempos, cens_y_prop = cens_y_prop,
               cens_t_prop = cens_t_prop),
          "simulacion_censura_y-5p.rds")
}

Sys.time() - inicio


# ---- 2. Chequeos -------------------------------------------------------
summary(iteraciones)     # ningún ajuste debería llegar a max_iter (10000)
summary(cens_y_prop)     # ≈ 10%
summary(cens_t_prop)     # ≈ 20%
sum(is.na(estimaciones[, 1]))   # muestras que fallaron


# ---- 3. Resumen del estudio --------------------------------------------
desvio <- sweep(estimaciones, 2, theta_real)          # theta_hat_r - theta real

resumen_cy <- data.frame(
  real  = theta_real,
  media = colMeans(estimaciones, na.rm = TRUE),
  sesgo = colMeans(desvio, na.rm = TRUE),
  sd_mc = apply(estimaciones, 2, sd, na.rm = TRUE),
  rmse  = sqrt(colMeans(desvio^2, na.rm = TRUE))
)

round(resumen_cy, 4)

saveRDS(resumen_cy, "simulacion_censura_y_resumen-5p.rds")