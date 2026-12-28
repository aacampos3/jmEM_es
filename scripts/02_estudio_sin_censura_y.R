# =====================================================================
# Estudio de simulación: 50 muestras + bootstrap en cada muestra
#
#   Para cada réplica r = 1, ..., R:
#     1. Simular una muestra nueva con los parámetros verdaderos
#     2. Estimar con em_jm (estimaciones + errores estándar del score)
#     3. Bootstrap dentro de esa misma muestra (B remuestras de sujetos)
#
#   Al final se compara, para cada parámetro:
#     sd_mc    : desviación estándar de los R estimadores (referencia)
#     se_score : promedio de los R errores estándar del score
#     se_boot  : promedio de los R errores estándar bootstrap
# =====================================================================

source("R/em_jm.R")   # solo funciones (sin ejecuciones)


# ---- 0. Configuración --------------------------------------------------
R   <- 50      # número de muestras simuladas
n   <- 200     # sujetos por muestra
B   <- 100     # remuestras bootstrap por muestra
tol <- 1e-5    # tolerancia del EM

tasa20 <- calibrar_censura(0.20, param)

nombres <- c("beta0", "beta1", "beta2", "sigma2", "D11", "D21", "D22",
             "phi1", "phi2", "gamma0", "gamma1", "tau2")

# Valores verdaderos, en el mismo orden que compute_se
theta_real <- c(param$beta, param$sigma2,
                param$D[lower.tri(param$D, diag = TRUE)],
                param$phi, param$gamma, param$tau2)
names(theta_real) <- nombres

# Parámetros de un ajuste en un vector (mismo orden)
extraer_parametros <- function(fit) {
  c(as.vector(fit$beta), fit$sigma2,
    fit$D[lower.tri(fit$D, diag = TRUE)],
    as.vector(fit$phi), as.vector(fit$gamma), fit$tau2)
}

# Ajuste del modelo a una muestra
ajustar <- function(long, surv, init = list()) {
  em_jm(y ~ tiempo + trt,
        random       = ~ tiempo,
        group        = "id",
        data         = long,
        formula_surv = Surv(Time, delta) ~ trt,
        data_surv    = surv,
        tol          = tol,
        init         = init)
}

# Valores iniciales desde un ajuste (para que el bootstrap converja más rápido)
init_desde <- function(fit) {
  list(beta = as.vector(fit$beta), sigma2 = fit$sigma2, D = fit$D,
       phi = as.vector(fit$phi), gamma = as.vector(fit$gamma), tau2 = fit$tau2)
}


# ---- 1. R muestras: estimación + error estándar del score --------------
muestras      <- vector("list", R)
ajustes       <- vector("list", R)
estimaciones  <- matrix(NA, R, length(nombres), dimnames = list(NULL, nombres))
errores_score <- matrix(NA, R, length(nombres), dimnames = list(NULL, nombres))

inicio <- Sys.time()

for (r in 1:R) {
  
  set.seed(1000 + r)                                  # semilla distinta por muestra
  muestras[[r]] <- simular_conjunto(n, param, tasa_cens = tasa20)
  
  fit <- tryCatch(ajustar(muestras[[r]]$long, muestras[[r]]$surv),
                  error = function(e) NULL)
  
  if (!is.null(fit)) {
    ajustes[[r]]       <- fit
    estimaciones[r, ]  <- extraer_parametros(fit)
    errores_score[r, ] <- fit$se$se
  }
  
  cat("muestra", r, "de", R, "\n")
}

Sys.time() - inicio

saveRDS(list(muestras = muestras, ajustes = ajustes,
             estimaciones = estimaciones, errores_score = errores_score),
        "simulacion_paso1.rds")


# ---- 2. Bootstrap dentro de cada muestra -------------------------------
se_boot <- matrix(NA, R, length(nombres), dimnames = list(NULL, nombres))

inicio <- Sys.time()

for (r in 1:R) {
  
  if (is.null(ajustes[[r]])) next                     # si la muestra falló, se salta
  
  set.seed(5000 + r)
  init_r <- init_desde(ajustes[[r]])
  
  replicas <- vector("list", B)
  
  for (b in 1:B) {
    d <- remuestrear_sujetos(muestras[[r]]$long, muestras[[r]]$surv)
    replicas[[b]] <- tryCatch(ajustar(d$long, d$surv, init = init_r),
                              error = function(e) NULL)
  }
  
  se_boot[r, ] <- resumir_bootstrap(replicas)$sd_boot
  
  saveRDS(se_boot, "simulacion_se_boot.rds")          # guarda el avance
  cat("bootstrap de la muestra", r, "de", R, "\n")
}

Sys.time() - inicio


# ---- 3. Resumen del estudio --------------------------------------------
desvio <- sweep(estimaciones, 2, theta_real)          # theta_hat_r - theta real

se_boot <- readRDS("simulacion_se_boot.rds")

resumen_mc <- data.frame(
  real      = theta_real,
  media     = colMeans(estimaciones, na.rm = TRUE),
  sesgo     = colMeans(desvio, na.rm = TRUE),
  sd_mc     = apply(estimaciones, 2, sd, na.rm = TRUE),
  se_score  = colMeans(errores_score, na.rm = TRUE),
  se_boot   = colMeans(se_boot, na.rm = TRUE),
  cobertura = colMeans(abs(desvio) <= 1.96 * errores_score, na.rm = TRUE)
)

round(resumen_mc, 4)
