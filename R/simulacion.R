# =====================================================================
# Simulación de datos del modelo conjunto LME–AFT (Sección 5.3)
#
#   Longitudinal:  y_ij = β0 + β1 t_ij + β2 trt_i + b0i + b1i t_ij + e_ij
#   Supervivencia: log T*_i = γ0 + γ1 trt_i + φ1 b0i + φ2 b1i + ξ_i
#
#   b_i = (b0i, b1i) ~ N2(0, D),  e_ij ~ N(0, σ²),  ξ_i ~ N(0, τ²)
#
#   Es decir: X_i = [1, t, trt],  Z_i = [1, t],  v_i = (1, trt).
#   Se observa T_i = min(T*_i, C_i) y δ_i = 1{T*_i <= C_i}, y solo hay
#   mediciones longitudinales en las visitas anteriores a T_i.
# =====================================================================


# ---- 1. Parámetros verdaderos ---------------------------------------
# Escala pensada como sqrt(CD4) y tiempo en años.
param <- list(
  beta   = c(10, -0.5, 0.5),          # (intercepto, tiempo, trt)
  sigma2 = 0.25,                      # varianza del error longitudinal
  D      = matrix(c(1.00, 0.10,
                    0.10, 0.25), nrow = 2),  # cov. de (b0, b1)
  gamma  = c(1.0, 0.3),               # (intercepto, trt) en escala log T
  phi    = c(0.3, 1.0),               # asociación con (b0, b1); phi = 0 => independencia
  tau2   = 0.25                       # varianza de ξ
)


# ---- 2. Efectos aleatorios -------------------------------------------
# Si Z ~ N(0, I) y R = chol(D) (R'R = D), entonces Z %*% R ~ N(0, D).
generar_efectos <- function(n, D) {
  Z <- matrix(rnorm(n * ncol(D)), nrow = n)
  b <- Z %*% chol(D)
  colnames(b) <- c("b0", "b1")
  b
}


# ---- 3. Tiempos de evento y censura ----------------------------------
# Censura: C_i = min(Exp(tasa_cens), t_adm)
#   - t_adm  : fin administrativo del estudio
#   - tasa_cens = 0 => solo censura administrativa
generar_tiempos <- function(b, trt, param, tasa_cens = 0, t_adm = 8) {
  n <- length(trt)

  # log T*_i = v_i' γ + φ' b_i + ξ_i
  log_Tstar <- param$gamma[1] + param$gamma[2] * trt +
               as.vector(b %*% param$phi) +
               rnorm(n, sd = sqrt(param$tau2))
  Tstar <- exp(log_Tstar)

  # Censura aleatoria (si tasa_cens = 0 no hay: C = Inf), luego la administrativa
  C_aleatoria <- if (tasa_cens > 0) rexp(n, rate = tasa_cens) else rep(Inf, n)
  C <- pmin(C_aleatoria, t_adm)

  data.frame(
    id    = 1:n,
    trt   = trt,
    Tstar = Tstar,               # tiempo verdadero (latente, solo para validar)
    Time  = pmin(Tstar, C),      # tiempo observado
    delta = as.integer(Tstar <= C)
  )
}


# ---- 4. Mediciones longitudinales ------------------------------------
# Visitas en 0, paso, 2*paso, ... y solo las que ocurren antes de Time_i.
generar_longitudinal <- function(surv, b, param, paso = 0.5, t_adm = 8) {
  visitas <- seq(0, t_adm, by = paso)

  # Número de visitas de cada sujeto (las visitas están ordenadas,
  # así que las k primeras son las anteriores a Time_i)
  n_vis <- sapply(surv$Time, function(T) sum(visitas < T))

  id     <- rep(surv$id, times = n_vis)
  tiempo <- unlist(lapply(n_vis, function(k) visitas[seq_len(k)]))
  trt    <- surv$trt[id]

  # y_ij = X_ij' β + Z_ij' b_i + e_ij
  media <- param$beta[1] + param$beta[2] * tiempo + param$beta[3] * trt +
           b[id, "b0"] + b[id, "b1"] * tiempo
  y <- media + rnorm(length(id), sd = sqrt(param$sigma2))

  data.frame(id = id, tiempo = tiempo, trt = trt, y = y)
}


# ---- 5. Función principal --------------------------------------------
simular_conjunto <- function(n, param, tasa_cens = 0, t_adm = 8, paso = 0.5) {
  trt  <- rbinom(n, size = 1, prob = 0.5)
  b    <- generar_efectos(n, param$D)
  surv <- generar_tiempos(b, trt, param, tasa_cens, t_adm)
  long <- generar_longitudinal(surv, b, param, paso, t_adm)

  list(long = long, surv = surv, b = b)
}


# ---- 5b. Escenario con todo observado --------------------------------
# Sin censura de los tiempos de evento: C_i = Inf, por lo que T_i = T*_i y δ_i = 1.
# Las visitas longitudinales siguen el calendario 0, paso, ..., t_vis y se
# detienen en el evento (si T*_i > t_vis, el sujeto tiene todas las visitas).
# Así la única cantidad latente es b_i, y el modelo aumentado del Remark 1
# es un LME gaussiano sin censura.
simular_completo <- function(n, param, t_vis = 8, paso = 0.5) {
  trt  <- rbinom(n, size = 1, prob = 0.5)
  b    <- generar_efectos(n, param$D)
  surv <- generar_tiempos(b, trt, param, tasa_cens = 0, t_adm = Inf)
  long <- generar_longitudinal(surv, b, param, paso, t_adm = t_vis)

  list(long = long, surv = surv, b = b)
}


# ---- 6. Calibrar la tasa de censura ----------------------------------
# Busca tasa_cens tal que la proporción de censurados ≈ objetivo.
# Solo simula la parte de supervivencia, con una muestra grande.
calibrar_censura <- function(objetivo, param, t_adm = 8, n_grande = 50000) {
  set.seed(2026)
  trt <- rbinom(n_grande, 1, 0.5)
  b   <- generar_efectos(n_grande, param$D)
  u   <- runif(n_grande)          # se reutiliza: C = -log(u)/tasa

  prop_cens <- function(tasa) {
    log_Tstar <- param$gamma[1] + param$gamma[2] * trt +
                 as.vector(b %*% param$phi) + rnorm(n_grande, sd = sqrt(param$tau2))
    C <- pmin(-log(u) / tasa, t_adm)
    mean(exp(log_Tstar) > C)
  }

  set.seed(1); p0 <- prop_cens(1e-8)    # solo censura administrativa
  if (p0 > objetivo) {
    stop(sprintf("Solo la censura administrativa ya produce %.1f%%; reduce t_adm o gamma[1].",
                 100 * p0))
  }
  uniroot(function(tasa) { set.seed(1); prop_cens(tasa) - objetivo },
          interval = c(1e-8, 10))$root
}


# ---- 7. Formato por sujeto (útil para el algoritmo EM) ---------------
# Una lista con y_i, X_i, Z_i, v_i, w_i = log T_i y δ_i para cada sujeto.
a_lista <- function(datos) {
  long <- datos$long
  surv <- datos$surv
  lapply(surv$id, function(i) {
    d <- long[long$id == i, ]
    list(
      y     = d$y,
      X     = cbind(1, d$tiempo, d$trt),
      Z     = cbind(1, d$tiempo),
      v     = c(1, surv$trt[i]),
      w     = log(surv$Time[i]),
      delta = surv$delta[i]
    )
  })
}


# ---- 5c. Censurar un conjunto completo -------------------------------
# Toma los mismos sujetos (mismos b_i, trt, T*_i e y_ij) y solo agrega censura:
#   C_i = min(Exp(tasa_cens), t_adm),  T_i = min(T*_i, C_i),  δ_i = 1{T*_i <= C_i}
# y conserva solo las visitas anteriores al nuevo T_i.
censurar <- function(datos, tasa_cens, t_adm = 8) {
  surv <- datos$surv
  n    <- nrow(surv)
  
  # 1. Tiempos de censura
  C_aleatoria <- if (tasa_cens > 0) rexp(n, rate = tasa_cens) else rep(Inf, n)
  C <- pmin(C_aleatoria, t_adm)
  
  # 2. Tiempo observado e indicadora (Tstar no cambia)
  surv$Time  <- pmin(surv$Tstar, C)
  surv$delta <- as.integer(surv$Tstar <= C)
  
  # 3. Se eliminan las visitas posteriores al nuevo tiempo observado
  long <- datos$long
  long <- long[long$tiempo < surv$Time[long$id], ]
    
    list(long = long, surv = surv, b = datos$b)
}

