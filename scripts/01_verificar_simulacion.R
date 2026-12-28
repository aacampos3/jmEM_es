
source("R/simulacion.R")

# =====================================================================
# Ejemplo de uso
# =====================================================================
tasa20 <- calibrar_censura(0.20, param)
tasa50 <- calibrar_censura(0.50, param)

set.seed(123)
datos <- simular_conjunto(n = 200, param, tasa_cens = tasa20)

head(datos$long)
head(datos$surv)
mean(datos$surv$delta == 0)          # proporción de censura
summary(as.vector(table(datos$long$id)))   # visitas por sujeto

# Segundo conjunto: todo observado (δ_i = 1 para todos)
set.seed(123)
datos_comp <- simular_completo(n = 200, param)

table(datos_comp$surv$delta)                    # todos 1
all(datos_comp$surv$Time == datos_comp$surv$Tstar)
summary(as.vector(table(datos_comp$long$id)))
lista_comp <- a_lista(datos_comp)               # entrada para el EM
str(lista_comp[[1]])


# =====================================================================
# Verificaciones del generador (con n grande)
# =====================================================================
set.seed(1)
grande <- simular_conjunto(n = 20000, param, tasa_cens = tasa20)
w_star <- log(grande$surv$Tstar)
trt    <- grande$surv$trt

# (a) Media y varianza marginal de log T*: v'γ y φ'Dφ + τ²  (bloque (4) de la propuesta)
c(empirica = mean(w_star[trt == 0]), teorica = param$gamma[1])
c(empirica = var(w_star[trt == 0]),
  teorica  = drop(t(param$phi) %*% param$D %*% param$phi) + param$tau2)

# (b) Cov(b_i, log T*_i) = D φ
rbind(empirica = cov(grande$b, w_star)[, 1],
      teorica  = drop(param$D %*% param$phi))

# (c) Modelos separados (comparación preliminar, no el modelo conjunto)
library(nlme)
library(survival)

fit_lme <- lme(y ~ tiempo + trt, random = ~ tiempo | id, data = datos$long)
fixef(fit_lme)            # comparar con param$beta

fit_aft <- survreg(Surv(Time, delta) ~ trt, data = datos$surv, dist = "lognormal")
coef(fit_aft)             # comparar con param$gamma
fit_aft$scale^2           # estima φ'Dφ + τ² (no τ²), pues ignora b_i

set.seed(123)
datos_comp <- simular_completo(n = 200, param)




tasa20 <- calibrar_censura(0.20, param)

set.seed(123)
datos_comp <- simular_completo(n = 200, param)

set.seed(456)
datos_cens <- censurar(datos_comp, tasa_cens = tasa20)

mean(datos_cens$surv$delta == 0)   # proporción de censura
