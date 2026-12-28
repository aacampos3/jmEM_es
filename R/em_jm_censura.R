library(purrr)
library(Rcpp)
library(RcppArmadillo)
library(ks)
library(tmvtnorm)
library(mvtnorm)
library(tidyverse)
library(MomTrunc)
library(survival)

source("R/simulacion.R")
sourceCpp("src/e_step_cens.cpp")
source("R/loglik_censura.R")



# E-step ------------------------------------------------------------------

particionar_sujeto <- function(group, beta, sigma2, D, phi, gamma, tau2) {
  
  y   <- group$y
  X   <- group$X
  Z   <- group$Z
  v   <- as.vector(group$v)
  w   <- group$w
  n_i <- length(y)
  
  # Vector aumentado (y_i, w_i*) y su distribución normal
  y_aum  <- c(y, w)                                   # largo n_i + 1
  mu_aum <- c(as.vector(X %*% beta), sum(v * gamma))
  Z_aum  <- rbind(Z, t(phi))                          # (n_i + 1) x q
  Sigma_aum <- Z_aum %*% D %*% t(Z_aum) + diag(c(rep(sigma2, n_i), tau2))
  
  # Qué está censurado y en qué intervalo
  cens_aum <- c(group$q_cens, group$delta)             # 1 = censurado
  lower    <- c(rep(-Inf, n_i), w)                    # y: -Inf ; w*: w_i
  upper    <- c(y, Inf)                               # y: kappa (guardado en y) ; w*: Inf
  
  o   <- which(cens_aum == 1)                         # posiciones observadas
  cen <- which(cens_aum == 0)                         # posiciones censuradas
  
  # Distribución del bloque censurado dado el observado
  if (length(cen) == 0) {
    mu_cond    <- NULL                                # nada censurado
    Sigma_cond <- NULL
  } else if (length(o) == 0) {
    mu_cond    <- mu_aum[cen]                         # todo censurado: marginal
    Sigma_cond <- Sigma_aum[cen, cen, drop = FALSE]
  } else {
    S_oo_inv <- solve(Sigma_aum[o, o, drop = FALSE])
    S_co     <- Sigma_aum[cen, o, drop = FALSE]
    
    mu_cond    <- as.vector(mu_aum[cen] + S_co %*% S_oo_inv %*% (y_aum[o] - mu_aum[o]))
    Sigma_cond <- Sigma_aum[cen, cen, drop = FALSE] - S_co %*% S_oo_inv %*% t(S_co)
  }
  
  list(y_aum = y_aum, mu_aum = mu_aum, Z_aum = Z_aum, Sigma_aum = Sigma_aum,
       o = o, cen = cen,
       lower = lower[cen], upper = upper[cen],
       mu_cond = mu_cond, Sigma_cond = Sigma_cond)
}

#momentos_sujeto <- function(part) {
#  
#  y_aum <- part$y_aum
#  cen   <- part$cen
#  
#  # Sin censura: los momentos son los valores observados
#  if (length(cen) == 0) {
#    return(list(E_y  = y_aum,
#                E_yy = y_aum %*% t(y_aum)))
#  }
#  
#  # Momentos de la normal truncada del bloque censurado
#  Sigma_c <- (part$Sigma_cond + t(part$Sigma_cond)) / 2          # simetrizar
#  mt <- tmvtnorm::mtmvnorm(mean  = part$mu_cond,
#                           sigma = Sigma_c,
#                           lower = part$lower,
#                           upper = part$upper)
#  
#  m_c  <- as.vector(mt$tmean)                                     # E[y_c]
#  E_cc <- mt$tvar + m_c %*% t(m_c)                                # E[y_c y_c']
#  
#  # Rellenar en las posiciones originales
#  E_y      <- y_aum
#  E_y[cen] <- m_c
#  
#  E_yy <- E_y %*% t(E_y)              # bloques oo y oc ya quedan bien
#  E_yy[cen, cen] <- E_cc              # el bloque cc lleva además la varianza truncada
#  
#  list(E_y = E_y, E_yy = E_yy)
#}

momentos_sujeto <- function(part) {
  
  y_aum <- part$y_aum
  cen   <- part$cen
  
  # Sin censura: los momentos son los valores observados
  if (length(cen) == 0) {
    return(list(E_y  = y_aum,
                E_yy = y_aum %*% t(y_aum)))
  }
  
  # Momentos de la normal truncada del bloque censurado (MomTrunc)
  Sigma_c <- (part$Sigma_cond + t(part$Sigma_cond)) / 2
  mt <- MomTrunc::meanvarTMD(lower = part$lower,
                             upper = part$upper,
                             mu    = part$mu_cond,
                             Sigma = Sigma_c,
                             dist  = "normal")
  
  m_c  <- as.vector(mt$mean)          # E[y_c]
  E_cc <- mt$EYY                      # E[y_c y_c']: ya es el segundo momento
  E_cc <- (E_cc + t(E_cc)) / 2        # simetrizar
  
  # Rellenar en las posiciones originales (igual que antes)
  E_y      <- y_aum
  E_y[cen] <- m_c
  
  E_yy <- E_y %*% t(E_y)
  E_yy[cen, cen] <- E_cc
  
  list(E_y = E_y, E_yy = E_yy)
}

e_step <- function(groups, beta, sigma2, D, gamma, phi, tau2){
  
  n <- length(groups)
  
  expectations <- list()
  
  for(i in 1:n){
    
    group <- groups[[i]]
    
    #print(group)
    
    y <- group$y
    X <- group$X
    Z <- group$Z
    v <- as.vector(group$v)
    w <- group$w
    delta <- group$delta
    
    part <- particionar_sujeto(group = group, 
                               beta = beta, 
                               sigma2 = sigma2,
                               D = D, 
                               gamma = gamma,
                               phi = phi,
                               tau2 = tau2)
    
    mom  <- momentos_sujeto(part)
    
    n_i <- length(groups[[i]]$y)
    
    E_y     <- mom$E_y[1:n_i]                   # E[y_i | ·]
    #E_yy    <- mom$E_yy[1:n_i, 1:n_i]           # E[y_i y_i' | ·]
    E_yy <- mom$E_yy[seq_len(n_i), seq_len(n_i), drop = FALSE]
    w1_hat  <- mom$E_y[n_i + 1]                 # E[w_i* | ·]
    w2_hat  <- mom$E_yy[n_i + 1, n_i + 1]       # E[w_i*^2 | ·]
    E_yw    <- mom$E_yy[1:n_i, n_i + 1]         # E[y_i w_i* | ·]
    
    #V <- solve( solve(D) + sigma2^(-1) *  t(Z) %*% Z)
    #m <- sigma2^(-1) * V %*% t(Z) %*% (y - X %*% beta)
    
    #eta <- t(v) %*% gamma + t(phi) %*% m
    #s2 <- tau2 + t(phi) %*% V %*% phi
    
    #alpha <- (w - eta)/sqrt(s2)
    
    #lambda <- function(alpha){
    #  return( dnorm(alpha)/( 1 - pnorm(alpha)) )
    #}
    
    #w1_hat <- as.numeric( delta * w + (1 - delta) * (eta +  sqrt(s2) * lambda(alpha) ) )
    #w2_hat <- as.numeric( delta * w^2 + (1 - delta) * (s2 + eta^2 + 2 * eta * sqrt(s2) * lambda(alpha) + s2 * alpha * lambda(alpha)))
    
    #A <- solve(solve(D) + sigma2^(-1) * t(Z) %*% Z + tau2^(-1) * phi %*% t(phi))
    
    R_inv <- solve(diag(c(rep(sigma2, n_i), tau2)))
    
    A <- solve(solve(D) + t(part$Z_aum) %*% R_inv %*% part$Z_aum)
    
    #print(A)
    
    K <- A %*% t(part$Z_aum) %*% R_inv
    
    
    b_hat <- K %*% (mom$E_y - part$mu_aum)
    
    #print(b_hat)
    
    B_hat <- A + K %*% (mom$E_yy - mom$E_y %*% t(mom$E_y)) %*% t(K) + b_hat %*% t(b_hat)
    
    y_b_hat <- (mom$E_yy - mom$E_y %*% t(part$mu_aum)) %*% t(K)
    
    #a <- sigma2^(-1) * A %*% t(Z) %*% (y - X %*% beta) - tau2^(-1) * A %*% phi %*% t(v) %*% gamma
    
    #c <- tau2^(-1) * A %*% phi
    
    #b_hat <- a + c * w1_hat
    
    #B_hat <- A +  c %*% t(c) * (w2_hat - w1_hat^2) + b_hat %*% t(b_hat)
    
    #g_hat <- a * w1_hat + c * w2_hat
    
    E_yb  <- y_b_hat[1:n_i, , drop = FALSE]
    g_hat <- matrix(y_b_hat[n_i + 1, ], ncol = 1) 
    
    expectations[[i]] <- list(
      w1_hat = w1_hat,
      w2_hat = w2_hat,
      b_hat  = b_hat,
      B_hat  = B_hat,
      g_hat  = g_hat,
      E_y    = E_y,     
      E_yy   = E_yy,     
      E_yb   = E_yb     
    )
    
  }
  
  return(expectations)
}




# 1. Compute auxilary variables -------------------------------------------


# 2. Updates functions ----------------------------------------------------


update_beta <- function(groups, expectations){
  
  n <- length(groups)
  
  p <- ncol(groups[[1]]$X)
  
  sum_xtx <- matrix(0, nrow = p, ncol = p)
  sum_xty <- matrix(0, nrow = p, ncol = 1) 
  
  
  for(i in 1:n){
    
    group <- groups[[i]]
    
    X <- group$X
    #y <- group$y
    Z <- group$Z
    b_hat <- expectations[[i]]$b_hat
    E_y <- expectations[[i]]$E_y
    
    sum_xtx <- sum_xtx + t(X) %*% X
    sum_xty <- sum_xty + t(X) %*% (E_y - Z %*% b_hat)
  }
  
  beta <- solve(sum_xtx) %*% sum_xty
}

update_D <- function(expectations, n){
  
  q <- ncol(expectations[[1]]$B_hat)
  
  sum_Bhat <- matrix(0, nrow = q, ncol = q)
  
  for(i in 1:n){
    
    sum_Bhat <- sum_Bhat + expectations[[i]]$B_hat
  }
  
  D_hat <- (1/n) * sum_Bhat
}

update_phi_gamma <- function(groups, expectations, D){
  
  q <- ncol(groups[[1]]$Z)
  p <- length(groups[[1]]$v)
  
  n <- length(groups)
  
  
  sum_B <- D * n
  
  sum_bvt <- matrix(0, q, p)
  sum_vvt <- matrix(0, p, p)
  sum_vbt <- matrix(0, p, q)
  sum_g   <- matrix(0, q, 1)
  sum_vw1 <- matrix(0, p, 1)
  
  for(i in 1:n){
    
    expectation <- expectations[[i]]
    
    b_hat <- expectation$b_hat
    w1_hat <- expectation$w1_hat
    g_hat <- expectation$g_hat
    
    v <- as.vector(groups[[i]]$v)
    
    sum_bvt <- sum_bvt + b_hat %*% t(v)
    sum_vvt <- sum_vvt + v %*% t(v)
    sum_vbt <- sum_vbt + v %*% t(b_hat)
    sum_g <- sum_g + g_hat
    sum_vw1 <- sum_vw1 + w1_hat * v
  }
  
  phi <- solve(sum_B - sum_bvt %*% solve(sum_vvt) %*% sum_vbt) %*% (sum_g - sum_bvt %*% solve(sum_vvt) %*% sum_vw1)
  
  gamma <- solve(sum_vvt) %*% (sum_vw1 - sum_vbt %*% phi)
  
  return(list(
    phi = phi, 
    gamma = gamma
  ))
  
}

update_sigma2 <- function(groups, expectations, beta, N){
  
  sum_sigma2 <- 0
  
  n <- length(groups) 
  
  for(i in 1:n){
    
    group <- groups[[i]]
    
    #y <- group$y
    X <- group$X
    Z <- group$Z
    
    expectation <- expectations[[i]]
    
    B_hat <- expectation$B_hat
    b_hat <- expectation$b_hat
    E_yy <- expectation$E_yy
    E_y <- expectation$E_y
    E_yb <- expectation$E_yb
    
    sum_aux1 <- sum(diag(E_yy)) + sum(diag(t(Z) %*% Z %*% B_hat)) + t(beta) %*% t(X) %*% X %*% beta 
    sum_aux2 <- - 2 * t(beta) %*% t(X) %*% E_y - 2 * sum(diag(Z %*% t(E_yb))) + 2 * t(beta) %*% t(X) %*% Z %*% b_hat
    
    sum_sigma2 <- sum_sigma2 + sum_aux1 + sum_aux2
  }
  
  return(as.numeric(sum_sigma2/N))
  
}

update_tau2 <- function(groups, expectations, gamma, phi){
  
  sum_tau2 <- 0
  
  n <- length(groups) 
  
  for(i in 1:n){
    
    v <- as.vector(groups[[i]]$v)
    
    expectation <- expectations[[i]]
    
    w1_hat <- expectation$w1_hat
    w2_hat <- expectation$w2_hat
    B_hat <- expectation$B_hat
    g_hat <- expectation$g_hat
    b_hat <- expectation$b_hat
    
    
    aux1 <- w2_hat + (t(v) %*% gamma)^2 + t(phi) %*% B_hat %*% phi 
    aux2 <- - 2 * t(phi) %*% g_hat + 2 * t(phi) %*% b_hat %*% t(v) %*% gamma - 2 * w1_hat %*% t(v) %*% gamma
    
    sum_tau2 <- sum_tau2 + aux1 + aux2
    
    
    
  }
  
  return(as.numeric(sum_tau2/n))
  
}

# Actualiza gamma dejando phi fijo (ecuación gamma_cero con phi conocido)
update_gamma_given_phi <- function(groups, expectations, phi){
  
  p <- length(groups[[1]]$v)
  q <- length(phi)
  n <- length(groups)
  
  sum_vvt <- matrix(0, p, p)
  sum_vbt <- matrix(0, p, q)
  sum_vw1 <- matrix(0, p, 1)
  
  for(i in 1:n){
    v <- as.vector(groups[[i]]$v)
    b_hat  <- expectations[[i]]$b_hat
    w1_hat <- expectations[[i]]$w1_hat
    
    sum_vvt <- sum_vvt + v %*% t(v)
    sum_vbt <- sum_vbt + v %*% t(b_hat)
    sum_vw1 <- sum_vw1 + w1_hat * v
  }
  
  gamma <- solve(sum_vvt) %*% (sum_vw1 - sum_vbt %*% phi)
  return(gamma)
}


tr <- function(M) sum(diag(as.matrix(M)))

compute_se <- function(groups, expectations, beta, sigma2, D, phi, gamma, tau2){
  
  p <- ncol(groups[[1]]$X)
  q <- ncol(groups[[1]]$Z)
  n <- length(groups)
  r <- length(groups[[1]]$v)
  k <- p + 1 + q * (q + 1) / 2 + q + r + 1
  
  score <- matrix(0, nrow = k, ncol = 1)
  I_emp     <- matrix(0, nrow = k, ncol = k)
  
  D_inv <- solve(D)
  
  for(i in 1:n){
    
    
    X <- groups[[i]]$X
    Z  <- groups[[i]]$Z
    y  <- groups[[i]]$y
    v  <- as.vector(groups[[i]]$v)
    
    B_hat <- expectations[[i]]$B_hat
    b_hat <- expectations[[i]]$b_hat
    w1_hat <- expectations[[i]]$w1_hat
    w2_hat <- expectations[[i]]$w2_hat
    g_hat <- expectations[[i]]$g_hat
    E_y <- expectations[[i]]$E_y
    E_yy <- expectations[[i]]$E_yy
    E_yb <- expectations[[i]]$E_yb
    
    # score beta
    si_beta <- (t(X) %*% E_y - t(X) %*% X %*% beta - t(X) %*% Z %*% b_hat) / sigma2
    
    # score sigma2
  aux_sigma2 <- tr(E_yy) - 2 * t(beta) %*% t(X) %*% E_y + t(beta) %*% t(X) %*% X %*% beta - 2 * tr(Z %*% t(E_yb)) + 2 * t(beta) %*% t(X) %*% Z %*% b_hat + tr(t(Z) %*% Z %*% B_hat)
    si_sigma2 <- -length(y) / (2 * sigma2) + aux_sigma2 / (2 * sigma2^2)
    
    # score D
    G <- 0.5 * (D_inv %*% (B_hat - D) %*% D_inv)
    M <- 2 * G - diag(diag(G), nrow = q)
    si_D <- M[lower.tri(M, diag = TRUE)]
    
    # score phi
    vg <- as.numeric(t(v) %*% gamma)
    si_phi <- (g_hat - B_hat %*% phi - vg * b_hat) / tau2
    
    # score gamma
    vg <- as.numeric(t(v) %*% gamma)          
    phib <- as.numeric(t(phi) %*% b_hat)
    si_gamma <- v * (w1_hat - vg - phib) / tau2
    
    aux1 <- w2_hat + (t(v) %*% gamma)^2 + t(phi) %*% B_hat %*% phi 
    aux2 <- - 2 * t(phi) %*% g_hat + 2 * t(phi) %*% b_hat %*% t(v) %*% gamma - 2 * w1_hat %*% t(v) %*% gamma
    si_tau2 <- -1/( 2 * tau2) + (aux1 + aux2) / ( 2 * tau2^2)
    
    # complete score
    s_i <- matrix(c(si_beta, si_sigma2, si_D, si_phi, si_gamma, si_tau2), ncol = 1)
    score <- score + s_i
    I_emp <- I_emp + s_i %*% t(s_i)
    
  }
  
  idx     <- which(lower.tri(D, diag = TRUE), arr.ind = TRUE)
  nombres <- c(paste0("beta", 0:(p - 1)), "sigma2",
               paste0("D", idx[, 1], idx[, 2]), 
               paste0("phi", 1:q),
               paste0("gamma", 0:(r - 1)),
               "tau2")
  
  rownames(score) <- nombres
  dimnames(I_emp) <- list(nombres, nombres)
  
  se <- sqrt(diag(solve(I_emp)))      
  
  return(list(
    score_beta = score,
    I_emp      = I_emp,
    se         = se
  ))
}









# Algorithm EM for Joint Models  -----------------------------------------------

em_jm <- function(formula, random = ~ 1, group, data, 
                  formula_surv, data_surv,
                  cens_y = NULL,
                  max_iter = 10000, tol = 1e-3,
                  init = list(
                    beta = NULL,
                    sigma2 = NULL,
                    D = NULL,
                    phi = NULL,
                    gamma = NULL,
                    tau2 = NULL
                  ),
                  fix_phi = FALSE,
                  calcular_se = TRUE,     # FALSE en el bootstrap
                  n_mc = 2000){           # simulaciones Monte Carlo para Louis
  
  # Build the response and fixed effects matrix
  # na.fail avoid deleting rows and misaligning matrix
  
  
  md <- model.frame(formula, data = data, na.action = na.fail)
  
  y <- model.response(md)
  X <- model.matrix(attr(md, "terms"), data = md)
  
  # Build random effect matrix
  md_random <- model.frame(random, data = data, na.action = na.fail)
  
  Z <- model.matrix(attr(md_random, "terms"), data = md_random)
  
  cens <- if (is.null(cens_y)) {
    rep(1, length(y))
  } else {
    data[[cens_y]]
  }
  
  #print(cens)
  
  
  # Create suvival data
  ms <- model.frame(formula_surv, data_surv)
  S <- model.response(ms)
  v <- model.matrix(formula_surv, data_surv)
  
  
  n <- length(unique(data[[group]]))
  N <- nrow(X)
  id <- data[[group]]
  id_surv <- data_surv[[group]]
  delta <- S[,2]
  
  # init values
  ajuste_lm <- lm(formula, data = data)
  
  beta <- if (is.null(init$beta)) {
    #rep(0, ncol(X))
    as.vector(coef(ajuste_lm))
  } else {
    init$beta
  }
  
  D <- if (is.null(init$D)) {
    diag(ncol(Z))
  } else {
    init$D
  }
  
  sigma2 <- if (is.null(init$sigma2)) {
    sigma(ajuste_lm)^2
  } else {
    init$sigma2
  }
  
  gamma <- if (is.null(init$gamma)) {
    rep(0, ncol(v))
  } else {
    init$gamma
  }
  
  tau2 <- if (is.null(init$tau2)) {
    1
  } else {
    init$tau2
  }
  
  phi <- if (is.null(init$phi)) {
    rep(0, ncol(Z))
  } else {
    init$phi
  }
  
  ## Checks data
  if (!is.character(group) || length(group) != 1L || !group %in% names(data)){
    stop("'group' must be the name of a column in 'data'.")
  }
  
  if (anyNA(id)){stop("The grouping variable contains missing values.")}
  
  if (!is.numeric(y) || !is.null(dim(y))) {stop("The responde must be a numeric vector")}
  
  if (!inherits(S, "Surv")) stop("formula_surv must be Surv(time, event) ~ covariates")
  
  if (anyDuplicated(id_surv)) stop("data_surv must have a single row per subject")
  
  if (!setequal(unique(id), id_surv)) stop("The subjects in `data` and `data_surv` do not match.")
  
  #
  ### Separate the observations for each group
  indexes <- split(seq_along(y), id, drop = TRUE)
  
  groups <- lapply(unique(id), function(idx){
    filas <- id == idx
    k <- which(id_surv == idx)
    list(
      y = y[filas],
      X = X[filas, , drop = FALSE],
      Z = Z[filas, , drop = FALSE],
      v = v[k, , drop = FALSE],
      w = log(S[k, "time"]),
      delta = unname(S[k, "status"]),
      q_cens = cens[filas])
  })
  
  #print(groups)
  
  i <- 1
  
  max_change <- 10
  
  while(i < max_iter & max_change > tol){
    
    cat(i, "\r")
    #print(max_change)
    
    
    #expectations <- e_step(groups, beta = beta, sigma2 = sigma2, D = D, 
    #                           gamma = gamma, phi = phi, tau2 = tau2
    #                           #mtmv = tmvtnorm::mtmvnorm
    #                       )
    
    mtmv_momtrunc <- function(mean, sigma, lower, upper) {
      r <- MomTrunc::meanvarTMD(lower = lower, upper = upper,
                                mu = mean, Sigma = sigma, dist = "normal")
      list(tmean = as.vector(r$mean), tvar = r$varcov)
    }
    
    expectations <- e_step_cpp(groups, beta, sigma2, D, gamma, phi, tau2,
                               mtmv = mtmv_momtrunc)
    
    beta_new <- update_beta(groups = groups, expectations = expectations)
    
    D_new <- update_D(expectations = expectations, n = n)
    
    if(fix_phi){
      phi_new   <- phi
      gamma_new <- update_gamma_given_phi(groups, expectations, phi)
    }
    
    else{
      list_phi_gamma <- update_phi_gamma(groups, expectations, D_new)
      
      phi_new <- list_phi_gamma$phi
      gamma_new <- list_phi_gamma$gamma
    }
    
    sigma2_new <- update_sigma2(groups, expectations, beta_new, N)
    
    tau2_new <- update_tau2(groups, expectations, gamma_new, phi_new)
    
    
    max_change <- max(
      abs(beta_new - beta),
      abs(D_new - D),
      abs(sigma2_new - sigma2),
      abs(phi - phi_new),
      abs(gamma - gamma_new),
      abs(tau2 - tau2_new)
    )
    
    beta <- beta_new
    D <- D_new
    sigma2 <- sigma2_new
    phi <- phi_new
    gamma <- gamma_new
    tau2 <- tau2_new
    
    i <- i + 1
  }
  
  n_iter <- i - 1                 # iteraciones usadas (i se reutiliza abajo)
  
  
  
  p <- ncol(groups[[1]]$X)
  q <- ncol(groups[[1]]$Z)
  r <- ncol(groups[[1]]$v)
  
  k <- p +              # beta
    q * (q + 1) / 2 +  # D
    1 +              # sigma2
    r +              # gamma
    1                # tau2
  
  if (!fix_phi) {
    k <- k + q          # phi
  }
  
  se_meilijson <- NULL
  #se_louis     <- NULL
  #se_sem       <- NULL
  
  expectations <- e_step(groups, beta = beta, sigma2 = sigma2, D = D,
                         gamma = gamma, phi = phi, tau2 = tau2)
  
  loglik_obs <- as.numeric(loglik_cens(
    groups = groups, 
    beta = beta, 
    sigma2 = sigma2, 
    D = D, 
    phi = phi, 
    gamma = gamma, 
    tau2 = tau2
  ))
  
  AIC <- -2 * loglik_obs + 2 * k
  BIC <- -2 * loglik_obs + log(n) * k
  
  if (calcular_se && !fix_phi) {
    
    # Esperanzas en theta_hat (no las de la última iteración)
    
    se_meilijson <- compute_se(groups, expectations, beta, sigma2, D, phi, gamma, tau2)
    #se_louis     <- compute_se_louis(groups, expectations, beta, sigma2, D, phi, gamma, tau2,
    #                                 n_mc = n_mc)
    #se_sem       <- compute_se_sem(groups, se_louis$E_H, beta, sigma2, D, phi, gamma, tau2)
  }
  
  return(list(
    beta = beta,
    D = D,
    sigma2 = sigma2,
    phi = phi, 
    gamma = gamma,
    tau2 = tau2,
    loglik_obs = as.numeric(loglik_obs),
    AIC = AIC,
    BIC = BIC, 
    se       = se_meilijson,
    #se_louis = se_louis,
    #se_sem   = se_sem,
    iter     = n_iter
  ))
  
  
}
