library(Rcpp)
library(RcppArmadillo)
library(mvtnorm)
library(numDeriv)
library(survival)
library(tidyverse)

source("R/simulacion.R")
source("R/louis_mc.R")
source("R/se_louis.R")
source("R/se_sem.R")
sourceCpp("src/e_step.cpp")

# Log-likelihood ----------------------------------------------------------

library(mvtnorm)

loglik <- function(group, beta, D, sigma2, phi, gamma, tau2){
  
  y <- group$y
  X <- group$X
  Z <- group$Z
  v <- as.vector(group$v)
  w <- group$w
  delta <- group$delta
  
  
  ni <- length(y)
  
  mean_vector <- as.vector(X %*% beta)
  Sigma <- Z %*% D %*% t(Z) + diag(ni) * sigma2
  ll_y <- dmvnorm(y, mean = mean_vector, Sigma, log = TRUE)
  
  V <- solve( solve(D) + sigma2^(-1) * t(Z) %*% Z)
  m <- sigma2^(-1) * V %*% t(Z) %*% (y - X %*% beta)
  
  eta <- t(v) %*% gamma + t(phi) %*% m
  s2 <- tau2 + t(phi) %*% V %*% phi
  
  alpha <- (w - eta) / sqrt(s2)
  
  if(delta == 1){
    ll_w <- dnorm(alpha, log = TRUE) - log(sqrt(s2))
  }
  
  else{
    ll_w <- log(1- pnorm(alpha))
  }
  
  return(ll_y + ll_w)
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
    y <- group$y
    Z <- group$Z
    b_hat <- expectations[[i]]$b_hat
    
    sum_xtx <- sum_xtx + t(X) %*% X
    sum_xty <- sum_xty + t(X) %*% (y - Z %*% b_hat)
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
    
    y <- group$y
    X <- group$X
    Z <- group$Z
    
    expectation <- expectations[[i]]
    
    B_hat <- expectation$B_hat
    b_hat <- expectation$b_hat
    
    sum_res <- sum((y - X%*% beta - Z %*% b_hat)^2)
    sum_diag <- sum(diag(t(Z) %*% Z %*% (B_hat - b_hat %*% t(b_hat))))
    
    sum_sigma2 <- sum_sigma2 + sum_diag + sum_res
  }
  
  return(sum_sigma2/N)
  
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

compute_se_beta <- function(groups, expectations, sigma2){
  
  p <- ncol(groups[[1]]$X)
  n <- length(groups)
  
  sum_se_beta <- matrix(0, nrow = p, ncol = p)
  
  for(i in 1:n){
    
    
    X <- groups[[i]]$X
    Z  <- groups[[i]]$Z
    
    B_hat <- expectations[[i]]$B_hat
    b_hat <- expectations[[i]]$b_hat
    
    sum_se_beta <-  sum_se_beta + sigma2^(-1) * t(X) %*% X - sigma2^(-2) * (t(X) %*% Z %*% (B_hat - b_hat %*% t(b_hat)) %*% t(Z) %*% X)
    
  }
  
  se_beta <- sqrt(diag(solve(sum_se_beta)))
  
  return(se_beta)
  
}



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
    
    # score beta
    si_beta <- (t(X) %*% y - t(X) %*% X %*% beta - t(X) %*% Z %*% b_hat) / sigma2
    
    # score sigma2
    si_sigma2 <- -length(y) / (2 * sigma2) + (sum((y - X %*% beta - Z %*% b_hat)^2) + sum(diag(t(Z) %*% Z %*% (B_hat - b_hat %*% t(b_hat))))) / (2 * sigma2^2)
    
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
      delta = unname(S[k, "status"]))
  })
  
  i <- 1
  
  max_change <- 10
  
  while(i < max_iter & max_change > tol){
    
    cat(i, "\r")
    #print(max_change)
    
    
    expectations <- e_step_cpp(groups, beta = beta, sigma2 = sigma2, D = D, 
                               gamma = gamma, phi = phi, tau2 = tau2)
    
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

  loglik_obs <- 0
  
  for(i in 1:n){
    log_likelihood <- loglik(groups[[i]], beta, D, sigma2, phi, gamma, tau2)
    loglik_obs <- loglik_obs + log_likelihood 
  }
  
  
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
  
  loglik_obs <- as.numeric(loglik_obs)
  
  AIC <- -2 * loglik_obs + 2 * k
  BIC <- -2 * loglik_obs + log(n) * k
  
  se_meilijson <- NULL
  se_louis     <- NULL
  se_sem       <- NULL

  if (calcular_se && !fix_phi) {

    # Esperanzas en theta_hat (no las de la última iteración)
    expectations <- e_step_cpp(groups, beta = beta, sigma2 = sigma2, D = D,
                               gamma = gamma, phi = phi, tau2 = tau2)

    se_meilijson <- compute_se(groups, expectations, beta, sigma2, D, phi, gamma, tau2)
    se_louis     <- compute_se_louis(groups, expectations, beta, sigma2, D, phi, gamma, tau2,
                                     n_mc = n_mc)
    se_sem       <- compute_se_sem(groups, se_louis$E_H, beta, sigma2, D, phi, gamma, tau2)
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
    se_louis = se_louis,
    se_sem   = se_sem,
    iter     = n_iter
  ))
  
  
}

remuestrear_sujetos <- function(long, surv, group = "id") {
  
  # Sujetos elegidos con reemplazo (un mismo sujeto puede salir varias veces)
  ids      <- unique(surv[[group]])
  ids_boot <- sample(ids, size = length(ids), replace = TRUE)
  
  long_boot <- vector("list", length(ids_boot))
  surv_boot <- vector("list", length(ids_boot))
  
  for (k in seq_along(ids_boot)) {
    filas_long <- long[long[[group]] == ids_boot[k], ]
    filas_surv <- surv[surv[[group]] == ids_boot[k], ]
    
    # Nuevo id: si un sujeto sale dos veces, cuenta como dos sujetos distintos
    filas_long[[group]] <- k
    filas_surv[[group]] <- k
    
    long_boot[[k]] <- filas_long
    surv_boot[[k]] <- filas_surv
  }
  
  list(long = do.call(rbind, long_boot),
       surv = do.call(rbind, surv_boot))
}


resumir_bootstrap <- function(resultados_boot) {
  
  # 1. Descartar las réplicas que fallaron (NULL)
  validos <- Filter(Negate(is.null), resultados_boot)
  
  # 2. Extraer los parámetros de cada réplica en una fila
  boot <- do.call(rbind, lapply(validos, function(fit) {
    c(beta0  = fit$beta[1],
      beta1  = fit$beta[2],
      beta2  = fit$beta[3],
      sigma2 = fit$sigma2,
      D11    = fit$D[1, 1],
      D21    = fit$D[2, 1],
      D22    = fit$D[2, 2],
      phi1   = fit$phi[1],
      phi2   = fit$phi[2],
      gamma0 = fit$gamma[1],
      gamma1 = fit$gamma[2],
      tau2   = fit$tau2)
  }))
  
  # 3. Resumen por parámetro
  resumen <- data.frame(
    media   = apply(boot, 2, mean),
    sd_boot = apply(boot, 2, sd),
    li_95   = apply(boot, 2, quantile, probs = 0.025),
    ls_95   = apply(boot, 2, quantile, probs = 0.975)
  )
  
  cat("Réplicas válidas:", nrow(boot), "de", length(resultados_boot), "\n")
  
  return(round(resumen, 4))
}

