library(purrr)

source("03_simulate_data_jm_vf.R")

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
    
    V <- solve( solve(D) + sigma2^(-1) *  t(Z) %*% Z)
    m <- sigma2^(-1) * V %*% t(Z) %*% (y - X %*% beta)
    
    eta <- t(v) %*% gamma + t(phi) %*% m
    s2 <- tau2 + t(phi) %*% V %*% phi
    
    alpha <- (w - eta)/sqrt(s2)
    
    lambda <- function(alpha){
      return( dnorm(alpha)/( 1 - pnorm(alpha)) )
    }
    
    w1_hat <- as.numeric( delta * w + (1 - delta) * (eta +  sqrt(s2) * lambda(alpha) ) )
    w2_hat <- as.numeric( delta * w^2 + (1 - delta) * (s2 + eta^2 + 2 * eta * sqrt(s2) * lambda(alpha) + s2 * alpha * lambda(alpha)))
    
    A <- solve(solve(D) + sigma2^(-1) * t(Z) %*% Z + tau2^(-1) * phi %*% t(phi))
    
    a <- sigma2^(-1) * A %*% t(Z) %*% (y - X %*% beta) - tau2^(-1) * A %*% phi %*% t(v) %*% gamma
    
    c <- tau2^(-1) * A %*% phi
    
    b_hat <- a + c * w1_hat
    
    B_hat <- A +  c %*% t(c) * (w2_hat - w1_hat^2) + b_hat %*% t(b_hat)
    
    g_hat <- a * w1_hat + c * w2_hat
    
    
    expectations[[i]] <- list(
      V = V,
      m = m,
      w1_hat = w1_hat,
      w2_hat = w2_hat,
      a = a,
      c = c,
      b_hat = b_hat,
      B_hat = B_hat,
      g_hat = g_hat
    )
  }
  
  return(expectations)
}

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
                  fix_phi = FALSE){
  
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
  beta <- if (is.null(init$beta)) {
    rep(0, ncol(X))
  } else {
    init$beta
  }
  
  D <- if (is.null(init$D)) {
    diag(ncol(Z))
  } else {
    init$D
  }
  
  sigma2 <- if (is.null(init$sigma2)) {
    1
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
  
  
  expectations <- e_step(groups, beta = beta, sigma2 = sigma2, D = D, 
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
  
  
  
  return(list(
    beta = beta,
    D = D,
    sigma2 = sigma2,
    phi = phi, 
    gamma = gamma,
    tau2 = tau2,
    loglik_obs = as.numeric(loglik_obs),
    AIC = AIC,
    BIC = BIC
  ))
  

}


est <- em_jm(y ~ tiempo + trt, 
           random = ~tiempo, 
           group = "id", 
           data = datos_comp$long, 
           formula_surv = Surv(Time, delta) ~ trt,
           data_surv = datos_comp$surv,
           max_iter = 10)
est


system.time({
  
est <- em_jm(y ~ tiempo + trt, 
           random = ~tiempo, 
           group = "id", 
           data = datos_cens$long, 
           formula_surv = Surv(Time, delta) ~ trt,
           data_surv = datos_cens$surv
           #max_iter = 10
           )
})
est

est_zero_phi <- em_jm(y ~ tiempo + trt, 
             random = ~tiempo, 
             group = "id", 
             data = datos_cens$long, 
             formula_surv = Surv(Time, delta) ~ trt,
             data_surv = datos_cens$surv,
             #max_iter = 10, 
             fix_phi = TRUE)

est_zero_phi

TRV <- 2 * (est$loglik_obs - est_zero_phi$loglik_obs)
p_valor <- pchisq(TRV, df = length(est_zero_phi$phi), lower.tail = FALSE)
print(p_valor)

