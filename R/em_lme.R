library(purrr)


# 1. Compute auxilary variables -------------------------------------------

compute_vi <- function(D, sigma2, Z_i){
  return(solve( solve(D) + sigma2^(-1) *  t(Z_i) %*% Z_i))
}

compute_mi <- function(V_i, Z_i, yi, X_i, beta, sigma2){
  return(sigma2^(-1) * V_i %*% t(Z_i) %*% (yi - X_i %*% beta))
}


# 2. Updates functions ----------------------------------------------------


update_beta <- function(groups, bi){
  
  aux <- map2(groups, bi, function(group, b){
    X_i <- group[["X"]]
    y_i <- group[["y"]]
    Z_i <- group[["Z"]]
    
    xtx <- t(X_i) %*% X_i
    
    adj_response <- t(X_i) %*% (y_i - Z_i %*% b)
    
    return(list(xtx, adj_response))
  })
  
  sum_xtx <- Reduce("+", lapply(aux, function(x) x[[1]])) 
  sum_adj_response <- Reduce("+", lapply(aux, function(x) x[[2]]))
  
  result <- solve(sum_xtx) %*% sum_adj_response
  
  return(result)
}

update_D <- function(bi, Vi, n){
  
  aux <- map2(bi, Vi, function(b, v){
    return(v + b %*% t(b))
  })
  
  #print(aux)
  
  result <- Reduce("+", aux) 
  
  return(result/n)
}

update_sigma2 <- function(groups, betas, mi, Vi, N, n){
  
  total <- 0
  
  for(i in 1:n){
    
    m <- mi[[i]]
    V <- Vi[[i]]
    y <- groups[[i]]$y
    X <- groups[[i]]$X
    Z <- groups[[i]]$Z
    
    res <- y - X %*% betas - Z %*% m
    sum_res2 <- sum(res^2)
    
    trace_matrix <- sum(diag(Z %*% V %*% t(Z)))
    
    total <- total + sum_res2 + trace_matrix
    
  }
  
  return(total / N)
  
}


# Algorithm EM for LME ----------------------------------------------------

em_lme <- function(formula, random = ~ 1, group, data, 
                   max_iter = 1000, tol = 1e-6,
                   init = list(
                     beta = NULL,
                     D = NULL,
                     sigma2 = NULL
                   )){
  
  # Build the response and fixed effects matrix
  # na.fail avoid deleting rows and misaligning matrix
  md <- model.frame(formula, data = data, na.action = na.fail)
  
  y <- model.response(md)
  X <- model.matrix(attr(md, "terms"), data = md)
  
  # Build random effect matrix
  md_random <- model.frame(random, data = data, na.action = na.fail)
  
  Z <- model.matrix(attr(md_random, "terms"), data = md_random)
  
  n <- length(unique(data[[group]]))
  
  N <- nrow(X)
  
  # 
  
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
  
  ## Obtain de id of each  group
  if (!is.character(group) || length(group) != 1L || !group %in% names(data)){
    stop("'group' must be the name of a column in 'data'.")
  }
  
  id <- data[[group]]
  
  if (anyNA(id)){
    stop("The grouping variable contains missing values.")
  }
  
  if (!is.numeric(y) || !is.null(dim(y))) {
    stop("The responde must be a numeric vector")
  }
  
  ## Separate the observations for each group
  indexes <- split(seq_along(y), id, drop = TRUE)
  
  groups <- lapply(indexes, function(idx){
    list(
      y = y[idx],
      X = X[idx, , drop = FALSE],
      Z = Z[idx, , drop = FALSE]
    )
  })
  
  #list_beta <- list()
  #list_D <- list()
  #list_sigma2 <- list()
  #list_bi <- list()
  #
  i <- 1
  #
  #list_beta[[1]] <- beta
  #list_D[[1]] <- D
  #list_sigma2[[1]] <- D
  
  max_change <- 10
  
  while(i < max_iter & max_change > tol){
  
  #print(i)
  #print(max_change)
   
    
  
  list_vi <- map(groups, function(group, D, sigma2){
    #print(D)
    #print(sigma2)
    #print(group[["Z"]])
    return(compute_vi(D = D, sigma2 = sigma2, Z_i = group[["Z"]]))
  }, D = D, sigma2 = sigma2)
  
  list_mi <- map2(groups, list_vi, function(group, vi, beta, sigma2){
    return(compute_mi(V_i = vi, Z_i = group[["Z"]], 
                      yi = group[["y"]], X_i = group[["X"]],
                      beta = beta,
                      sigma2 = sigma2))
  }, beta = beta, sigma2 = sigma2)
  
  beta_new <- update_beta(groups, list_mi)
  D_new <- update_D(bi = list_mi, Vi = list_vi, n = n)
  sigma2_new <- update_sigma2(groups = groups, 
                     betas = beta,
                     mi = list_mi, 
                     Vi = list_vi, N = N, n = n)
  
  
  max_change <- max(
    abs(beta_new - beta),
    abs(D_new - D),
    abs(sigma2_new - sigma2)
  )
  
  beta <- beta_new
  D <- D_new
  sigma2 <- sigma2_new
  
  i <- i + 1
  }

  
  return(list(
    beta = beta,
    D = D,
    sigma2 = sigma2
  ))
}




