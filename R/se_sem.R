# =====================================================================
# Errores estándar por SEM (Meng y Rubin, 1991)
#
#   I_obs = I_completa - I_faltante = I_completa (I - J)
#
#   I_completa : -E_H, de compute_se_louis()
#   J          : jacobiano del mapa del EM en theta_hat (una iteración del EM)
#
# Orden de theta (el mismo de compute_se):
#   beta, sigma2, vech(D) = (D11, D21, D22), phi, gamma, tau2
# =====================================================================

library(numDeriv)

# ---- 1. theta (por partes) -> vector --------------------------------------
theta_a_vector <- function(beta, sigma2, D, phi, gamma, tau2) {
  c(as.vector(beta),
    sigma2,
    D[lower.tri(D, diag = TRUE)],
    as.vector(phi),
    as.vector(gamma),
    tau2)
}

# ---- 2. vector -> theta (lista) -------------------------------------------
vector_a_theta <- function(par, p, q, r) {
  d <- q * (q + 1) / 2
  
  i_beta   <- 1:p
  i_sigma2 <- p + 1
  i_D      <- p + 1 + (1:d)
  i_phi    <- max(i_D) + (1:q)
  i_gamma  <- max(i_phi) + (1:r)
  i_tau2   <- max(i_gamma) + 1
  
  # D simétrica a partir de (D11, D21, D22)
  D <- matrix(0, q, q)
  D[lower.tri(D, diag = TRUE)] <- par[i_D]
  D <- D + t(D) - diag(diag(D), nrow = q)
  
  list(beta   = par[i_beta],
       sigma2 = par[i_sigma2],
       D      = D,
       phi    = par[i_phi],
       gamma  = par[i_gamma],
       tau2   = par[i_tau2])
}

# ---- 3. Una iteración del EM: vector -> vector ----------------------------
# Mismo orden de actualización que em_jm()
em_map <- function(par, groups) {
  
  p <- ncol(groups[[1]]$X)
  q <- ncol(groups[[1]]$Z)
  r <- length(groups[[1]]$v)
  n <- length(groups)
  N <- sum(sapply(groups, function(g) length(g$y)))
  
  th <- vector_a_theta(par, p, q, r)
  
  expectations <- e_step_cpp(groups, beta = th$beta, sigma2 = th$sigma2, D = th$D,
                             gamma = th$gamma, phi = th$phi, tau2 = th$tau2)
  
  beta_new   <- update_beta(groups = groups, expectations = expectations)
  D_new      <- update_D(expectations = expectations, n = n)
  pg         <- update_phi_gamma(groups, expectations, D_new)
  sigma2_new <- update_sigma2(groups, expectations, beta_new, N)
  tau2_new   <- update_tau2(groups, expectations, pg$gamma, pg$phi)
  
  theta_a_vector(beta_new, sigma2_new, D_new, pg$phi, pg$gamma, tau2_new)
}

# ---- 4. Errores estándar SEM ----------------------------------------------
compute_se_sem <- function(groups, E_H, beta, sigma2, D, phi, gamma, tau2) {
  
  par_hat <- theta_a_vector(beta, sigma2, D, phi, gamma, tau2)
  
  # Chequeo: theta_hat debe ser un punto fijo del EM
  cambio <- max(abs(em_map(par_hat, groups) - par_hat))
  if (cambio > 1e-5) {
    warning(sprintf("theta_hat no es punto fijo del EM (cambio máximo = %.1e); baja 'tol'.", cambio))
  }
  
  I_completa <- -E_H
  
  # Jacobiano del mapa del EM (k x k)
  J <- jacobian(em_map, par_hat, groups = groups)
  
  # Información faltante y observada
  I_faltante <- I_completa %*% J
  I_obs      <- I_completa - I_faltante
  I_obs      <- (I_obs + t(I_obs)) / 2
  dimnames(I_obs) <- dimnames(I_completa)
  
  vcov <- solve(I_obs)
  
  return(list(
    I_obs    = I_obs,
    vcov     = vcov,
    se       = sqrt(diag(vcov)),
    fraccion = diag(J)
  ))
}