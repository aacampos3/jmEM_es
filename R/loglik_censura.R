library(mvtnorm)



# log P(bloque censurado en su región | bloque observado)

log_prob_censura <- function(mu, Sigma, lower, upper) {

  # Dimensión 1: forma cerrada, en escala log
  if (length(mu) == 1) {
    s <- sqrt(Sigma[1, 1])
    if (is.finite(lower)) {
      # tiempo censurado: P(w* > w)
      return(pnorm((lower - mu) / s, lower.tail = FALSE, log.p = TRUE))
    } else {
      # biomarcador censurado: P(y <= kappa)
      return(pnorm((upper - mu) / s, log.p = TRUE))
    }
  }

  # Dimensión >= 2: CDF normal multivariada en el rectángulo
  Sigma <- (Sigma + t(Sigma)) / 2                     # simetrizar
  p <- pmvnorm(lower = lower, upper = upper, mean = mu, sigma = Sigma)
  log(as.numeric(p))
}



# Contribución de UN sujeto

loglik_sujeto <- function(group, beta, sigma2, D, phi, gamma, tau2) {

  part <- particionar_sujeto(group = group, beta = beta, sigma2 = sigma2,
                             D = D, phi = phi, gamma = gamma, tau2 = tau2)

  o   <- part$o
  cen <- part$cen

  # 1) Densidad del bloque observado
  ll_obs <- 0
  if (length(o) > 0) {
    ll_obs <- dmvnorm(part$y_aum[o],
                      mean  = part$mu_aum[o],
                      sigma = part$Sigma_aum[o, o, drop = FALSE],
                      log   = TRUE)
  }

  # 2) Probabilidad del bloque censurado dado el observado
  ll_cens <- 0
  if (length(cen) > 0) {
    ll_cens <- log_prob_censura(mu    = part$mu_cond,
                                Sigma = part$Sigma_cond,
                                lower = part$lower,
                                upper = part$upper)
  }

  as.numeric(ll_obs + ll_cens)
}



# Log-verosimilitud total

loglik_cens <- function(groups, beta, sigma2, D, phi, gamma, tau2) {

  # Formatos seguros
  beta  <- as.vector(beta)
  phi   <- as.vector(phi)
  gamma <- as.vector(gamma)
  sigma2 <- as.numeric(sigma2)
  tau2   <- as.numeric(tau2)
  D <- as.matrix(D)

  ll_i <- sapply(groups, loglik_sujeto,
                 beta = beta, sigma2 = sigma2, D = D,
                 phi = phi, gamma = gamma, tau2 = tau2)

  sum(ll_i)
}
