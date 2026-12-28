# =====================================================================
# Método de Louis con Monte Carlo para E[s_c,i s_c,i' | obs]
#
#   I_Louis = -E_H - Σ_i E[s_c,i s_c,i' | obs] + Σ_i ŝ_i ŝ_i'
#           = -E_H - E_ss + I_emp
#
#   -E_H e I_emp vienen de compute_se_louis(); aquí se agrega E_ss.
#   Orden de theta: beta, sigma2, D11, D21, D22, phi, gamma, tau2
# =====================================================================

# ---- 1. Score de datos completos de un sujeto (b y w* conocidos) ------
complete_score <- function(group, b, w_star, beta, sigma2, D, phi, gamma, tau2) {

  y <- group$y
  X <- group$X
  Z <- group$Z
  v <- as.vector(group$v)
  b <- as.vector(b)

  r <- y - X %*% beta - Z %*% b                                   # residuo longitudinal
  e <- as.numeric(w_star - sum(v * gamma) - sum(phi * b))         # residuo de supervivencia

  S_beta   <- t(X) %*% r / sigma2
  S_sigma2 <- -length(y) / (2 * sigma2) + sum(r^2) / (2 * sigma2^2)

  D_inv <- solve(D)
  G     <- 0.5 * D_inv %*% (b %*% t(b) - D) %*% D_inv
  M     <- 2 * G - diag(diag(G), nrow = nrow(D))
  S_D   <- M[lower.tri(M, diag = TRUE)]

  S_phi   <- b * e / tau2
  S_gamma <- v * e / tau2
  S_tau2  <- -1 / (2 * tau2) + e^2 / (2 * tau2^2)

  c(S_beta, S_sigma2, S_D, S_phi, S_gamma, S_tau2)
}

# ---- 2. Simular (b_i, w*_i) desde su distribución condicional ---------
#   w*_i | obs : fijo en w_i si delta = 1; normal truncada en (w_i, Inf) si delta = 0
#   b_i | w*_i : N(a + c w*, A)
simulate_missing <- function(group, expectation, n_mc) {

  e <- expectation

  if (group$delta == 1) {
    w_star <- rep(group$w, n_mc)
  } else {
    p_cola <- pnorm((group$w - e$eta) / e$s, lower.tail = FALSE)       # P(w* > w)
    w_star <- e$eta + e$s * qnorm(runif(n_mc) * p_cola, lower.tail = FALSE)
  }

  A <- (e$A + t(e$A)) / 2                                               # simetrizar
  U <- mvtnorm::rmvnorm(n_mc, sigma = A)
  b <- t(as.vector(e$a) + outer(as.vector(e$c), w_star)) + U           # n_mc x q

  list(w_star = w_star, b = b)
}

# ---- 3. E_ss = Σ_i E[s_c,i s_c,i' | obs] por Monte Carlo --------------
compute_E_ss <- function(groups, expectations, beta, sigma2, D, phi, gamma, tau2, n_mc = 2000) {

  p <- ncol(groups[[1]]$X)
  q <- ncol(groups[[1]]$Z)
  r <- length(groups[[1]]$v)
  k <- p + 1 + q * (q + 1) / 2 + q + r + 1

  E_ss <- matrix(0, k, k)

  for (i in seq_along(groups)) {

    sim <- simulate_missing(groups[[i]], expectations[[i]], n_mc)

    # n_mc scores de datos completos del sujeto i (n_mc x k)
    S <- t(sapply(1:n_mc, function(m)
      complete_score(groups[[i]], sim$b[m, ], sim$w_star[m],
                     beta, sigma2, D, phi, gamma, tau2)))

    E_ss <- E_ss + crossprod(S) / n_mc         # (1/n_mc) Σ_m s_m s_m'
  }

  return(E_ss)
}
