# =====================================================================
# Errores estándar por el método de Louis (1982)
#
#   I_Louis = -E_H - Σ_i Var(s_c,i | obs)
#           = -E_H - E_ss + I_emp
#
#   E_H   : esperanza de las segundas derivadas de datos completos (exacta)
#   E_ss  : Σ_i E[s_c,i s_c,i' | obs]  (Monte Carlo, compute_E_ss)
#   I_emp : Σ_i ŝ_i ŝ_i'               (exacta)
#
#   El bloque beta-beta de Σ_i Var(s_c,i | obs) se calcula exacto:
#     Var(s_beta,i | obs) = X_i' Z_i Var(b_i | obs) Z_i' X_i / sigma2^2
#
# Orden de theta: beta, sigma2, D11, D21, D22, phi, gamma, tau2
# =====================================================================

compute_se_louis <- function(groups, expectations, beta, sigma2, D, phi, gamma, tau2,
                             n_mc = 2000){

  p <- ncol(groups[[1]]$X)
  q <- ncol(groups[[1]]$Z)
  r <- length(groups[[1]]$v)
  n <- length(groups)
  d <- q * (q + 1) / 2                         # elementos distintos de D
  k <- p + 1 + d + q + r + 1

  D_inv <- solve(D)

  # ---- 1. Inicialización ---------------------------------------------
  score <- matrix(0, k, 1)                     # Σ ŝ_i
  I_emp <- matrix(0, k, k)                     # Σ ŝ_i ŝ_i'

  E_beta_beta     <- matrix(0, p, p)
  E_beta_sigma2   <- matrix(0, p, 1)
  E_sigma2_sigma2 <- 0

  sum_B           <- matrix(0, q, q)           # Σ B_hat, para el bloque D

  E_phi_phi       <- matrix(0, q, q)
  E_phi_gamma     <- matrix(0, q, r)
  E_phi_tau2      <- matrix(0, q, 1)

  E_gamma_gamma   <- matrix(0, r, r)
  E_gamma_tau2    <- matrix(0, r, 1)

  E_tau2_tau2     <- 0

  Var_beta_exacta <- matrix(0, p, p)           # Σ Var(s_beta,i | obs)

  # ---- 2. Bucle por sujeto ---------------------------------------------
  for(i in 1:n){

    X <- groups[[i]]$X
    Z <- groups[[i]]$Z
    y <- groups[[i]]$y
    v <- as.vector(groups[[i]]$v)

    B_hat  <- expectations[[i]]$B_hat
    b_hat  <- expectations[[i]]$b_hat
    w1_hat <- expectations[[i]]$w1_hat
    w2_hat <- expectations[[i]]$w2_hat
    g_hat  <- expectations[[i]]$g_hat

    var_b <- B_hat - b_hat %*% t(b_hat)                  # Var(b_i | obs)
    res   <- y - X %*% beta - Z %*% b_hat
    E_r2  <- sum(res^2) + sum(diag(t(Z) %*% Z %*% var_b))  # E||r_i||^2

    vg   <- as.numeric(t(v) %*% gamma)                   # v_i' gamma
    phib <- as.numeric(t(phi) %*% b_hat)                 # phi' b_hat
    E_e2 <- as.numeric(w2_hat + vg^2 + t(phi) %*% B_hat %*% phi -
                       2 * t(phi) %*% g_hat + 2 * phib * vg - 2 * w1_hat * vg)  # E[e_i^2]

    # -- Scores esperados del sujeto i --
    si_beta   <- t(X) %*% res / sigma2
    si_sigma2 <- -length(y) / (2 * sigma2) + E_r2 / (2 * sigma2^2)

    G    <- 0.5 * D_inv %*% (B_hat - D) %*% D_inv
    MD <- 2 * G - diag(diag(G), nrow = q)
    si_D <- MD[lower.tri(MD, diag = TRUE)]

    si_phi   <- (g_hat - B_hat %*% phi - vg * b_hat) / tau2
    si_gamma <- v * (w1_hat - vg - phib) / tau2
    si_tau2  <- -1 / (2 * tau2) + E_e2 / (2 * tau2^2)

    s_i <- matrix(c(si_beta, si_sigma2, si_D, si_phi, si_gamma, si_tau2), ncol = 1)
    score <- score + s_i
    I_emp <- I_emp + s_i %*% t(s_i)

    # -- Esperanza de las segundas derivadas (se escala después) --
    E_beta_beta     <- E_beta_beta + t(X) %*% X
    E_beta_sigma2   <- E_beta_sigma2 + t(X) %*% res
    E_sigma2_sigma2 <- E_sigma2_sigma2 + length(y) / (2 * sigma2^2) - E_r2 / sigma2^3

    sum_B           <- sum_B + B_hat

    E_phi_phi       <- E_phi_phi + B_hat
    E_phi_gamma     <- E_phi_gamma + b_hat %*% t(v)
    E_phi_tau2      <- E_phi_tau2 + (g_hat - B_hat %*% phi - vg * b_hat)

    E_gamma_gamma   <- E_gamma_gamma + v %*% t(v)
    E_gamma_tau2    <- E_gamma_tau2 + v * (w1_hat - vg - phib)

    E_tau2_tau2     <- E_tau2_tau2 + 1 / (2 * tau2^2) - E_e2 / tau2^3

    # -- Varianza exacta del score de beta --
    Var_beta_exacta <- Var_beta_exacta + t(X) %*% Z %*% var_b %*% t(Z) %*% X / sigma2^2
  }

  # ---- 3. Escalar ----------------------------------------------------
  E_beta_beta   <- -E_beta_beta / sigma2
  E_beta_sigma2 <- -E_beta_sigma2 / sigma2^2

  E_phi_phi     <- -E_phi_phi / tau2
  E_phi_gamma   <- -E_phi_gamma / tau2
  E_phi_tau2    <- -E_phi_tau2 / tau2^2

  E_gamma_gamma <- -E_gamma_gamma / tau2
  E_gamma_tau2  <- -E_gamma_tau2 / tau2^2

  # ---- 4. Bloque D ---------------------------------------------------
  pos <- which(lower.tri(D, diag = TRUE), arr.ind = TRUE)   # orden: D11, D21, D22

  E_mats <- lapply(1:d, function(a) {
    E <- matrix(0, q, q)
    E[pos[a, 1], pos[a, 2]] <- 1
    E[pos[a, 2], pos[a, 1]] <- 1
    E
  })

  E_D_D <- matrix(0, d, d)
  for (a in 1:d) {
    for (b in 1:d) {
      Ma <- D_inv %*% E_mats[[a]]
      Mb <- D_inv %*% E_mats[[b]]
      E_D_D[a, b] <- n / 2 * sum(diag(Ma %*% Mb)) -
        0.5 * sum(diag(Ma %*% Mb %*% D_inv %*% sum_B)) -
        0.5 * sum(diag(Mb %*% Ma %*% D_inv %*% sum_B))
    }
  }

  # ---- 5. Armar E_H (k x k) --------------------------------------------
  i_beta   <- 1:p
  i_sigma2 <- p + 1
  i_D      <- p + 1 + (1:d)
  i_phi    <- max(i_D) + (1:q)
  i_gamma  <- max(i_phi) + (1:r)
  i_tau2   <- k

  E_H <- matrix(0, k, k)

  E_H[i_beta,   i_beta]   <- E_beta_beta
  E_H[i_beta,   i_sigma2] <- E_beta_sigma2
  E_H[i_sigma2, i_beta]   <- t(E_beta_sigma2)
  E_H[i_sigma2, i_sigma2] <- E_sigma2_sigma2

  E_H[i_D, i_D]           <- E_D_D

  E_H[i_phi,   i_phi]     <- E_phi_phi
  E_H[i_phi,   i_gamma]   <- E_phi_gamma
  E_H[i_gamma, i_phi]     <- t(E_phi_gamma)
  E_H[i_phi,   i_tau2]    <- E_phi_tau2
  E_H[i_tau2,  i_phi]     <- t(E_phi_tau2)

  E_H[i_gamma, i_gamma]   <- E_gamma_gamma
  E_H[i_gamma, i_tau2]    <- E_gamma_tau2
  E_H[i_tau2,  i_gamma]   <- t(E_gamma_tau2)
  E_H[i_tau2,  i_tau2]    <- E_tau2_tau2

  # ---- 6. Información faltante: Σ Var(s_c,i | obs) -------------------
  E_ss <- compute_E_ss(groups, expectations, beta, sigma2, D, phi, gamma, tau2, n_mc = n_mc)

  I_faltante <- E_ss - I_emp                              # Monte Carlo
  I_faltante[i_beta, i_beta] <- Var_beta_exacta           # bloque beta exacto

  # ---- 7. Información observada y errores estándar -------------------
  I_louis <- -E_H - I_faltante
  I_louis <- (I_louis + t(I_louis)) / 2

  nombres <- c(paste0("beta", 0:(p - 1)), "sigma2",
               paste0("D", pos[, 1], pos[, 2]),
               paste0("phi", 1:q),
               paste0("gamma", 0:(r - 1)),
               "tau2")

  rownames(score)      <- nombres
  dimnames(I_emp)      <- list(nombres, nombres)
  dimnames(E_H)        <- list(nombres, nombres)
  dimnames(E_ss)       <- list(nombres, nombres)
  dimnames(I_faltante) <- list(nombres, nombres)
  dimnames(I_louis)    <- list(nombres, nombres)

  vcov <- solve(I_louis)

  return(list(
    score      = score,
    E_H        = E_H,
    I_emp      = I_emp,
    E_ss       = E_ss,
    I_faltante = I_faltante,
    I_louis    = I_louis,
    vcov       = vcov,
    se         = sqrt(diag(vcov))
  ))
}
