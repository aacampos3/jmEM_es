// =====================================================================
// E-step del modelo conjunto LME–AFT (Sección 5.3) en C++
//
// Hace exactamente lo mismo que e_step() en R y devuelve la misma lista,
// con los mismos nombres, así que el resto del EM no cambia.
// =====================================================================

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;


// Razón de Mills inversa: lambda(alpha) = dnorm(alpha) / (1 - pnorm(alpha))
// Se calcula en escala log para que no dé 0/0 cuando alpha es grande.
double mills(double alpha) {
  double log_dens = R::dnorm(alpha, 0.0, 1.0, true);         // log dnorm(alpha)
  double log_surv = R::pnorm(alpha, 0.0, 1.0, false, true);  // log(1 - pnorm(alpha))
  return std::exp(log_dens - log_surv);
}


// [[Rcpp::export]]
List e_step_cpp(List groups, arma::vec beta, double sigma2, arma::mat D,
                arma::vec gamma, arma::vec phi, double tau2) {

  int n = groups.size();
  List expectations(n);

  // D^{-1} no depende del sujeto: se calcula una sola vez
  arma::mat D_inv = arma::inv(D);

  for (int i = 0; i < n; i++) {

    // ---- Datos del sujeto i ----------------------------------------
    List group = groups[i];

    arma::vec y = as<arma::vec>(group["y"]);
    arma::mat X = as<arma::mat>(group["X"]);
    arma::mat Z = as<arma::mat>(group["Z"]);
    arma::vec v = as<arma::vec>(group["v"]);   // sirve aunque v venga como matriz 1 x p
    double w     = as<double>(group["w"]);
    double delta = as<double>(group["delta"]);

    // Términos que se repiten
    arma::mat ZtZ = Z.t() * Z;                  // Z_i' Z_i
    arma::vec Ztr = Z.t() * (y - X * beta);     // Z_i' (y_i - X_i beta)
    double vg     = arma::dot(v, gamma);        // v_i' gamma

    // ---- 1. Distribución de b_i | y_i: N(m, V) -------------------
    arma::mat V = arma::inv(D_inv + ZtZ / sigma2);
    arma::vec m = V * Ztr / sigma2;

    // ---- 2. Distribución de w*_i | y_i: N(eta, s2) ----------------
    double eta   = vg + arma::dot(phi, m);
    double s2    = tau2 + arma::as_scalar(phi.t() * V * phi);
    double s     = std::sqrt(s2);
    double alpha = (w - eta) / s;

    // ---- 3. Momentos de w*_i ---------------------------------------
    double w1_hat, w2_hat;

    if (delta == 1) {
      // evento observado: w* = w
      w1_hat = w;
      w2_hat = w * w;
    } else {
      // censurado: normal truncada en (w, Inf)
      double lam = mills(alpha);
      w1_hat = eta + s * lam;
      w2_hat = s2 + eta * eta + 2 * eta * s * lam + s2 * alpha * lam;
    }

    // ---- 4. Distribución de b_i | y_i, w*_i: N(a + c w*, A) --------
    arma::mat A = arma::inv(D_inv + ZtZ / sigma2 + phi * phi.t() / tau2);
    arma::vec a = A * (Ztr / sigma2 - phi * vg / tau2);
    arma::vec c = A * phi / tau2;

    // ---- 5. Esperanzas condicionales -------------------------------
    arma::vec b_hat = a + c * w1_hat;                                              // E[b]
    arma::mat B_hat = A + c * c.t() * (w2_hat - w1_hat * w1_hat) + b_hat * b_hat.t(); // E[b b']
    arma::vec g_hat = a * w1_hat + c * w2_hat;                                     // E[b w*]

    expectations[i] = List::create(
      Named("V")      = V,
      Named("m")      = m,
      Named("w1_hat") = w1_hat,
      Named("w2_hat") = w2_hat,
      Named("a")      = a,
      Named("c")      = c,
      Named("b_hat")  = b_hat,
      Named("B_hat")  = B_hat,
      Named("g_hat")  = g_hat,
      Named("A")      = A,        // Var(b_i | y_i, w*_i)
      Named("eta")    = eta,      // media de w*_i | y_i
      Named("s")      = s         // desv. estándar de w*_i | y_i
    );
  }

  return expectations;
}
