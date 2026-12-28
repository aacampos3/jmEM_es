// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;

// -----------------------------------------------------------------------------
// Momentos de una normal univariada truncada N(mu, s2) en (lo, up].
// Solo un lado es finito:
//   - lo finito  -> tiempo censurado:     w* > lo
//   - up finito  -> biomarcador censurado: y <= up
// Devuelve m1 = E(Y) y m2 = E(Y^2).
// -----------------------------------------------------------------------------
static void trunc_normal_1d(double mu, double s2, double lo, double up,
                            double &m1, double &m2) {
  double s = std::sqrt(s2);
  if (R_FINITE(lo)) {
    // cola superior: lambda = phi(a) / (1 - Phi(a)), en escala log por estabilidad
    double a   = (lo - mu) / s;
    double lam = std::exp(R::dnorm(a, 0.0, 1.0, 1) - R::pnorm(a, 0.0, 1.0, 0, 1));
    m1 = mu + s * lam;
    m2 = mu * mu + s2 + 2.0 * mu * s * lam + s2 * a * lam;
  } else {
    // cola inferior: rho = phi(b) / Phi(b)
    double b   = (up - mu) / s;
    double rho = std::exp(R::dnorm(b, 0.0, 1.0, 1) - R::pnorm(b, 0.0, 1.0, 1, 1));
    m1 = mu - s * rho;
    m2 = mu * mu + s2 - 2.0 * mu * s * rho - s2 * b * rho;
  }
}

// -----------------------------------------------------------------------------
// Paso E del modelo conjunto con censura en y y en w.
// Convención (la de tu código): q_cens = 1 observado, 0 censurado; delta = 1 observado.
// mtmv: función de R para la normal truncada multivariada (tmvtnorm::mtmvnorm),
//       que solo se llama cuando el bloque censurado tiene dimensión >= 2.
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
List e_step_cpp(List groups, arma::vec beta, double sigma2, arma::mat D,
                arma::vec gamma, arma::vec phi, double tau2, Function mtmv) {

  int n = groups.size();
  List out(n);
  arma::mat D_inv = arma::inv_sympd(D);

  for (int i = 0; i < n; i++) {

    // ---- Datos del sujeto ----
    List g = groups[i];
    arma::vec y    = as<arma::vec>(g["y"]);
    arma::mat X    = as<arma::mat>(g["X"]);
    arma::mat Z    = as<arma::mat>(g["Z"]);
    arma::vec v    = arma::vectorise(as<arma::mat>(g["v"]));
    double w       = as<double>(g["w"]);
    double delta   = as<double>(g["delta"]);
    arma::vec qobs = as<arma::vec>(g["q_cens"]);
    int ni = y.n_elem;

    // ---- Vector aumentado (y_i, w_i*) y su distribución normal ----
    arma::vec y_aum(ni + 1);
    y_aum.head(ni) = y;
    y_aum(ni) = w;

    arma::vec mu_aum(ni + 1);
    mu_aum.head(ni) = X * beta;
    mu_aum(ni) = arma::dot(v, gamma);

    arma::mat Z_aum = arma::join_cols(Z, phi.t());       // (ni + 1) x q

    arma::vec r_diag(ni + 1);
    r_diag.head(ni).fill(sigma2);
    r_diag(ni) = tau2;

    arma::mat S_aum = Z_aum * D * Z_aum.t() + arma::diagmat(r_diag);

    // ---- Partición: observados (1) y censurados (0) ----
    arma::vec flag(ni + 1);
    flag.head(ni) = qobs;
    flag(ni) = delta;
    arma::uvec o   = arma::find(flag == 1);
    arma::uvec cen = arma::find(flag == 0);

    // ---- Capa 1: E(y_aum | .) y E(y_aum y_aum' | .) ----
    arma::vec Ey  = y_aum;
    arma::mat Eyy = y_aum * y_aum.t();

    if (cen.n_elem > 0) {

      // Distribución del bloque censurado dado el observado (Teorema 2)
      arma::vec mu_c;
      arma::mat S_c;
      if (o.n_elem > 0) {
        arma::mat S_oo = S_aum.submat(o, o);
        arma::mat S_co = S_aum.submat(cen, o);
        arma::mat W    = arma::solve(S_oo, S_co.t());     // S_oo^{-1} S_oc
        mu_c = mu_aum.elem(cen) + W.t() * (y_aum.elem(o) - mu_aum.elem(o));
        S_c  = S_aum.submat(cen, cen) - S_co * W;
      } else {
        mu_c = mu_aum.elem(cen);
        S_c  = S_aum.submat(cen, cen);
      }
      S_c = 0.5 * (S_c + S_c.t());

      // Límites de truncación
      int nc = cen.n_elem;
      arma::vec lo(nc), up(nc);
      for (int k = 0; k < nc; k++) {
        if (cen(k) < (arma::uword) ni) {     // biomarcador: (-Inf, kappa], kappa guardado en y
          lo(k) = R_NegInf;
          up(k) = y(cen(k));
        } else {                             // tiempo: (w, Inf)
          lo(k) = w;
          up(k) = R_PosInf;
        }
      }

      // Momentos de la normal truncada
      arma::vec m_c;
      arma::mat M_c;
      if (nc == 1) {
        double m1, m2;
        trunc_normal_1d(mu_c(0), S_c(0, 0), lo(0), up(0), m1, m2);
        m_c = arma::vec(1); m_c(0) = m1;
        M_c = arma::mat(1, 1); M_c(0, 0) = m2;
      } else {
        List r = mtmv(Named("mean")  = NumericVector(mu_c.begin(), mu_c.end()),
                      Named("sigma") = S_c,
                      Named("lower") = NumericVector(lo.begin(), lo.end()),
                      Named("upper") = NumericVector(up.begin(), up.end()));
        m_c = as<arma::vec>(r["tmean"]);
        arma::mat tv = as<arma::mat>(r["tvar"]);
        tv  = 0.5 * (tv + tv.t());
        M_c = tv + m_c * m_c.t();
      }

      // Rellenar en las posiciones originales
      Ey.elem(cen) = m_c;
      Eyy = Ey * Ey.t();
      Eyy.submat(cen, cen) = M_c;
    }

    // ---- Capa 2: momentos de b_i ----
    arma::mat R_inv = arma::diagmat(1.0 / r_diag);
    arma::mat A = arma::inv_sympd(D_inv + Z_aum.t() * R_inv * Z_aum);
    arma::mat K = A * Z_aum.t() * R_inv;

    arma::vec b_hat = K * (Ey - mu_aum);
    arma::mat Var_y = Eyy - Ey * Ey.t();
    arma::mat B_hat = A + K * Var_y * K.t() + b_hat * b_hat.t();
    B_hat = 0.5 * (B_hat + B_hat.t());
    arma::mat Eyb_aum = (Eyy - Ey * mu_aum.t()) * K.t();   // (ni + 1) x q

    // ---- Salida (mismos nombres que la versión en R) ----
    out[i] = List::create(
      Named("w1_hat") = Ey(ni),
      Named("w2_hat") = Eyy(ni, ni),
      Named("b_hat")  = b_hat,
      Named("B_hat")  = B_hat,
      Named("g_hat")  = arma::vec(Eyb_aum.row(ni).t()),
      Named("E_y")    = arma::vec(Ey.head(ni)),
      Named("E_yy")   = arma::mat(Eyy.submat(0, 0, ni - 1, ni - 1)),
      Named("E_yb")   = arma::mat(Eyb_aum.rows(0, ni - 1))
    );
  }

  return out;
}
