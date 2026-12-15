// Observation models (likelihoods) shared by all brtps models.
//
// family_loglik() returns the log-likelihood of the whole response vector
// given the linear predictor eta and the log of the family's dispersion
// parameters (log_phi). The integer codes must match R/families.R.
//
// To add a family: add a code to the enum, a case to the switch and the
// matching entry in R/families.R.

#ifndef BRTPS_FAMILIES_HPP
#define BRTPS_FAMILIES_HPP

namespace brtps {

enum family_code {
  gaussian_identity = 0
  // poisson_log = 1, binomial_logit = 2, gamma_log = 3, lognormal = 4
};

// Gaussian log-likelihood written with sufficient statistics.
//
// With D = [X, Phi], theta = (beta, z) and r = y - offset,
//   sum_i (r_i - D_i theta)^2 = r0'r0 - 2 delta'D'r0 + delta'(D'D)delta,
// where delta = theta - theta0 and r0 = r - D theta0 for a fixed reference
// theta0 (which keeps the expansion numerically stable). This avoids the
// N x M product Phi * z: TMB then needs memory of order M^2 instead of
// N * M^2 for the Laplace approximation and the joint precision.
template<class Type>
Type gaussian_loglik_ss(vector<Type> theta, vector<Type> theta0,
                        matrix<Type> DtD, vector<Type> Dtr0, Type r0tr0,
                        Type n, Type log_sigma)
{
  vector<Type> delta = theta - theta0;
  vector<Type> Gd = DtD * delta;
  Type rss = r0tr0 - Type(2) * (delta * Dtr0).sum() + (delta * Gd).sum();
  Type sigma2 = exp(Type(2) * log_sigma);
  return -n * log_sigma - Type(0.5) * n * log(Type(2) * Type(M_PI)) -
    Type(0.5) * rss / sigma2;
}

template<class Type>
Type family_loglik(vector<Type> y, vector<Type> eta, vector<Type> log_phi,
                   vector<Type> size, int family)
{
  Type ll = Type(0);
  switch (family) {
  case gaussian_identity: {
    Type sigma = exp(log_phi(0));
    ll = dnorm(y, eta, sigma, true).sum();
    break;
  }
  default:
    Rf_error("brtps: family code %d is not implemented", family);
  }
  return ll;
}

} // namespace brtps

#endif
