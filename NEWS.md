# brtps 0.0.0.9000

## Changes after the authors' review (December 2026)

* New default prior for `alpha`, `prior_lognormal_ref(0.75)`: a lognormal
  centred at `log(alpha_ref / median(v))`, as in the authors' code. On the
  German NO2 data it gives the same PSIS-LOO as `prior_lognormal(0, 1)`, the
  prior of the paper's simulations, which remains available.

* `regtps_s()` gains `alpha_ref` (default 1). `m_s_trunc` is now the share of
  prior variance to keep, between 0.5 and 1 (default 0.95, as in the authors'
  code); a whole number still sets `M` directly.
* The truncation never keeps fewer than the null space plus 5 components, and
  `k_s` must be smaller than the number of distinct locations; its default is
  `min(floor(0.95 n), 450)`.
* The default prior for `sigma` is `prior_pc(u = 1, prob = 0.05)`, as in the
  authors' code.
* The Gaussian likelihood is computed with sufficient statistics: memory now
  grows with M^2 instead of N * M^2, and fits are about ten times faster.
* Results match the authors' own TMB code on the German NO2 data.
* Joaquin Cavieres is the maintainer (new contact e-mail and ORCID).

## First version

* First version: spatial regTPS model (`regtps_s()`) with a Gaussian
  response, fitted with SparseNUTS, tmbstan or a Laplace approximation.
* The basis construction reproduces the truncation levels reported in
  Tables 1 and 3 of Cavieres and Krumscheid (2026).
