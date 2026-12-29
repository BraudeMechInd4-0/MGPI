function d = coeff_tail(F, stp, opts)
%COEFF_TAIL  Coefficient-decay detector on node values (plan v3, section 4,
% "Detector design"): fit the node values with the cell's own fit operator, scale
% the coefficients to the orthonormal basis, and measure how they decay.
%
%   d = coeff_tail(F, stp)
%   d = coeff_tail(F, stp, opts)
%
% F     node values, one row per node, any number of columns (e.g. Fpert, N x 3)
% stp   the cell's setup (mgpi_setup): fit operator stp.A and basis alpha stp.alpha
% opts  .kmin, .kmax (coefficient range of the decay fit; default K/8 to K/2: the
%       upper half of a discrete fit is distorted by aliasing, measured 2026-12-03)
%       .floor (relative roundoff floor; default 100 * eps)
%
% d fields:
%   c        fit coefficients, K x columns (K = number of fit coefficients)
%   mag      norm over the columns of the orthonormal-scaled coefficients, K x 1,
%            relative to its maximum
%   env      upper envelope of mag (max over k..k+2), so sign changes and
%            near-zeros of single coefficients do not bias the fit
%   p_alg    algebraic decay exponent: env ~ k^(-p_alg), fitted over kmin..kmax on
%            the coefficients above the floor (about 1 for a jump, 2 for a kink)
%   rate_geo geometric rate: env ~ exp(-rate_geo k), same range (large for smooth)
%   tail     mean of the last 3 env values (relative to the largest coefficient)
%   n_fit    number of coefficients in the fit; at_floor: the tail reached the floor
%
% Orthonormal scaling: Chebyshev T_k has norm^2 = pi/2 (k >= 1), pi (k = 0);
% Gegenbauer C_k^(alpha) has norm^2 = pi 2^(1-2 alpha) Gamma(k+2 alpha) /
% (k! (k+alpha) Gamma(alpha)^2) (Legendre: 2/(2k+1)). With it, a jump gives
% coefficients ~ 1/k and a kink ~ 1/k^2 in both bases (raw Legendre coefficients
% decay half a power slower).
if nargin < 3, opts = struct(); end
c = stp.A * F;
K = size(c, 1);
k = (0:K-1)';
a = stp.alpha;
if a == 0
    h = pi / 2 * ones(K, 1);  h(1) = pi;
else
    h = exp(log(pi) + (1 - 2 * a) * log(2) + gammaln(k + 2 * a) - gammaln(k + 1) - log(k + a) - 2 * gammaln(a));
end
mag = vecnorm(c .* sqrt(h), 2, 2);
mag = mag / max(mag);
env = mag;
for i = 1:K
    env(i) = max(mag(i:min(K, i + 2)));
end
fl = 100 * eps;  if isfield(opts, 'floor'), fl = opts.floor; end
kmin = max(1, round(K / 8));  if isfield(opts, 'kmin'), kmin = opts.kmin; end
kmax = max(kmin + 2, round(K / 2));  if isfield(opts, 'kmax'), kmax = opts.kmax; end
use = (k >= kmin) & (env > fl) & (k <= kmax);
d = struct('c', c, 'mag', mag, 'env', env, 'p_alg', NaN, 'rate_geo', NaN, ...
    'tail', mean(env(max(1, K - 2):K)), 'n_fit', nnz(use), 'at_floor', any(env(k >= kmin) <= fl));
if nnz(use) >= 3
    pa = polyfit(log(k(use)), log(env(use)), 1);  d.p_alg = -pa(1);
    pg = polyfit(k(use), log(env(use)), 1);       d.rate_geo = -pg(1);
end
end
