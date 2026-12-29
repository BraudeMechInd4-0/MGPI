function [coeffs_all, powers_all] = gegenbauer_precompute(N, alpha)
%GEGENBAUER_PRECOMPUTE  Setup for gegenbauer_eval: Gegenbauer polynomials C_0..C_N.
%
%   [coeffs_all, powers_all] = gegenbauer_precompute(N, alpha)
%
% Since 2026-12-01 the polynomials are evaluated by the three-term recurrence
%   C_0 = 1,  C_1 = 2 alpha tau,
%   C_{n+1} = [2 (n + alpha) tau C_n - (n + 2 alpha - 1) C_{n-1}] / (n + 1),
% which stays at roundoff for any degree. The earlier explicit power sum
% (Abramowitz & Stegun 22.3.4) cancelled catastrophically (about 3.5e-8 at
% degree 23, 8e-5 at degree 31); it is kept as gegenbauer_precompute_power /
% gegenbauer_eval_power for comparison only.
%
% The signature is unchanged so callers (mgpi_setup, odeMPGI, odeMPGIrev) need no
% change: coeffs_all is now a struct (alpha, N, method) and powers_all is [].
% Same normalisation as before (standard Gegenbauer, C_n(1) = (2 alpha)_n / n!).
%
% Guard: Gegenbauer polynomials need alpha > -1/2; alpha = 0 is the Chebyshev limit
% and must be routed to the CGL branch before calling this.
if ~(alpha > -0.5)
    error('gegenbauer_precompute: alpha must be > -0.5 (got %g)', alpha);
end
if alpha == 0
    error('gegenbauer_precompute: alpha=0 is the Chebyshev limit, use the CGL branch instead');
end
coeffs_all = struct('alpha', alpha, 'N', N, 'method', 'recurrence');
powers_all = [];
end
