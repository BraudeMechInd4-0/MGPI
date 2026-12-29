function C = gegenbauer_eval(coeffs_all, powers_all, tau) %#ok<INUSD>
%GEGENBAUER_EVAL  Gegenbauer polynomials C_0..C_N at the points tau (recurrence).
%
%   C = gegenbauer_eval(coeffs_all, powers_all, tau)
%
% coeffs_all: the struct from gegenbauer_precompute (alpha, N); powers_all unused.
% C is length(tau) x (N+1), column n+1 holding C_n(tau).
%   C_0 = 1,  C_1 = 2 alpha tau,
%   C_{n+1} = [2 (n + alpha) tau C_n - (n + 2 alpha - 1) C_{n-1}] / (n + 1)
% A cell-array input is the old power-sum setup: refused, so it cannot be used by
% accident (use gegenbauer_eval_power for comparisons).
if ~isstruct(coeffs_all)
    error('gegenbauer_eval: old power-sum setup given; rebuild it with gegenbauer_precompute (or call gegenbauer_eval_power)');
end
a = coeffs_all.alpha;
N = coeffs_all.N;
t = tau(:);
C = zeros(numel(t), N + 1);
C(:, 1) = 1;
if N >= 1
    C(:, 2) = 2 * a * t;
end
for n = 1:N-1
    C(:, n + 2) = (2 * (n + a) * t .* C(:, n + 1) - (n + 2 * a - 1) * C(:, n)) / (n + 1);
end
end
