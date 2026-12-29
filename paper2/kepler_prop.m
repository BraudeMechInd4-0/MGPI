function X = kepler_prop(x0, mu, tau)
%KEPLER_PROP  Two-body (Kepler) state at times tau after the state x0 (elliptic only).
%
%   X = kepler_prop(x0, mu, tau)    x0: 6x1 [r; v] (km, km/s), tau: row (s) -> X 6 x numel(tau)
%
% Lagrange f and g in the eccentric-anomaly change dE (Vallado / Battin form): Kepler's
% equation
%   n tau = dE - (1 - r0/a) sin dE + sigma0/sqrt(a) (1 - cos dE),   sigma0 = r0.v0/sqrt(mu)
% solved by Newton iteration to machine precision. Used by reference_arc_encke for the
% osculating orbit of each piece (tau at most one orbit, so dE stays within about 2 pi).
x0 = x0(:);  r0v = x0(1:3);  v0v = x0(4:6);
r0 = norm(r0v);  v2 = dot(v0v, v0v);
a = 1 / (2 / r0 - v2 / mu);
if ~(a > 0), error('kepler_prop: not elliptic (a = %g km)', a); end
sa = sqrt(a);  n = sqrt(mu / a^3);
sig0 = dot(r0v, v0v) / sqrt(mu);
c1 = 1 - r0 / a;  c2 = sig0 / sa;              % e cos E0, e sin E0
tau = tau(:)';
M = n * tau;
dE = M;                                        % start; e < 1
for it = 1:50
    s = sin(dE);  co = cos(dE);
    F = dE - c1 * s + c2 * (1 - co) - M;
    dF = 1 - c1 * co + c2 * s;
    step = F ./ dF;
    dE = dE - step;
    % stop at a few ulp of M: the last correction can cycle between neighbouring doubles
    % (about 2e-15 at M ~ 4, residual 9e-16; seen 2026-12-09 on e ~ 0.7 arcs)
    if all(abs(step) <= 16 * eps(max(abs(M), 1))), break; end
end
res = dE - c1 * sin(dE) + c2 * (1 - cos(dE)) - M;
if any(abs(res) > 1e-13 * max(abs(M), 1))
    warning('kepler_prop:noConvergence', 'Kepler equation: residual %.1e', max(abs(res)));
end
s = sin(dE);  omc = 2 * sin(dE / 2).^2;        % 1 - cos dE without cancellation
r = a + (r0 - a) * (1 - omc) + sig0 * sa * s;
f = 1 - a / r0 * omc;
g = tau + sqrt(a^3 / mu) * (s - dE);
fd = -sqrt(mu * a) ./ (r * r0) .* s;
gd = 1 - a ./ r .* omc;
X = [r0v * f + v0v * g; r0v * fd + v0v * gd];
end
