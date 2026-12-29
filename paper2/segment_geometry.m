function g = segment_geometry(sol, ts, te, mu, n_dense)
%SEGMENT_GEOMETRY  Orbital context of one segment, from the reference.
%
%   g = segment_geometry(sol, ts, te, mu)
%   g = segment_geometry(sol, ts, te, mu, n_dense)
%
% g fields:
%   e_osc       osculating eccentricity at ts
%   M_mid       osculating mean anomaly at the segment midpoint [rad, 0..2pi)
%   r_over_rp   |r| / (a(1-e)) at the midpoint (osculating a, e there)
%   tau_p       position of the radius minimum within the segment, on [-1, 1]
%   has_perigee true if that minimum is interior (a perigee passage inside the
%               segment), false if it sits at an end
%   r_min       the minimum radius [km]

if nargin < 5 || isempty(n_dense), n_dense = 400; end
x0 = ref_deval(sol, ts);
[~, e0] = kep_elements(x0(1:3)', x0(4:6)', mu);
xm = ref_deval(sol, (ts + te) / 2);
[am, em, ~, ~, ~, fm] = kep_elements(xm(1:3)', xm(4:6)', mu);
E = 2 * atan2(sqrt(1 - em) * sin(fm / 2), sqrt(1 + em) * cos(fm / 2));
g.e_osc     = e0;
g.M_mid     = mod(E - em * sin(E), 2 * pi);
g.r_over_rp = norm(xm(1:3)) / (am * (1 - em));

tau = linspace(-1, 1, n_dense);
X = ref_deval(sol, ts + (tau + 1) * (te - ts) / 2);
r = vecnorm(X(1:3, :), 2, 1);
[g.r_min, k] = min(r);
g.tau_p = tau(k);
g.has_perigee = k > 1 && k < n_dense;
end
