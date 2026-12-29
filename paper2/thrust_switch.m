function g = thrust_switch(x, th)
%THRUST_SWITCH  Switch function of the apogee thrust window.
%
%   g = thrust_switch(x, th)     x 6x1 or n x 6; g is a column (one per state)
%
% psi is the angle of the position from the apogee direction th.a_hat (fixed at
% t0), in the plane (a_hat, b_hat):  p = r.a_hat,  q = r.b_hat,  psi = atan2(q, p).
% psi = 0 at apogee, +-180 deg at perigee (psi = nu - 180 deg for a Kepler orbit).
%
%   g = cos(psi) - cos(half-width) = p / sqrt(p^2 + q^2) - th.cos_half
%
% g > 0 inside the window (thrust on), g = 0 at its edges, g < 0 outside.
% Used (1) by thrust_accel to decide on/off and (2) as the ode89 event function
% that stops the reference exactly at each switch.

if size(x, 1) == 6 && size(x, 2) == 1, x = x'; end
r = x(:, 1:3);
p = r * th.a_hat(:);
q = r * th.b_hat(:);
g = p ./ sqrt(p.^2 + q.^2) - th.cos_half;
end
