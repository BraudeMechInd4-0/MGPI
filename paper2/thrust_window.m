function th = thrust_window(r0, v0, mu, acc_ms2, half_deg)
%THRUST_WINDOW  Apogee thrust window, fixed at t0 from the start state.
%
%   th = thrust_window(r0, v0, mu)                  1e-4 m/s^2, +-30 deg
%   th = thrust_window(r0, v0, mu, acc_ms2, half_deg)
%
%   e     = ((|v0|^2 - mu/|r0|) r0 - (r0.v0) v0) / mu    eccentricity vector (to perigee)
%   a_hat = -e/|e|                                       apogee direction
%   h_hat = r0 x v0 / |r0 x v0|                          orbit normal
%   b_hat = h_hat x a_hat                                in-plane, 90 deg from apogee
%
% th.acc is A in km/s^2; th.cos_half = cos(half_deg). See thrust_switch,
% thrust_accel.

if nargin < 4 || isempty(acc_ms2),  acc_ms2 = 1e-4; end
if nargin < 5 || isempty(half_deg), half_deg = 30;  end
r0 = r0(:);  v0 = v0(:);
e = ((v0' * v0 - mu / norm(r0)) * r0 - (r0' * v0) * v0) / mu;
a_hat = -e / norm(e);
h = cross(r0, v0);  h_hat = h / norm(h);
b_hat = cross(h_hat, a_hat);
th = struct('acc', acc_ms2 * 1e-3, 'acc_ms2', acc_ms2, 'half_deg', half_deg, ...
            'cos_half', cosd(half_deg), 'a_hat', a_hat', 'b_hat', b_hat', 'h_hat', h_hat', ...
            'e0', norm(e), 'direction', "prograde (v/|v|)");
end
