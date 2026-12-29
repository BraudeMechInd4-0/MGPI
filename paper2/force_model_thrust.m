function f = force_model_thrust(arc, c, s)
%FORCE_MODEL_THRUST  The study force model plus the arc's apogee thrust:
%
%   dv/dt = a_J2..J6 + a_drag + a_SRP + a_Moon + a_T,   a_T = s * A * v/|v|
%
%   f = force_model_thrust(arc, c)      s from the position at every call
%                                       (what MCPI/MGPI and hardness see)
%   f = force_model_thrust(arc, c, s)   s held at 0 or 1 (reference pieces)
%
% arc.thrust holds acc, cos_half, a_hat, b_hat (see thrust_arcs).

if nargin < 2 || isempty(c), c = earthConstants(); end
if nargin < 3, s = []; end
f0 = force_model(arc, c);
th = arc.thrust;
f = @(t, x) thrust_force(f0, t, x, th, s);
end

function [dx, ap] = thrust_force(f0, t, x, th, s)
% Force with thrust; with two outputs also the non-gravitational part (drag + SRP +
% thrust), from the same evaluation (Paper 2 study, 2026-12-03).
if nargout > 1
    [dx, ap] = f0(t, x);
else
    dx = f0(t, x);
end
aT = thrust_accel(x, th, s);
if size(x, 1) == 6 && size(x, 2) == 1
    dx(4:6) = dx(4:6) + aT;
    if nargout > 1, ap = ap + aT; end
else
    dx(:, 4:6) = dx(:, 4:6) + aT;
    if nargout > 1, ap = ap + aT; end
end
end
