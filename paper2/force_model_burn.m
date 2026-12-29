function f = force_model_burn(arc, c, s)
%FORCE_MODEL_BURN  The study force model plus the arc's one-off burns (Test 6,
% plan v3, section 4; decided 2026-12-06):
%
%   dv/dt = a_J2..J6 + a_drag + a_SRP + a_Moon + a_B,   a_B = s(t) * A * v/|v|
%
%   f = force_model_burn(arc, c)      s(t) = 1 inside a burn [t_on, t_off), else 0
%                                     (what MCPI/MGPI see: switches by time)
%   f = force_model_burn(arc, c, s)   s held at 0 or 1 (reference pieces)
%
% arc.burns: [t_on t_off] rows (absolute time, s); arc.burn_acc: A in km/s^2.
% With two outputs also the non-gravitational part (drag + SRP + burn), from the
% same evaluation, as force_model_thrust.
if nargin < 2 || isempty(c), c = earthConstants(); end
if nargin < 3, s = []; end
f0 = force_model(arc, c);
B = arc.burns;  A = arc.burn_acc;
f = @(t, x) burn_force(f0, t, x, B, A, s);
end

function [dx, ap] = burn_force(f0, t, x, B, A, s)
if nargout > 1
    [dx, ap] = f0(t, x);
else
    dx = f0(t, x);
end
col = size(x, 1) == 6 && size(x, 2) == 1;
if col, xr = x'; else, xr = x; end
n = size(xr, 1);
if isempty(s)
    tt = t(:);
    if numel(tt) == 1, tt = repmat(tt, n, 1); end
    on = double(any(tt >= B(:, 1)' & tt < B(:, 2)', 2));
else
    on = repmat(double(s), n, 1);
end
v = xr(:, 4:6);
aB = A * on .* (v ./ sqrt(sum(v.^2, 2)));
if col
    dx(4:6) = dx(4:6) + aB';
    if nargout > 1, ap = ap + aB'; end
else
    dx(:, 4:6) = dx(:, 4:6) + aB;
    if nargout > 1, ap = ap + aB; end
end
end
