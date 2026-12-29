function a = thrust_accel(x, th, s)
%THRUST_ACCEL  Continuous low thrust around apogee, along the velocity.
%
%   a = thrust_accel(x, th)      s decided from the position: s = 1 if g >= 0
%   a = thrust_accel(x, th, s)   s given (0 or 1); used by the reference, which
%                                holds s fixed between switch events
%
%   a_T = s * A * v/|v|,   A = th.acc (km/s^2),   |v/|v|| = 1
%
% x 6x1 (column) or n x 6 (rows); a has the same layout with 3 components.
% See thrust_switch for g and thrust_arcs for th.

col = size(x, 1) == 6 && size(x, 2) == 1;
if col, x = x'; end
v = x(:, 4:6);
if nargin < 3 || isempty(s)
    s = double(thrust_switch(x, th) >= 0);
else
    s = repmat(double(s), size(x, 1), 1);
end
u = v ./ sqrt(sum(v.^2, 2));          % unit vector along the velocity
a = th.acc * s .* u;
if col, a = a'; end
end
