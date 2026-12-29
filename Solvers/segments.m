function [ts, te] = segments(T_orb, delta, tm, phi)
%SEGMENTS  Segment boundaries over [0, tm] for delta segments per orbit.
%
%   [ts, te] = segments(T_orb, delta, tm)
%   [ts, te] = segments(T_orb, delta, tm, phi)
%
% Sec = T_orb/delta. Interior boundaries sit at (k + phi)*Sec, phi in [0, 1); the
% first and last segments are trimmed to [0, tm]. phi = 0 gives 0, Sec, 2*Sec, ...
% A boundary closer than 1e-9*Sec to 0 or tm is dropped, so no segment is
% degenerate. ts and te are column vectors with te(k) = ts(k+1).

if nargin < 4 || isempty(phi), phi = 0; end
Sec = T_orb / delta;
k = (0:ceil(tm / Sec) + 1)';
b = (k + phi) * Sec;
b = b(b > 1e-9 * Sec & b < tm - 1e-9 * Sec);
edges = [0; b; tm];
ts = edges(1:end-1);
te = edges(2:end);
end
