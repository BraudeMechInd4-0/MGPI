function f = force_model(arc, c)
%FORCE_MODEL  The study's force model for one arc: J2-J6, drag, SRP and the lunar
% third body, with the constants from earthConstants and the arc's own A and m
% (the same A is used for drag and SRP, as in the AMDR arc generator).
%
%   f = force_model(arc)        c = earthConstants()
%   f = force_model(arc, c)
%
% f(t, x) takes t as a scalar or row vector and x as 6x1, 6xn or nx6 (whatever
% orbit_eq_J6_drag_SRP_moon accepts), so it serves both ode78 and odeMPGI.

if nargin < 2 || isempty(c)
    c = earthConstants();
end
f = @(t, x) orbit_eq_J6_drag_SRP_moon(t, x, c.mu, c.Cd, arc.A, arc.m, c.Re, c.J, ...
                                      c.jdepoch, c.rhoSRP, c.Cr, arc.A, c.muM);
end
