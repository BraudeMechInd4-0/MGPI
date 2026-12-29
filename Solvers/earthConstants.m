function c = earthConstants()
%EARTHCONSTANTS  Single source of truth for the force-model constants and the
% benchmark numerics used by the Lambert pipelines.
%
%   c = earthConstants()
%
% Fields
%   mu, Re      - Earth gravitational parameter [km^3/s^2] and equatorial radius [km]
%   J           - zonal coefficients, J(k) = Jk, k = 1..6   (J(1) = 0 placeholder)
%   Cd, Cr      - drag and SRP coefficients
%   muM         - lunar gravitational parameter [km^3/s^2]
%   rhoSRP      - solar radiation pressure at 1 AU [N/m^2 -> km units as in orbit_eq_J6_drag_SRP_moon]
%   jdepoch     - Julian date of the epoch (2026-01-01 12:00 UT)
%   Tolr, AbsTol, RelTol, Ncheb, delta, maxIter, picardMaxIter - benchmark numerics
%
% J2 history: every file before 2026-11-25 carried J(2) = 0.01082635854, which is
% 10x too large (the true value is 1.082635854e-3). J3..J6 were always correct.
% Do not paste the J vector anywhere else; call this function.

c.mu      = 398600.5;
c.Re      = 6378.137;
c.J       = [0, 1.082635854e-3, -0.2532435346e-5, -0.1619331205e-5, ...
             -0.2277161016e-6, 0.5396484906e-6];
c.Cd      = 2.2;
c.Cr      = 1.2;
c.muM     = 4902.8;
c.rhoSRP  = 4.56e-3;
c.jdepoch = juliandate(2026, 1, 1, 12, 0, 0);

c.Tolr          = 1e-8;
c.AbsTol        = 1e-10;
c.RelTol        = 1e-12;
c.Ncheb         = 16;
c.delta         = 32;
c.maxIter       = 200;
c.picardMaxIter = 200;
end
