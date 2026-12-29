function c = amgpi_local(lt, cellname, nmin)
%AMGPI_LOCAL  The adaptive method (amgpi_method) with the local tolerance of
% 2026-12-17 (cfg.tolmode "local"; march_arc): a standard per-step tolerance,
% independent of the arc length, as ode89.
%
%   c = amgpi_local(lt)                    MGPI 0.5, N_min 12
%   c = amgpi_local(lt, cellname, nmin)
%
% lt  struct with RelTol, AbsTol_r (km), AbsTol_v (km/s)
% Name: "A" + cell tag + "_loc" + RelTol, e.g. "AMGPI_Nmin12_loc1e-09".
% The arc-end rule (tol_rule) is not used; amgpi_method(rule, ...) stays as it was.
if nargin < 2, cellname = "MGPI0.5"; end
if nargin < 3, nmin = 12; end
c = amgpi_method([], cellname, nmin);
c.tolmode = "local";
c.local_tol = struct('RelTol', lt.RelTol, 'AbsTol_r', lt.AbsTol_r, 'AbsTol_v', lt.AbsTol_v);
c.name = c.name + sprintf("_loc%.0e", lt.RelTol);
end
