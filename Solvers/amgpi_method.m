function c = amgpi_method(rule, cellname, nmin)
%AMGPI_METHOD  The adaptive method as decided (plan v4 section 4, v10; 2026-12-08,
% user): tuning-free test (total, gravity vs a_pert, gap), N from {N_min, 2, 4 N_min}
% with N_min 12, tracking (kink windows carried to the same section next orbit),
% kicks cut by bisect-cut, kinks cut at t* (gap choice B) with the length limit
% step / 2^8, depth limit 8 with a warning. Any cell: "MGPI0.5", "least-squares MCPI",
% "interpolating MCPI" (the same controller). Name: "A" + the cell tag, e.g.
% "AMGPI_Nmin12_tol1e-06".
%
%   c = amgpi_method(rule)                 MGPI 0.5, N_min 12
%   c = amgpi_method(rule, cellname)
%   c = amgpi_method(rule, cellname, nmin)
if nargin < 2, cellname = "MGPI0.5"; end
if nargin < 3, nmin = 12; end
c = amgpi_configs(cellname, nmin, rule, 'tf', true, 'pieces', 2, 'maxdepth', 8, 'carryN', true, ...
    'track', true, 'kinkcut', "B", 'kinklimit', "length", 'cal_key', "none");
c.name = "A" + c.name;
end
