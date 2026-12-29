function [tc, j, inside, dg] = kink_cut_point(G, choice, gcut)
%KINK_CUT_POINT  Where to cut a piece that fails for a kink (decided 2026-12-08, user;
% MGPI_kink_recursive_cut_note.md).
%
%   [tc, j, inside] = kink_cut_point(G, choice, gcut)
%
% G       gap_test output for the piece's nodes
% choice  "A": the gap with the largest slope change |g_R - g_L| (per second, as in
%         kink_tstar.m); "B": the largest kappa = |g_R - g_L| / (|r_L| + |r_R|), the
%         slope change (gap-length units, as in the jump statistic) against how well
%         each side is a line. No threshold.
% gcut    gaps with s > gcut are not used (kicks; normally none are left here)
% Only gaps with at least 2 nodes on each side (a slope on both sides) are used.
% Locate: the side fits are lines a_L + g_L u, a_R + g_R u around the gap middle
% (u = (t - t_m) / gap length); they meet at u* = -(dg . J) / |dg|^2, J = a_R - a_L,
% dg = g_R - g_L. If t* falls outside its gap, the gap middle is used (inside = false).
% tc = NaN, j = 0 if no gap can be used.
% dg: |g_R - g_L| of the chosen gap per second (km/s^3), for the kink window's width.
tc = NaN;  j = 0;  inside = false;  dg = NaN;
ng = numel(G.s);
if ng == 0, return; end
dgu = NaN(ng, 3);
for q = 1:ng
    if isempty(G.left{q}) || isempty(G.right{q}) || size(G.left{q}, 1) < 2 || size(G.right{q}, 1) < 2, continue; end
    dgu(q, :) = G.right{q}(end - 1, :) - G.left{q}(end - 1, :);
end
hg = G.tb - G.ta;
ok = G.s <= gcut & all(isfinite(dgu), 2) & any(dgu ~= 0, 2);
if ~any(ok), return; end
switch string(choice)
    case "A"
        m = vecnorm(dgu, 2, 2) ./ hg;
    case "B"
        m = G.kappa;                        % gap_test (roundoff floor as for s)
    otherwise
        error('kink_cut_point: choice is "A" or "B"');
end
m(~ok) = -Inf;
[~, j] = max(m);
u = -dot(dgu(j, :), G.J(j, :)) / sum(dgu(j, :) .^ 2);
inside = isfinite(u) && abs(u) < 0.5;
if ~inside, u = 0; end
tc = G.tmid(j) + u * hg(j);
dg = norm(dgu(j, :)) / hg(j);
end
