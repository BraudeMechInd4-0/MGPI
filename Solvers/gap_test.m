function G = gap_test(tn, Fp)
%GAP_TEST  Look for a jump in a_pert between neighbouring nodes (Test 6 follow-up,
% plan v3 section 4, decided 2026-12-07).
%
%   G = gap_test(tn, Fp)
%
% tn  node times (N x 1, increasing); Fp a_pert at the nodes (N x 3).
% For every gap [tn(j), tn(j+1)]: fit a_pert on up to 3 nodes left of the gap
% (j-2..j) and on up to 3 nodes right of it (j+1..j+3), each with a polynomial of
% degree (nodes - 1), extend both to the gap middle and take the difference
% J_j = right(mid) - left(mid) (the one-sided jump estimate).
%
% Statistic (revised 2026-12-07 after the first calibration): J_j against how well
% the same side fits predict the next node on their own side,
%     s_j = |J_j| / (|r_L| + |r_R| + |g_R - g_L| + 1e-10 max|Fp|),
% r_L: a polynomial through the min(3, j-1) nodes left of the gap, nearest first,
% extended to the next node out (j-3 when there is room), minus a_pert there; r_R the
% same on the right (whichever exist: none on the left of gap 1, none on the right
% of gap N-1); g_L, g_R the slopes of the two side fits at the gap middle times the
% gap length. A kink (slope jump, value continuous, as at a drag band edge) gives
% |J| <= |g_R - g_L| / 2, so s <= 1/2 (added after the second calibration, where
% kinks set the cut-off). A smooth a_pert, however peaked, gives J and r of
% the same order (s about 1). A jump in gap j gives a large J and small r (both
% fits are on one side of it): s >> 1. A gap next to the jump has a fit that
% straddles it, so its own r is large and s stays small. The first form, |J| /
% max|Fp|, is kept as s_rel: it cannot tell a jump from a sharp smooth peak.
%
% G: struct with fields
%   s      (N-1 x 1) the gap statistic (NaN where neither r_L nor r_R exists)
%   s_rel  (N-1 x 1) |J_j| / max_k |Fp_k|
%   J      (N-1 x 3) jump estimates
%   tmid   (N-1 x 1) gap middles
%   ta, tb (N-1 x 1) gap ends
%   left, right  cell (N-1 x 1) of coefficient sets for the side fits (local
%          variable u = (t - tmid) / (gap length)), 3 columns each, for evaluating
%          the side fits inside the gap (bisection)
%   rL, rR (N-1 x 1) |r_L|, |r_R| (0 where the check does not exist; added
%          2026-12-08 for the kink cut, kink_cut_point)
%   kappa  (N-1 x 1) the kink statistic (2026-12-08, user: "the jump statistic, one
%          derivative up"): |g_R - g_L| / (|r_L| + |r_R| + 1e-10 max|Fp|), slopes in
%          gap-length units; NaN unless both sides have 2 or more nodes (a slope)
tn = tn(:);  n = numel(tn);
scale = max(vecnorm(Fp, 2, 2));
G = struct('s', NaN(n - 1, 1), 's_rel', zeros(n - 1, 1), 'J', zeros(n - 1, 3), 'tmid', zeros(n - 1, 1), ...
    'ta', tn(1:end-1), 'tb', tn(2:end), 'left', {cell(n - 1, 1)}, 'right', {cell(n - 1, 1)}, 'rL', zeros(n - 1, 1), 'rR', zeros(n - 1, 1), 'kappa', NaN(n - 1, 1));
if scale == 0 || n < 2, return; end
for j = 1:n - 1
    tm = (tn(j) + tn(j + 1)) / 2;  hg = tn(j + 1) - tn(j);
    il = max(1, j - 2):j;  ir = j + 1:min(n, j + 3);
    ul = (tn(il) - tm) / hg;  ur = (tn(ir) - tm) / hg;
    cl = side_fit(ul, Fp(il, :));  cr = side_fit(ur, Fp(ir, :));
    vl = side_eval(cl, 0);  vr = side_eval(cr, 0);
    G.J(j, :) = vr - vl;
    G.s_rel(j) = norm(vr - vl) / scale;
    den = norm(side_slope(cr) - side_slope(cl));  have = false;   % slope change x gap (u-units)
    if j >= 2                                   % left check: fit nodes, then the next one out
        nl = min(3, j - 1);  ic = j - nl + 1:j;  k = j - nl;
        cc = side_fit((tn(ic) - tm) / hg, Fp(ic, :));
        G.rL(j) = norm(side_eval(cc, (tn(k) - tm) / hg) - Fp(k, :));
        den = den + G.rL(j);  have = true;
    end
    if n - j >= 2                               % right check
        nr = min(3, n - j - 1);  ic = j + 1:j + nr;  k = j + nr + 1;
        cc = side_fit((tn(ic) - tm) / hg, Fp(ic, :));
        G.rR(j) = norm(side_eval(cc, (tn(k) - tm) / hg) - Fp(k, :));
        den = den + G.rR(j);  have = true;
    end
    if have, G.s(j) = norm(vr - vl) / (den + 1e-10 * scale); end
    if numel(il) >= 2 && numel(ir) >= 2
        G.kappa(j) = norm(side_slope(cr) - side_slope(cl)) / (G.rL(j) + G.rR(j) + 1e-10 * scale);
    end
    G.tmid(j) = tm;  G.left{j} = cl;  G.right{j} = cr;
end
end

function c = side_fit(u, y)
% polynomial of degree numel(u) - 1 through the points (interpolation), per column
d = numel(u) - 1;
V = u(:) .^ (d:-1:0);
c = V \ y;                  % (d+1) x 3, highest power first
end

function g = side_slope(c)
% derivative in u at u = 0 (= gap length x d/dt): the linear coefficient
d = size(c, 1) - 1;
if d < 1, g = zeros(1, size(c, 2)); else, g = c(end - 1, :); end
end

function v = side_eval(c, u)
d = size(c, 1) - 1;
v = (u(:) .^ (d:-1:0)) * c;
end
