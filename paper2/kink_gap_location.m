function K = kink_gap_location(src, chk, tag)
%KINK_GAP_LOCATION  For derivative-discontinuity (kink) segments called jumps by the gap
% test (gap_max > 1): is the gap with the largest statistic the one that holds the
% reference band-edge crossing, or another gap? Read-only on saved node data; no
% marching is rerun (2026-12-22).
%
%   K = kink_gap_location()   src 'thrust_refv2', chk 'eps_check_refv2_500', tag 'refv2_500'
%
% Per arc file of <src>: rows, nodes (tn, Fpert), switches, edge_events. Segment label as
% in check_eps_bounds: kick if a thrust switch lies in (ts, te), else kink if a band
% edge lies in (ts, te). Kept: converged kink segments, MGPI0.5, least-squares MCPI and
% interpolating MCPI (added 2026-12-23), all N. Per segment, G = gap_test(tn, Fpert) (as check_eps_bounds stage 3):
%   gap_max  max(G.s);  j_max its gap (1..n-1)
%   j_edge   the gap(s) [tn(j), tn(j+1)) holding each edge crossing inside the segment
%   s_edge   largest G.s over the crossing gaps
%   where    "edge" (j_max is a crossing gap), "adjacent" (one gap away), "other"
%   dist     min |j_max - j_edge| in gaps;  end_gap  j_max is gap 1 or n-1
%   gap_max_saved  gap_max from <chk> for the same cell, N, delta, seg (cross-check)
%   n_cross_jmax   edge crossings inside gap j_max (2026-12-22, second run)
%   max_cross_per_gap  most crossings in any one crossing gap
% Also crossings_in_max_gap.csv: n_cross_jmax 0 / 1 / 2+ and end_gap counts, for the
% segments called jumps (gap_max > 1) and for all kink segments.
% Writes tables/kink_gap_location_<tag>/{kink_segments.csv, split.csv, summary.md};
% refuses to overwrite.

if nargin < 1 || isempty(src), src = 'thrust_refv2'; end
if nargin < 2 || isempty(chk), chk = 'eps_check_refv2_500'; end
if nargin < 3 || isempty(tag), tag = 'refv2_500'; end
base = fullfile(paper2_paths(), 'paper2', 'results');
td = fullfile(base, 'tables', ['kink_gap_location_' tag]);
if isfolder(td), error('kink_gap_location:exists', 'refusing to overwrite %s', td); end
fl = dir(fullfile(base, src, 'arc_*.mat'));
nm = {fl.name};  sd = fullfile(base, src);  cd_ = fullfile(base, chk);
parts = cell(numel(nm), 1);
t0 = tic;
parfor k = 1:numel(nm)
    parts{k} = one_file(fullfile(sd, nm{k}), fullfile(cd_, nm{k}));
end
K = vertcat(parts{:});
fprintf('%d arc files, %d converged kink segments (%.1f min)\n', numel(nm), height(K), toc(t0) / 60);
d = abs(K.gap_max - K.gap_max_saved);
fprintf('cross-check vs %s: %d with a saved value, max |diff| %.3g, NaN mismatch %d, called at c = 1: %d recomputed vs %d saved\n', ...
    chk, nnz(~isnan(K.gap_max_saved)), max(d(~isnan(d))), nnz(isnan(K.gap_max) ~= isnan(K.gap_max_saved)), ...
    nnz(K.gap_max > 1), nnz(K.gap_max_saved > 1));

% split among those called jumps at c = 1, per cell x N
[g, P] = findgroups(K(:, {'cell', 'N'}));
P.n_kink = splitapply(@numel, K.N, g);
c1 = K.gap_max > 1;
P.n_called = splitapply(@sum, c1, g);
P.n_edge = splitapply(@sum, c1 & K.where == "edge", g);
P.n_adjacent = splitapply(@sum, c1 & K.where == "adjacent", g);
P.n_other = splitapply(@sum, c1 & K.where == "other", g);
P.n_end_gap = splitapply(@sum, c1 & K.end_gap, g);
P.n_multi_edge = splitapply(@sum, c1 & K.n_edges > 1, g);
P.n_edge_on_node = splitapply(@sum, c1 & K.edge_on_node, g);
P.s_edge_p10 = splitapply(@(x, m) pc(x(m), 10), K.s_edge, c1, g);
P.s_edge_p50 = splitapply(@(x, m) pc(x(m), 50), K.s_edge, c1, g);
P.s_edge_p90 = splitapply(@(x, m) pc(x(m), 90), K.s_edge, c1, g);
P.n_s_edge_above_1 = splitapply(@(x, m) nnz(x(m) > 1), K.s_edge, c1, g);
P.s_edge_p50_other = splitapply(@(x, m) pc(x(m), 50), K.s_edge, c1 & K.where ~= "edge", g);
P.gap_max_p50_other = splitapply(@(x, m) pc(x(m), 50), K.gap_max, c1 & K.where ~= "edge", g);
P.dist_p50_other = splitapply(@(x, m) pc(x(m), 50), K.dist, c1 & K.where ~= "edge", g);

% crossings inside the largest-s gap (0 / 1 / 2+) and end-gap share: called vs all kink
X = table();
for pop = ["called" "all kink"]
    if pop == "called", w = c1; else, w = true(height(K), 1); end
    [g2, Q] = findgroups(K(w, {'cell', 'N'}));
    x = K.n_cross_jmax(w);  eg = K.end_gap(w);
    Q.population = repmat(pop, height(Q), 1);
    Q.n = splitapply(@numel, x, g2);
    Q.cross0 = splitapply(@(v) nnz(v == 0), x, g2);
    Q.cross1 = splitapply(@(v) nnz(v == 1), x, g2);
    Q.cross2plus = splitapply(@(v) nnz(v >= 2), x, g2);
    Q.end_gap = splitapply(@sum, eg, g2);
    X = [X; Q]; %#ok<AGROW>
end

mkdir(td);
writetable(K, fullfile(td, 'kink_segments.csv'));
writetable(P, fullfile(td, 'split.csv'));
writetable(X, fullfile(td, 'crossings_in_max_gap.csv'));
fid = fopen(fullfile(td, 'summary.md'), 'w');
fprintf(fid, '# Kink segments called jumps at c = 1: where is the largest gap statistic (%s, %s)\n\n', src, char(datetime('now', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'Converged kink segments; called = gap_max > 1. edge: the largest-s gap holds the band-edge crossing; adjacent: one gap away; other: further. s_edge: gap statistic at the crossing gap.\n\n');
fprintf(fid, '| cell | N | kink | called | edge | adjacent | other | end gap | s_edge p10 / p50 / p90 (called) | s_edge > 1 | other: median dist (gaps) |\n|---|---|---|---|---|---|---|---|---|---|---|\n');
for i = 1:height(P)
    fprintf(fid, '| %s | %d | %d | %d | %d | %d | %d | %d | %.3g / %.3g / %.3g | %d | %g |\n', P.cell(i), P.N(i), P.n_kink(i), ...
        P.n_called(i), P.n_edge(i), P.n_adjacent(i), P.n_other(i), P.n_end_gap(i), P.s_edge_p10(i), ...
        P.s_edge_p50(i), P.s_edge_p90(i), P.n_s_edge_above_1(i), P.dist_p50_other(i));
end
fprintf(fid, '\n## Crossings inside the largest-s gap, and largest-s gap = first or last gap\n\n');
fprintf(fid, '| cell | N | population | n | 0 | 1 | 2+ | end gap |\n|---|---|---|---|---|---|---|---|\n');
for i = 1:height(X)
    fprintf(fid, '| %s | %d | %s | %d | %d | %d | %d | %d |\n', X.cell(i), X.N(i), X.population(i), X.n(i), ...
        X.cross0(i), X.cross1(i), X.cross2plus(i), X.end_gap(i));
end
fclose(fid);
fprintf('\n');  disp(P);  disp(X);
fprintf('written to %s\n', td);
end

function v = pc(x, p)
if isempty(x), v = NaN; else, v = prctile(x, p); end
end

function T = one_file(file, chkfile)
L = load(file, 'nodes', 'rows', 'switches', 'edge_events');
R = L.rows;  nd = L.nodes;
sw = L.switches(:);  ed = [];
if isfield(L, 'edge_events') && ~isempty(L.edge_events), ed = L.edge_events.t(:); end
C = load(chkfile, 'S');  C = C.S;
ckey = string(C.cell) + "|" + C.N + "|" + C.delta + "|" + C.seg;
keep = false(height(R), 1);
[gmax, jmax, sedge, dist, nedge, nseg, gsaved, ncj, mcg] = deal(NaN(height(R), 1));
[endg, onnode] = deal(false(height(R), 1));
wh = strings(height(R), 1);
for i = 1:height(R)
    if ~any(R.cell(i) == ["MGPI0.5" "least-squares MCPI" "interpolating MCPI"]) || ~R.converged(i), continue; end   % interp. MCPI added 2026-12-23
    if any(sw > R.ts(i) & sw < R.te(i)), continue; end
    e = ed(ed > R.ts(i) & ed < R.te(i));
    if isempty(e) || isempty(nd.Fpert{i}), continue; end
    assert(nd.N(i) == R.N(i) && nd.seg(i) == R.seg(i) && nd.delta(i) == R.delta(i) && string(nd.cell(i)) == string(R.cell(i)), ...
        'nodes/rows misaligned in %s row %d', file, i);
    if iscell(nd.tn), tn = nd.tn{i}(:); else, tn = nd.tn(i, :)'; end
    G = gap_test(tn, nd.Fpert{i});
    n = numel(tn);
    [gmax(i), jmax(i)] = max(G.s);
    je = zeros(numel(e), 1);
    for k = 1:numel(e)
        jj = find(tn(1:end-1) <= e(k) & e(k) < tn(2:end), 1);
        if isempty(jj), jj = NaN; end
        je(k) = jj;
    end
    je = unique(je(~isnan(je)));
    nedge(i) = numel(e);  nseg(i) = n - 1;
    ncj(i) = nnz(e >= tn(jmax(i)) & e < tn(jmax(i) + 1));       % crossings inside the largest-s gap
    if ~isempty(je), mcg(i) = max(arrayfun(@(j) nnz(e >= tn(j) & e < tn(j + 1)), je)); else, mcg(i) = 0; end
    onnode(i) = any(min(abs(e - tn'), [], 2) < 1e-9 * (R.te(i) - R.ts(i)));
    if ~isempty(je)
        sedge(i) = max(G.s(je));
        dist(i) = min(abs(jmax(i) - je));
        if dist(i) == 0, wh(i) = "edge"; elseif dist(i) == 1, wh(i) = "adjacent"; else, wh(i) = "other"; end
    else
        wh(i) = "no_gap";
    end
    endg(i) = jmax(i) == 1 || jmax(i) == n - 1;
    m = find(ckey == string(R.cell(i)) + "|" + R.N(i) + "|" + R.delta(i) + "|" + R.seg(i), 1);
    if ~isempty(m), gsaved(i) = C.gap_max(m); end
    keep(i) = true;
end
T = table(R.arc_id(keep), string(R.regime(keep)), string(R.cell(keep)), R.N(keep), R.delta(keep), R.seg(keep), ...
    nseg(keep), nedge(keep), gmax(keep), jmax(keep), sedge(keep), wh(keep), dist(keep), endg(keep), onnode(keep), gsaved(keep), ...
    ncj(keep), mcg(keep), ...
    'VariableNames', {'arc_id', 'regime', 'cell', 'N', 'delta', 'seg', 'n_gaps', 'n_edges', 'gap_max', 'j_max', ...
    's_edge', 'where', 'dist', 'end_gap', 'edge_on_node', 'gap_max_saved', 'n_cross_jmax', 'max_cross_per_gap'});
end
