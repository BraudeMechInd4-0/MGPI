function make_f6_error_vs_hs(out_dir, from_csv)
%MAKE_F6_ERROR_VS_HS  Figure F6_error_vs_Hs and its table (2026-12-27): median segment-end
% position error against median hardness H_s, Test 0 (refv2), floor 1e-8 km.
%
%   make_f6_error_vs_hs()          writes into paper2/results/paper/{figures,tables}
%   make_f6_error_vs_hs(out_dir)   writes into out_dir/{figures,tables} (created if missing)
%   make_f6_error_vs_hs(out_dir, from_csv)  redraws from an existing F6_error_vs_Hs.csv (first
%                                  10 columns) instead of reading the Test 0 rows; no data checks
%
% Groups: regime x delta (4, 8, 16, 32) x segment type (contains perigee / other), all N
% pooled. Per group and method (MGPI, interpolating MCPI, least-squares MCPI): median end
% error over the method's converged segments and median H_s over the same segments. One
% point per group and method: colour = method, marker = regime, size = delta (5 to 20 pt,
% diameter ratio 1:4), filled = perigee, hollow = other (edge 1.5 pt); log-log; dashed line
% at the floor; a median below the floor is drawn on the floor line and flagged in the table
% (median_below_floor). Revised 2026-12-27: a group whose three medians are all below the
% floor is drawn as one gray marker on the floor line (x = the MGPI row's median H_s) and
% flagged (all_three_below_floor); MGPI is drawn last (on top); the delta part of the
% legend is drawn by hand in its own small axes under the legend, because legend() caps
% marker icon sizes.
% Outputs: figures/F6_error_vs_Hs.{png,tikz}, tables/F6_error_vs_Hs.{csv,tex} (table2latex).
% Reads paper2/results/test0v3_refv2/arc_*.mat (same three-cell join as make_paper2_outputs)
% and, for the sanity checks it prints, the paper tables (paper2/results/paper) F4_above_floor_by_regime_delta,
% F4_R_by_delta_perigee and T1_by_regime. Refuses to overwrite an existing output file.
root = paper2_paths();
if nargin < 1 || isempty(out_dir), out_dir = fullfile(root, 'paper2', 'results', 'paper'); end
fd = fullfile(out_dir, 'figures');  td = fullfile(out_dir, 'tables');
outs = {fullfile(fd, 'F6_error_vs_Hs.png'), fullfile(fd, 'F6_error_vs_Hs.tikz'), fullfile(td, 'F6_error_vs_Hs.csv'), fullfile(td, 'F6_error_vs_Hs.tex')};
for i = 1:numel(outs), if isfile(outs{i}), error('make_f6_error_vs_hs:exists', 'refusing to overwrite %s', outs{i}); end, end
if ~isfolder(fd), mkdir(fd); end
if ~isfolder(td), mkdir(td); end
src = fullfile(root, 'paper2/results/test0v3_refv2');
FL = 1e-8;
MN = ["least-squares MCPI" "interpolating MCPI" "MGPI0.5"];  ML = ["l.s. MCPI" "interp. MCPI" "MGPI"];
C = [0.957 0.447 0.188; 0 0.722 0.580; 0.145 0.490 0.878];
REG = ["LEO" "MEO" "GEO" "HEO" "hard"];  MK = {'o', 's', 'd', '^', 'v'};
DS = [4 8 16 32];
if nargin >= 2 && ~isempty(from_csv)
    T = readtable(from_csv, 'TextType', 'string');  T = T(:, 1:10);
    fprintf('redraw from %s (%d rows)\n', from_csv, height(T));
    write_f6(T, fd, td, FL, ML, C, REG, MK, DS);
    return
end
% ---- load (same join as make_paper2_outputs load_test0)
fl = dir(fullfile(src, 'arc_*.mat'));  nm = fullfile({fl.folder}, {fl.name});
parts = cell(numel(nm), 1);
parfor k = 1:numel(nm)
    S = load(nm{k}, 'rows');  R = S.rows;  c = string(R.cell);
    A = R(c == MN(1), {'regime', 'delta', 'N', 'seg', 'H_s', 'has_perigee', 'e_end', 'converged'});
    A.Properties.VariableNames(end-1:end) = {'e1', 'c1'};
    for m = 2:3
        B = R(c == MN(m), {'delta', 'N', 'seg', 'e_end', 'converged'});
        B.Properties.VariableNames(end-1:end) = {sprintf('e%d', m), sprintf('c%d', m)};
        n0 = height(A);
        A = innerjoin(A, B, 'Keys', {'delta', 'N', 'seg'});
        if height(A) ~= n0 || height(B) ~= n0, error('join not one-to-one in %s', nm{k}); end
    end
    parts{k} = table(string(A.regime), A.delta, logical(A.has_perigee), A.H_s, [A.e1 A.e2 A.e3], logical([A.c1 A.c2 A.c3]), ...
        'VariableNames', {'regime', 'delta', 'has_perigee', 'H_s', 'e', 'c'});
end
P = vertcat(parts{:});
fprintf('rows (segment x N, three cells joined): %d\n', height(P));
% ---- table
rows = {};
for r = REG
    for d = DS
        for hp = [true false]
            s = P.regime == r & P.delta == d & P.has_perigee == hp;
            for m = [3 2 1]
                cm = s & P.c(:, m);  e = P.e(cm, m);
                me = median(e);
                rows(end + 1, :) = {r, d, ternary(hp, "perigee", "other"), ML(m), nnz(s), nnz(cm), median(P.H_s(cm)), me, ...
                    100 * mean(e >= FL), ternary(me < FL, "yes", "no")}; %#ok<AGROW>
            end
        end
    end
end
T = cell2table(rows, 'VariableNames', {'regime', 'delta', 'segment_type', 'method', 'segments', 'converged', 'median_H_s', ...
    'median_e_end_km', 'above_floor_pct', 'median_below_floor'});
T = write_f6(T, fd, td, FL, ML, C, REG, MK, DS);
% ---- sanity checks
fprintf('non-finite medians: H_s %d, e_end %d; groups with 0 converged: %d; medians below floor: %d of %d\n', ...
    nnz(~isfinite(T.median_H_s)), nnz(~isfinite(T.median_e_end_km)), nnz(T.converged == 0), nnz(T.median_below_floor == "yes"), height(T));
V = [fullfile(root, 'paper2', 'results', 'paper', 'tables') filesep];
A = readtable([V 'F4_above_floor_by_regime_delta.csv'], 'TextType', 'string');
dmax = 0;  pmax = 0;
for i = 1:height(A)
    q = T(T.regime == A.regime(i) & T.delta == A.delta(i) & T.method == A.method(i), :);
    if isempty(q), continue; end
    dmax = max(dmax, abs(sum(q.segments) - A.segments(i)) + abs(sum(q.converged) - A.converged(i)));
    ab = sum(q.above_floor_pct .* q.converged) / 100;
    pmax = max(pmax, abs(ab - A.above_floor(i)));
end
fprintf('vs F4_above_floor_by_regime_delta: largest count difference %d, largest above-floor count difference %.3g (%d rows)\n', dmax, pmax, height(A));
G = readtable([V 'F4_R_by_delta_perigee.csv'], 'TextType', 'string');  G = G(G.vs == "l.s. MCPI", :);
hmax = 0;
for i = 1:height(G)
    s = P.regime == G.regime(i) & P.delta == G.delta(i) & P.has_perigee == logical(G.perigee(i));
    hmax = max(hmax, abs(median(P.H_s(s)) - G.median_H_s_all(i)) / G.median_H_s_all(i));
end
fprintf('vs F4_R_by_delta_perigee median_H_s_all (group definitions): largest relative difference %.2e\n', hmax);
T1 = readtable([V 'T1_by_regime.csv'], 'TextType', 'string');
cn = {'above_floor_pct_ls', 'above_floor_pct_interp', 'above_floor_pct_MGPI'};  tmax = 0;
for i = 1:height(T1)
    for m = 1:3
        q = T(T.regime == T1.regime(i) & T.method == ML(m), :);
        tmax = max(tmax, abs(sum(q.above_floor_pct .* q.converged) / sum(q.converged) - T1.(cn{m})(i)));
    end
end
fprintf('vs T1_by_regime above-floor %%: largest difference %.2e percentage points\n', tmax);

end

function T = write_f6(T, fd, td, FL, ML, C, REG, MK, DS)
% table (with all_three_below_floor) and figure
GR = [0.55 0.55 0.55];  k = [0.35 0.35 0.35];  LW = 1.5;
MS = 5 * 4 .^ ((0:3) / 3);                                    % 5, 7.9, 12.6, 20 pt
[g, ~, ~, ~] = findgroups(T.regime, T.delta, T.segment_type);
nb = splitapply(@(x) sum(x == "yes"), T.median_below_floor, g);
nm = splitapply(@numel, T.method, g);
if any(nm ~= 3), error('make_f6_error_vs_hs: a group does not have three methods'); end
T.all_three_below_floor = repmat("no", height(T), 1);
T.all_three_below_floor(nb(g) == 3) = "yes";
fprintf('groups %d; all three below the floor: %d; below-floor rows outside those groups: %d\n', max(g), nnz(nb == 3), ...
    nnz(T.median_below_floor == "yes" & T.all_three_below_floor == "no"));
writetable(T, fullfile(td, 'F6_error_vs_Hs.csv'));
S = T;  vn = S.Properties.VariableNames;
for j = 1:numel(vn)
    x = S.(vn{j});
    if isnumeric(x), S.(vn{j}) = arrayfun(@fmt, double(x)); else, S.(vn{j}) = string(x); end
end
hd = {'regime', 'delta', 'segment type', 'method', 'segments', 'converged', 'median H_s', 'median end error (km)', ...
      'above floor (%)', 'median below floor', 'all three below floor (gray)'};
L = cell2table(cellfun(@char, table2cell(S), 'UniformOutput', false), 'VariableNames', hd);
cap = ['Test 0 (refv2), all N pooled; segments = segment x N rows in the group; medians over each method''s converged ' ...
       'segments; floor 1e-8 km; a median below the floor is drawn on the floor line; groups with all three medians ' ...
       'below the floor are drawn as one gray marker'];
cap = replace(cap, {'%', '&', '_'}, {'\\%%', '\\&', '\\_'});
tex = table2latex(L, 'F6_error_vs_Hs', cap);
fid = fopen(fullfile(td, 'F6_error_vs_Hs.tex'), 'w');  fprintf(fid, tex);  fclose(fid);
% figure
f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 580]);
ax = axes(f);  hold(ax, 'on');
for i = find(T.all_three_below_floor == "yes" & T.method == "MGPI")'
    ir = find(REG == T.regime(i));  id = find(DS == T.delta(i));
    fc = 'none';  if T.segment_type(i) == "perigee", fc = GR; end
    plot(ax, T.median_H_s(i), FL, MK{ir}, 'Color', GR, 'MarkerFaceColor', fc, 'MarkerSize', MS(id), 'LineWidth', LW, 'HandleVisibility', 'off');
end
for m = 1:3                                                   % l.s., interp., MGPI: MGPI on top
    for i = find(T.method == ML(m) & T.all_three_below_floor == "no")'
        ir = find(REG == T.regime(i));  id = find(DS == T.delta(i));
        fc = 'none';  if T.segment_type(i) == "perigee", fc = C(m, :); end
        plot(ax, T.median_H_s(i), max(T.median_e_end_km(i), FL), MK{ir}, 'Color', C(m, :), 'MarkerFaceColor', fc, ...
            'MarkerSize', MS(id), 'LineWidth', LW, 'HandleVisibility', 'off');
    end
end
yline(ax, FL, '--', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
set(ax, 'XScale', 'log', 'YScale', 'log');  yl = ylim(ax);  ylim(ax, [FL / 10, yl(2)]);
xlabel(ax, 'median H_s');  ylabel(ax, 'median segment-end position error (km)');
set(ax, 'FontSize', 9, 'Box', 'off', 'TickDir', 'out', 'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3]);
grid(ax, 'on');  ax.GridColor = [0.85 0.85 0.85];  ax.GridAlpha = 1;  ax.MinorGridAlpha = 0;
h = gobjects(0);
for m = 3:-1:1, h(end + 1) = plot(ax, NaN, NaN, 'o', 'Color', C(m, :), 'MarkerFaceColor', C(m, :), 'MarkerSize', 8, 'LineWidth', LW, 'DisplayName', ML(m)); end %#ok<AGROW>
h(end + 1) = plot(ax, NaN, NaN, 'o', 'Color', GR, 'MarkerFaceColor', GR, 'MarkerSize', 8, 'LineWidth', LW, 'DisplayName', 'all three below floor');
for ir = 1:5, h(end + 1) = plot(ax, NaN, NaN, MK{ir}, 'Color', k, 'MarkerSize', 8, 'LineWidth', LW, 'DisplayName', REG(ir)); end %#ok<AGROW>
h(end + 1) = plot(ax, NaN, NaN, 'o', 'Color', k, 'MarkerFaceColor', k, 'MarkerSize', 8, 'LineWidth', LW, 'DisplayName', 'contains perigee');
h(end + 1) = plot(ax, NaN, NaN, 'o', 'Color', k, 'MarkerFaceColor', 'none', 'MarkerSize', 8, 'LineWidth', LW, 'DisplayName', 'other');
h(end + 1) = plot(ax, NaN, NaN, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1, 'DisplayName', 'floor 1e-8 km');
% fixed layout: plot area left, legend top right, hand-drawn delta key under it
ax.Position = [0.08 0.10 0.64 0.86];
lg = legend(ax, h, 'Box', 'off', 'FontSize', 8, 'Location', 'none');
lg.Units = 'normalized';  drawnow;
lp = lg.Position;  lg.Position = [0.75, 0.96 - lp(4), lp(3), lp(4)];  drawnow;
lp = lg.Position;
kh = 0.30;  ka = axes(f, 'Position', [lp(1), lp(2) - kh - 0.01, lp(3), kh]);  hold(ka, 'on');
set(ka, 'XLim', [0 1], 'YLim', [0.4 4.6], 'Visible', 'off');
xm = 0.12;  if isprop(lg, 'ItemTokenSize'), xm = 0.5 * lg.ItemTokenSize(1) / (lp(3) * f.Position(3)); end
for id = 1:4
    yy = 5 - id;
    plot(ka, xm, yy, 'o', 'Color', k, 'MarkerSize', MS(id), 'LineWidth', LW);
    text(ka, 2 * xm + 0.06, yy, sprintf('\\delta = %d', DS(id)), 'FontSize', 8, 'VerticalAlignment', 'middle');
end
exportgraphics(f, fullfile(fd, 'F6_error_vs_Hs.png'), 'Resolution', 200);
matlab2tikz(fullfile(fd, 'F6_error_vs_Hs.tikz'), 'figurehandle', f, 'showInfo', false, 'checkForUpdates', false);
close(f);
fprintf('marker sizes (pt): %s\n', mat2str(round(MS, 2)));
end

function s = fmt(x)
if isnan(x), s = "--"; return; end
if x == round(x) && abs(x) < 1e7, s = string(sprintf('%d', x)); return; end
a = abs(x);
if a >= 0.01 && a < 1e4, s = string(sprintf('%.3g', x)); else, s = string(sprintf('%.2e', x)); end
end
function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
