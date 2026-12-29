function make_paper2_outputs(out_dir, only)
%MAKE_PAPER2_OUTPUTS  Every figure and table of MGPI_results_figures_plan.md (v2,
% 2026-12-24/25), from the saved runs and CSVs; no propagation (user, 2026-12-25).
%
%   make_paper2_outputs()           -> paper2/results/paper/{figures,tables}
%   make_paper2_outputs(out_dir)    -> another (new) folder
%   make_paper2_outputs(out_dir, only)   only the listed items (string array of step labels), for checks
%
% Floor: 1e-8 km wherever a physical floor is used; the synthetic Test 2 problems keep
% their machine-precision floor 1e-13 (dimensionless) and whole arcs keep their own
% criterion (at the reference = e_end <= 10 d_end, runs.csv at_ref_end). Figures: PNG
% (200 dpi) and TikZ (matlab2tikz), same stem. Tables: CSV (full precision) and LaTeX
% (table2latex, formatted values). A manifest (manifest.csv, manifest.md) lists every
% file with its source and rule. Each item runs in its own try/catch (step) and the
% run ends with a list of failures. Refuses an existing output folder.
%
% Sources (all read-only):
%   F1a      tables/test2/test2_synth.csv (and tables/test2_bai/test2_synth_bai.csv)
%   F1b      paper2/results/test2_arcs_refv2/ (rows) + test0_crossings.mat
%   F2       tables/test2/test2_synth_alpha_fine.csv
%   T1, F4, F4-all, F5, F6   paper2/results/test0v3_refv2/ (rows, three cells)
%   T2       tables/end_error_3way_thrust_refv2_500_matched_floor1e8/practical.csv
%   F7, T-detect, T3   thrust_refv2/ (rows, nodes; all three methods in one run),
%            eps_check_refv2_500/ (table S)
%            (2026-12-27, user) T-detect: the cause test only on segments failing the
%            propagator's error test; T3 by regime: the propagator's estimate. Both
%            from march_arc criterion_local (amgpi_local) at RelTol 1e-9 and 1e-12,
%            AbsTol 1e-12 km, 1e-15 km/s (prop_est); one-line captions. T3 by N
%            (appendix): the same estimate (its bounds.csv check, old bound, dropped).
%   F9       tables/gap_cutoff_sensitivity_refv2_500/gap_cutoff_by_N.csv
%   F10      tables/local_main/runs.csv
%   T4a-c    tables/weekend_1218_results_v2/main_*.csv
%   T5a-d, F11   tables/weekend_1218_results_v2/ablation_vs_full.csv,
%            tables/ablation_cut_vs_full/abl_cut_summary.csv
%   T6       tables/burn_catch_thresholds/burn_catch_thresholds.csv
%   F12      tables/local_long14/orbit_ends.csv (2026-12-27): long14 error vs time, controllers at
%            RelTol 1e-12, delta 8; medians per day over all orbit ends (day d = (d-1, d] days)
root = paper2_paths();
M = fullfile(root, 'paper2', 'results');
TB = fullfile(M, 'tables');
if nargin < 1 || isempty(out_dir), out_dir = fullfile(M, 'paper'); end
if nargin < 2, only = strings(0); end
ctx_only = string(only);
if isfolder(out_dir), error('make_paper2_outputs:exists', 'refusing to overwrite %s', out_dir); end
fd = fullfile(out_dir, 'figures');  td = fullfile(out_dir, 'tables');
mkdir(fd);  mkdir(td);
ctx = struct('fd', fd, 'td', td, 'FL', 1e-8, 'MP', 1e-13, 'TB', TB, 'M', M);
ctx.C = [hex('#f47230'); hex('#00b894'); hex('#257de0')];   % l.s. MCPI, interp. MCPI, MGPI
ctx.MN = ["least-squares MCPI" "interpolating MCPI" "MGPI0.5"];
ctx.ML = ["l.s. MCPI" "interp. MCPI" "MGPI"];
ctx.REG = ["LEO" "MEO" "GEO" "HEO" "hard"];
ctx.RT = [1e-9 1e-12];  ctx.ATr = 1e-12;  ctx.ATv = 1e-15;   % T-detect, T3: the propagator's local tolerance (2026-12-27)
global PAPER_MANIFEST PAPER_FAIL PAPER_ONLY %#ok<GVMIS>
PAPER_ONLY = ctx_only;
PAPER_MANIFEST = cell(0, 4);  PAPER_FAIL = strings(0, 1);
t_all = tic;
step('F1a', @() f1a(ctx));
step('F1b', @() f1b(ctx));
step('F2', @() f2(ctx));
step('Test 0 items (T1, F4, F4-all, F5, F6)', @() test0_items(ctx));
step('T2', @() t2(ctx));
step('thrust items (F7, T-detect, T3)', @() thrust_items(ctx));
step('F9', @() f9(ctx));
step('F10', @() f10(ctx));
step('T4a-c', @() t4(ctx));
step('T5a-d, F11', @() t5(ctx));
step('F12', @() f12(ctx));
step('T6', @() t6(ctx));
Mf = cell2table(PAPER_MANIFEST, 'VariableNames', {'file', 'item', 'source', 'rule'});
writetable(Mf, fullfile(out_dir, 'manifest.csv'));
fid = fopen(fullfile(out_dir, 'manifest.md'), 'w');
fprintf(fid, '# Paper 2: files, sources and rules\n\nMade by `paper2/make_paper2_outputs.m` (%s), %.1f min. Floor 1e-8 km where a physical floor is used.\n\n', ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), toc(t_all) / 60);
fprintf(fid, '| file | item | source | rule |\n|---|---|---|---|\n');
for i = 1:height(Mf), fprintf(fid, '| `%s` | %s | %s | %s |\n', Mf.file{i}, Mf.item{i}, Mf.source{i}, Mf.rule{i}); end
if ~isempty(PAPER_FAIL), fprintf(fid, '\n**Failed items:** %s\n', strjoin(PAPER_FAIL, ', ')); end
fclose(fid);
fails = "none";  if ~isempty(PAPER_FAIL), fails = strjoin(PAPER_FAIL, ', '); end
fprintf('\nmake_paper2_outputs: %.1f min; %d files; failed items: %s\n', toc(t_all) / 60, height(Mf), fails);
end

%% ======================================================================= A
function f1a(ctx)
src = fullfile(ctx.TB, 'test2', 'test2_synth.csv');
T = readtable(src, 'TextType', 'string');
T = T(T.a == 1 & ismember(T.cell, ctx.MN), :);
T = add_unit(T);
B = readtable(fullfile(ctx.TB, 'test2_bai', 'test2_synth_bai.csv'), 'TextType', 'string');
B = add_unit(B(B.a == 1 & B.cell == "Bai MCPI", :));
probs = ["runge" "peaked_linear" "peaked_oscillator"];
pl = ["Runge" "peaked linear" "peaked oscillator"];
rows = {};
for where = ["end" "int"]
    for ip = 1:3
        W = wide(T(T.problem == probs(ip), :), ctx.MN, "e_" + where);
        ok = all(W.c, 2) & ~all(W.e < ctx.MP, 2);
        E = max(W.e(ok, :), ctx.MP);
        % Bai on the same units (text only), where it also converged
        [~, ib] = ismember(W.unit(ok), B.unit);  eb = NaN(nnz(ok), 1);  cb = false(nnz(ok), 1);
        h = ib > 0;  eb(h) = B.("e_" + where)(ib(h));  cb(h) = B.converged(ib(h));
        rows(end + 1, :) = {pl(ip), where, nnz(ok), median(E(:, 1)), median(E(:, 2)), median(E(:, 3)), ...
            nnz(cb), median(max(eb(cb), ctx.MP)), median(max(E(cb, 1), ctx.MP))}; %#ok<AGROW>
    end
end
R = cell2table(rows, 'VariableNames', {'problem', 'where', 'n_units', 'median_ls', 'median_interp', 'median_MGPI', ...
    'n_units_Bai', 'median_Bai', 'median_ls_same_units_as_Bai'});
put_table(R, 'F1a_synthetic_end_interior', 'F1a', src + " ; tables/test2_bai/test2_synth_bai.csv", ...
    "a = 1, N 6-32 both parities, all t0/k0/w0/b; units where all three converged and not all three below 1e-13; errors floored at 1e-13; medians", ctx, ...
    {'problem', 'where', 'units', 'l.s. MCPI', 'interp. MCPI', 'MGPI', 'units (Bai)', 'Bai MCPI', 'l.s. MCPI (Bai units)'});
f = fig(900, 380);
Y = [R.median_ls R.median_interp R.median_MGPI];
xl = strcat(R.problem, ", ", replace(R.where, ["end" "int"], ["end" "interior"]));
bars(Y, xl, ctx.C, ctx.ML, 'median error (dimensionless)');
save_fig(f, ctx, 'F1a_synthetic_end_interior', 'F1a', src, "as the table");
end

function f1b(ctx)
src = fullfile(ctx.M, 'test2_arcs_refv2');
T = collect_results('test2_arcs_refv2');
X = load(fullfile(ctx.M, 'test0_crossings.mat'), 'crossings');
T = innerjoin(T, X.crossings(:, {'arc_id', 'delta', 'seg', 'crosses'}), 'Keys', {'arc_id', 'delta', 'seg'});
% segment selection as analyze_test2.m:128-147 with the floor 1e-8 (decade used if the
% median l.s. MCPI e_end at N = 16 >= 10 x floor; up to 200 segments per decade, seed 7)
ref = T(T.cell == "least-squares MCPI" & T.N == 16, {'arc_id', 'delta', 'seg', 'H_s', 'e_end', 'crosses'});
ref.decade = floor(log10(max(ref.H_s, 1e-16)));
ref.group = repmat("smooth", height(ref), 1);  ref.group(ref.crosses) = "crossing";
[gd, D] = findgroups(ref(:, {'group', 'decade'}));
D.median_e_MCPI = splitapply(@median, ref.e_end, gd);
D.used = D.median_e_MCPI >= 10 * ctx.FL;
rs = RandStream('mlfg6331_64', 'Seed', 7);
pick = false(height(ref), 1);
for i = find(D.used)'
    m = find(gd == i);
    pick(m(randperm(rs, numel(m), min(200, numel(m))))) = true;
end
sel = ref(pick, {'arc_id', 'delta', 'seg', 'group'});
R0 = innerjoin(T(ismember(T.cell, ctx.MN), :), sel, 'Keys', {'arc_id', 'delta', 'seg'});
R0.unit = strcat(string(R0.arc_id), '_', string(R0.delta), '_', string(R0.seg), '_', string(R0.N));
rows = {};
for g = ["smooth" "crossing"]
    for where = ["end" "int"]
        W = wide(R0(R0.group == g, :), ctx.MN, "e_" + where);
        ok = all(W.c, 2) & ~all(W.e < ctx.FL, 2);
        segid = regexprep(W.unit(ok), '_\d+$', '');
        rows(end + 1, :) = {g, where, numel(unique(segid)), nnz(ok), median(W.e(ok, 1)), median(W.e(ok, 2)), median(W.e(ok, 3))}; %#ok<AGROW>
    end
end
R = cell2table(rows, 'VariableNames', {'group', 'where', 'segments', 'units', 'median_ls_km', 'median_interp_km', 'median_MGPI_km'});
put_table(R, 'F1b_real_end_interior', 'F1b', string(src) + " ; test0_crossings.mat", ...
    "50 arcs, N 6-32; segments as analyze_test2 (H_s decades with median l.s. MCPI e_end >= 1e-7 km, 200 per decade, seed 7); units = segment x N where all three converged and not all three below 1e-8 km; medians of the raw errors", ctx, ...
    {'group', 'where', 'segments', 'units', 'l.s. MCPI (km)', 'interp. MCPI (km)', 'MGPI (km)'});
f = fig(800, 380);
Y = [R.median_ls_km R.median_interp_km R.median_MGPI_km];
xl = strcat(R.group, ", ", replace(R.where, ["end" "int"], ["end" "interior"]));
bars(Y, xl, ctx.C, ctx.ML, 'median error (km)');
save_fig(f, ctx, 'F1b_real_end_interior', 'F1b', string(src), "as the table");
end

function f2(ctx)
src = fullfile(ctx.TB, 'test2', 'test2_synth_alpha_fine.csv');
T = readtable(src, 'TextType', 'string');
T = add_unit(T);
al = [0.3 0.35 0.4 0.45 0.5 0.55 0.6 0.65 0.7];
I = T(T.cell == "interpolating MCPI", {'unit', 'a', 'N', 'e_end', 'converged'});
rows = {};
for a = [1 3]
    for k = 1:numel(al)
        c = sprintf("GGL(%g)/meas1", al(k));
        G = T(T.cell == c & T.a == a, {'unit', 'e_end', 'converged'});
        Ia = I(I.a == a, {'unit', 'N', 'e_end', 'converged'});
        Ia.Properties.VariableNames(3:4) = {'e_I', 'c_I'};  G.Properties.VariableNames(2:3) = {'e_G', 'c_G'};
        J = innerjoin(G, Ia, 'Keys', 'unit');
        ok = J.c_G & J.c_I & ~(J.e_G < ctx.MP & J.e_I < ctx.MP);
        d = log10(max(J.e_I(ok), ctx.MP)) - log10(max(J.e_G(ok), ctx.MP));
        for par = ["all" "even" "odd"]
            s = true(size(d));  n = J.N(ok);
            if par == "even", s = mod(n, 2) == 0; elseif par == "odd", s = mod(n, 2) == 1; end
            rows(end + 1, :) = {a, al(k), c, par, nnz(s), mean(d(s)), median(d(s))}; %#ok<AGROW>
        end
    end
end
R = cell2table(rows, 'VariableNames', {'a', 'alpha', 'cell', 'parity', 'n', 'mean_decades_over_interp', 'median_decades_over_interp'});
% check: GGL(0.5)/meas1 is MGPI (same rows)
m1 = T(T.cell == "GGL(0.5)/meas1", {'unit', 'e_end'});  m2 = T(T.cell == "MGPI0.5", {'unit', 'e_end'});
Jc = innerjoin(m1, m2, 'Keys', 'unit');
big = Jc.e_end_m1 > ctx.MP & Jc.e_end_m2 > ctx.MP;
lr = abs(log10(Jc.e_end_m1(big) ./ Jc.e_end_m2(big)));
fprintf('F2 check: GGL(0.5)/meas1 vs MGPI0.5 over %d units with both e_end > 1e-13: largest |log10 ratio| %.2e, units differing by > 1%%: %d\n', ...
    nnz(big), max(lr), nnz(lr > log10(1.01)));
put_table(R, 'F2_alpha_spike', 'F2', src, ...
    "e_end; GGL(alpha) nodes, measure-1 weights, Legendre fit; vs interpolating MCPI per unit (problem, parameters, N), both converged, not both below 1e-13, floored at 1e-13; all problems, N 6-32", ctx);
f = fig(560, 380);  hold on;
mk = {'-o', '-s'};  cc = [ctx.C(3, :); 0.4 0.4 0.4];
for j = 1:2
    a = [1 3];  r = R(R.a == a(j) & R.parity == "all", :);
    plot(r.alpha, r.mean_decades_over_interp, mk{j}, 'Color', cc(j, :), 'LineWidth', 1.5, 'MarkerFaceColor', cc(j, :), ...
        'DisplayName', sprintf('a = %d', a(j)));
end
xlabel('\alpha (GGL nodes)');  ylabel('mean decades gained over interp. MCPI');
legend('Location', 'northwest', 'Box', 'off');  style();
save_fig(f, ctx, 'F2_alpha_spike', 'F2', src, "parity all; mean (the table also gives medians and parity)");
end

%% ======================================================================= B
function test0_items(ctx)
src = fullfile(ctx.M, 'test0v3_refv2');
P = load_test0(src, ctx.MN);
fprintf('Test 0: %d segment x N rows (three cells joined)\n', height(P));
FL = ctx.FL;
% ---------------- T1
rows = {};  foot = {};
for r = ctx.REG
    s = P.regime == r;
    sh = zeros(1, 3);
    for m = 1:3, cm = s & P.c(:, m); sh(m) = 100 * mean(P.e(cm, m) > FL); end
    rr = zeros(1, 2);  w2 = zeros(1, 2);  nu = zeros(1, 2);
    for k = 1:2
        both = s & P.c(:, k) & P.c(:, 3);
        u = both & P.e(:, k) >= FL & P.e(:, 3) >= FL;
        R_ = P.e(u, k) ./ P.e(u, 3);
        rr(k) = median(R_);  w2(k) = 100 * mean(R_ < 0.5);  nu(k) = nnz(u);
        foot(end + 1, :) = {r, ctx.ML(k), nnz(both & P.e(:, 3) < FL & P.e(:, k) >= FL), nnz(both & P.e(:, k) < FL & P.e(:, 3) >= FL), ...
            nnz(both & P.e(:, k) < FL & P.e(:, 3) < FL)}; %#ok<AGROW>
    end
    rows(end + 1, :) = {r, sh(1), sh(2), sh(3), rr(1), rr(2), w2(1), w2(2), nu(1), nu(2)}; %#ok<AGROW>
end
T1 = cell2table(rows, 'VariableNames', {'regime', 'above_floor_pct_ls', 'above_floor_pct_interp', 'above_floor_pct_MGPI', ...
    'median_R_vs_ls', 'median_R_vs_interp', 'MGPI_worse2x_pct_vs_ls', 'MGPI_worse2x_pct_vs_interp', 'pairs_vs_ls', 'pairs_vs_interp'});
put_table(T1, 'T1_by_regime', 'T1', src, ...
    "floor 1e-8 km; above-floor % over each method's converged segments; R = e_end(MCPI)/e_end(MGPI), median over pairs both converged and both >= floor, pooled over delta and N; worse 2x = R < 0.5 over the same pairs", ctx, ...
    {'regime', '% above floor, l.s.', '% above floor, interp.', '% above floor, MGPI', 'median R vs l.s.', 'median R vs interp.', ...
     'MGPI worse 2x vs l.s. (%)', 'MGPI worse 2x vs interp. (%)', 'pairs vs l.s.', 'pairs vs interp.'});
F = cell2table(foot, 'VariableNames', {'regime', 'MCPI', 'only_MGPI_below_floor', 'only_MCPI_below_floor', 'both_below_floor'});
put_table(F, 'T1_footnote_one_below_floor', 'T1 footnote', src, "converged pairs, floor 1e-8 km", ctx);
% check against censored_by_regime.csv (floor 1e-8 re-analysis)
for k = 1:2
    tag = ["least-squares_MCPI_vs_MGPI0.5" "interpolating_MCPI_vs_MGPI0.5"];
    C = readtable(fullfile(ctx.TB, 'test0v3_refv2_floor1e8', tag(k), 'censored_by_regime.csv'), 'TextType', 'string');
    C = C(C.floor_km == FL, :);
    [~, i] = ismember(ctx.REG', C.regime);
    v = T1{:, 4 + k};
    fprintf('T1 check vs %s: largest relative difference of median R %.2e\n', tag(k), max(abs(v - C.median_R_unc(i)) ./ C.median_R_unc(i)));
end
% ---------------- F4 / F4-all / F6 tabulation
ds = [4 8 16 32];
rows = {};
for r = ctx.REG
    for d = ds
        for hp = [true false]
            s = P.regime == r & P.delta == d & P.has_perigee == hp;
            for k = 1:2
                u = s & P.c(:, k) & P.c(:, 3) & P.e(:, k) >= FL & P.e(:, 3) >= FL;
                rows(end + 1, :) = {r, d, hp, ctx.ML(k), nnz(u), median(P.e(u, k) ./ P.e(u, 3)), median(P.H_s(u)), median(P.H_s(s))}; %#ok<AGROW>
            end
        end
    end
end
G = cell2table(rows, 'VariableNames', {'regime', 'delta', 'perigee', 'vs', 'pairs', 'median_R', 'median_H_s_pairs', 'median_H_s_all'});
put_table(G, 'F4_R_by_delta_perigee', 'F4, F4-all, F6', src, ...
    "floor 1e-8 km; pairs both converged and both >= floor; all N pooled; perigee = has_perigee", ctx);
% above-floor counts per regime, delta and method (why F4 has missing points)
rows = {};
for r = ctx.REG
    for d = ds
        s = P.regime == r & P.delta == d;
        for m = 1:3
            cm = s & P.c(:, m);  e = P.e(cm, m);
            rows(end + 1, :) = {r, d, ctx.ML(m), nnz(s), nnz(cm), nnz(e >= FL), 100 * mean(e >= FL), median(e), max(e)}; %#ok<AGROW>
        end
    end
end
A = cell2table(rows, 'VariableNames', {'regime', 'delta', 'method', 'segments', 'converged', 'above_floor', 'above_floor_pct', 'median_e_end_km', 'max_e_end_km'});
put_table(A, 'F4_above_floor_by_regime_delta', 'F4', src, ...
    "floor 1e-8 km; converged segments per method; above floor = e_end >= 1e-8; all N pooled; F4 needs both methods above the floor", ctx);
% check: HEO vs interp against heo_R_by_delta.csv (floor 1e-8)
H = readtable(fullfile(ctx.TB, 'test0v3_refv2_floor1e8', 'interpolating_MCPI_vs_MGPI0.5', 'heo_R_by_delta.csv'));
g = G(G.regime == "HEO" & G.vs == "interp. MCPI", :);
dd = [];
for i = 1:height(H)
    j = g.delta == H.delta(i) & g.perigee == logical(H.has_perigee(i));
    dd(end + 1) = abs(g.median_R(j) - H.median_R_unc(i)) / H.median_R_unc(i); %#ok<AGROW>
end
fprintf('F4 check vs heo_R_by_delta.csv: largest relative difference %.2e\n', max(dd));
mk = {'o', 's'};  ls_ = {'-', '--'};
for r = ctx.REG
    f = fig(520, 400);  hold on;
    for k = 1:2
        for hp = [true false]
            q = G(G.regime == r & G.vs == ctx.ML(k) & G.perigee == hp, :);
            fc = ctx.C(k, :);  if ~hp, fc = 'w'; end
            plot(q.delta, q.median_R, [ls_{k} mk{1 + ~hp}], 'Color', ctx.C(k, :), 'LineWidth', 1.5, 'MarkerFaceColor', fc, ...
                'MarkerSize', 7, 'DisplayName', sprintf('vs %s, %s', ctx.ML(k), ternary(hp, 'perigee', 'other')));
        end
    end
    set(gca, 'XScale', 'linear', 'YScale', 'log', 'XTick', ds, 'XLim', [2 34]);  yline(1, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    xlabel('segments per orbit \delta');  ylabel('median R');  title(char(r), 'FontWeight', 'normal');
    legend('Location', 'best', 'Box', 'off');  style();
    save_fig(f, ctx, char("F4_R_vs_delta_" + r), 'F4', src, "as F4_R_by_delta_perigee");
end
% F4-all
f = fig(760, 520);  hold on;
rm = {'o', 's', 'd', '^', 'v'};
for k = 1:2
    for ir = 1:5
        for hp = [true false]
            q = G(G.regime == ctx.REG(ir) & G.vs == ctx.ML(k) & G.perigee == hp, :);
            fc = ctx.C(k, :);  if ~hp, fc = 'w'; end
            plot(q.delta, q.median_R, [ls_{k} rm{ir}], 'Color', ctx.C(k, :), 'LineWidth', 1.2, 'MarkerFaceColor', fc, 'MarkerSize', 6, ...
                'DisplayName', sprintf('%s, vs %s, %s', ctx.REG(ir), ctx.ML(k), ternary(hp, 'perigee', 'other')));
        end
    end
end
set(gca, 'XScale', 'linear', 'YScale', 'log', 'XTick', ds, 'XLim', [2 34]);  yline(1, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
xlabel('segments per orbit \delta');  ylabel('median R');
legend('Location', 'eastoutside', 'Box', 'off', 'FontSize', 7);  style();
save_fig(f, ctx, 'F4all_R_vs_delta', 'F4-all', src, "as F4_R_by_delta_perigee");
% F6
f = fig(760, 520);  hold on;
for k = 1:2
    for ir = 1:5
        for hp = [true false]
            q = sortrows(G(G.regime == ctx.REG(ir) & G.vs == ctx.ML(k) & G.perigee == hp & G.pairs > 0, :), 'median_H_s_pairs');
            fc = ctx.C(k, :);  if ~hp, fc = 'w'; end
            plot(q.median_H_s_pairs, q.median_R, [ls_{k} rm{ir}], 'Color', ctx.C(k, :), 'LineWidth', 1, 'MarkerFaceColor', fc, 'MarkerSize', 6, ...
                'DisplayName', sprintf('%s, vs %s, %s', ctx.REG(ir), ctx.ML(k), ternary(hp, 'perigee', 'other')));
        end
    end
end
set(gca, 'XScale', 'log', 'YScale', 'log');  yline(1, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
xlabel('median H_s of the group');  ylabel('median R of the group');
legend('Location', 'eastoutside', 'Box', 'off', 'FontSize', 7);  style();
save_fig(f, ctx, 'F6_R_vs_Hs', 'F6', src, "points = regime x delta x perigee/other; median H_s over the same pairs as R (lines join delta within a regime)");
% ---------------- F5
Mb = linspace(-pi, pi, 13);
rows = {};
s16 = P.N == 16;
Mw = mod(P.M_mid + pi, 2 * pi) - pi;                 % perigee at 0
for r = ctx.REG
    for d = ds
        s = s16 & P.regime == r & P.delta == d;
        b = discretize(Mw(s), Mb);  h = P.H_s(s);
        for i = 1:12
            rows(end + 1, :) = {r, d, rad2deg(Mb(i)), rad2deg(Mb(i + 1)), nnz(b == i), median(h(b == i))}; %#ok<AGROW>
        end
    end
end
F5 = cell2table(rows, 'VariableNames', {'regime', 'delta', 'M_from_deg', 'M_to_deg', 'segments', 'median_H_s'});
put_table(F5, 'F5_Hs_vs_mean_anomaly', 'F5', src, "N = 16; mean anomaly at the segment middle, perigee at 0 (12 bins); H_s from the l.s. MCPI rows (orbit property)", ctx);
cd_ = lines(4);
for ir = 1:5
    f = fig(560, 420);  hold on;
    for j = 1:4
        q = F5(F5.regime == ctx.REG(ir) & F5.delta == ds(j), :);
        semilogy((q.M_from_deg + q.M_to_deg) / 2, q.median_H_s, '-o', 'Color', cd_(j, :), 'LineWidth', 1.2, 'MarkerSize', 5, ...
            'MarkerFaceColor', cd_(j, :), 'DisplayName', sprintf('\\delta = %d', ds(j)));
    end
    set(gca, 'YScale', 'log', 'XLim', [-180 180], 'XTick', -180:90:180);
    xlabel('mean anomaly (deg)');  ylabel('median H_s (N = 16)');
    legend('Location', 'best', 'Box', 'off');  style();
    save_fig(f, ctx, char("F5_Hs_vs_mean_anomaly_" + ctx.REG(ir)), 'F5', src, ctx.REG(ir) + "; as F5_Hs_vs_mean_anomaly table");
end
end

function P = load_test0(src, MN)
fl = dir(fullfile(src, 'arc_*.mat'));
nm = fullfile({fl.folder}, {fl.name});
parts = cell(numel(nm), 1);
parfor k = 1:numel(nm)
    S = load(nm{k}, 'rows');  R = S.rows;
    c = string(R.cell);
    A = R(c == MN(1), {'regime', 'delta', 'N', 'seg', 'H_s', 'M_mid', 'has_perigee', 'e_end', 'converged'});
    A.Properties.VariableNames(end-1:end) = {'e1', 'c1'};
    for m = 2:3
        B = R(c == MN(m), {'delta', 'N', 'seg', 'e_end', 'converged'});
        B.Properties.VariableNames(end-1:end) = {sprintf('e%d', m), sprintf('c%d', m)};
        n0 = height(A);
        A = innerjoin(A, B, 'Keys', {'delta', 'N', 'seg'});
        if height(A) ~= n0 || height(B) ~= n0, error('load_test0: join not one-to-one in %s', nm{k}); end
    end
    parts{k} = table(string(A.regime), A.delta, A.N, A.H_s, A.M_mid, logical(A.has_perigee), [A.e1 A.e2 A.e3], ...
        logical([A.c1 A.c2 A.c3]), 'VariableNames', {'regime', 'delta', 'N', 'H_s', 'M_mid', 'has_perigee', 'e', 'c'});
end
P = vertcat(parts{:});
end

%% ======================================================================= C
function t2(ctx)
src = fullfile(ctx.TB, 'end_error_3way_thrust_refv2_500_matched_floor1e8', 'practical.csv');
A = readtable(src, 'TextType', 'string');
fprintf('T2: converged_pct range %.4g to %.4g; floor %g\n', min(A.converged_pct), max(A.converged_pct), unique(A.floor_km));
labs = ["kick" "kink" "both" "smooth"];  ln = ["jump" "derivative discontinuity" "jump and derivative discontinuity" "smooth"];
meth = ["least-squares MCPI" "interpolating MCPI" "MGPI0.5"];
rows = {};
for r = ["LEO" "MEO" "GEO" "HEO" "hard"]
    for il = 1:4
        q = A(A.regime == r & A.label == labs(il), :);
        if isempty(q) || all(q.segments == 0), rows(end + 1, :) = {r, ln(il), 0, NaN, NaN, NaN, NaN, NaN, NaN, NaN}; continue; end %#ok<AGROW>
        v = NaN(1, 6);
        for m = 1:3
            x = q(q.method == meth(m), :);
            v(2 * m - 1) = x.median_e_end_km;  v(2 * m) = x.above_floor_pct;
        end
        rows(end + 1, :) = {r, ln(il), q.segments(1), v(1), v(2), v(3), v(4), v(5), v(6), min(q.converged_pct)}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'regime', 'label', 'segments', 'median_ls_km', 'above_pct_ls', 'median_interp_km', ...
    'above_pct_interp', 'median_MGPI_km', 'above_pct_MGPI', 'min_converged_pct'});
put_table(T, 'T2_end_error_discontinuities', 'T2', src, ...
    "thrust run, 500 arcs, N >= 12, delta >= 8; medians over segments where all three converged; % above 1e-8 km; label from the reference (switch / band edge inside the segment)", ctx, ...
    {'regime', 'segment', 'segments', 'l.s. median (km)', 'l.s. % above', 'interp. median (km)', 'interp. % above', 'MGPI median (km)', 'MGPI % above', 'min % converged'});
end

function thrust_items(ctx)
srcs = "thrust_refv2/, eps_check_refv2_500/";
[Q, Bt] = load_thrust(ctx);
fprintf('thrust: %d segment x N rows; regimes %s\n', height(Q), strjoin(unique(Q.regime)', ' '));
FL = ctx.FL;
lab_names = ["kick" "kink" "both" "smooth"];  ln = ["jump" "derivative discontinuity" "jump and derivative discontinuity" "smooth"];
% ---------------- F7
rows = {};
k = Q.label == "kick";  a3 = all(Q.c, 2);
for by = ["N" "delta"]
    v = unique(Q.(by))';
    for x = v
        s = k & a3 & Q.(by) == x;
        rows(end + 1, :) = {by, x, nnz(s), median(Q.e(s, 1)), median(Q.e(s, 2)), median(Q.e(s, 3)), nnz(k & Q.(by) == x)}; %#ok<AGROW>
    end
end
F7 = cell2table(rows, 'VariableNames', {'by', 'value', 'segments_all3_converged', 'median_ls_km', 'median_interp_km', 'median_MGPI_km', 'segments'});
put_table(F7, 'F7_jump_error_vs_N_delta', 'F7', srcs, ...
    "jump segments (a thrust switch strictly inside); all regimes pooled; by N: all delta pooled; by delta: all N pooled; medians over segments where all three converged", ctx);
mk = {'o', 's', 'd'};
by = ["N" "delta"];  nm7 = ["F7a_jump_error_vs_N" "F7b_jump_error_vs_delta"];
for p = 1:2
    f = fig(560, 420);  hold on;
    q = F7(F7.by == by(p), :);
    for m = 1:3
        y = q{:, 3 + m};
        plot(q.value, y, ['-' mk{m}], 'Color', ctx.C(m, :), 'LineWidth', 1.5, 'MarkerFaceColor', ctx.C(m, :), 'MarkerSize', 6, 'DisplayName', ctx.ML(m));
    end
    set(gca, 'XScale', 'linear', 'YScale', 'log');
    if p == 2, set(gca, 'XTick', unique(q.value), 'XLim', [2 34]); xlabel('segments per orbit \delta'); else, xlabel('nodes N'); end
    ylabel('median end error on jump segments (km)');  legend('Location', 'best', 'Box', 'off');  style();
    save_fig(f, ctx, char(nm7(p)), 'F7', srcs, "as the F7 table, by " + by(p));
end
% ---------------- T-detect
% (2026-12-27, user) as in the propagator: the cause test only on segments failing the
% error test (march_arc.m: pass -> break at 512-521; cause ispert = Bp > Bg at 522).
% Error test = criterion_local of amgpi_local at RelTol 1e-9 and 1e-12 (AbsTol 1e-12 km,
% 1e-15 km/s), g from contraction_rate (prop_est below). Shares are of the failed segments.
s = Q.N >= 12 & Q.delta >= 8;
rows = {};
for it = 1:numel(ctx.RT)
    for il = 1:4
        for m = 1:3
            x = s & Q.label == lab_names(il) & Q.c(:, m);
            f = x & ~Q.pass(:, m + 3 * (it - 1));
            pert = Q.pert(f, m + 3 * (it - 1));  gp = Q.gap(f, m);  okg = ~isnan(gp);
            rows(end + 1, :) = {ctx.RT(it), ln(il), ctx.ML(m), nnz(x), nnz(f), 100 * nnz(f) / max(nnz(x), 1), ...
                100 * mean(pert), 100 * mean(pert(okg) & gp(okg) > 1), 100 * mean(pert(okg) & gp(okg) <= 1), nnz(okg)}; %#ok<AGROW>
        end
    end
end
TD = cell2table(rows, 'VariableNames', {'RelTol', 'label', 'method', 'segments', 'failed', 'failed_pct', ...
    'blamed_nongrav_pct', 'called_jump_pct', 'called_deriv_disc_pct', 'failed_with_gap'});
put_table(TD, 'Tdetect_decisions', 'T-detect', srcs, ...
    "N >= 12, delta >= 8, converged segments; label from the reference; error test = march_arc criterion_local (amgpi_local) at RelTol 1e-9 and 1e-12, AbsTol 1e-12 km and 1e-15 km/s: 2 p^2 g E_tot <= tol_r and 2 p g E_tot <= tol_v, E_tot = last 3 coefficients of A F above 100 eps max|c|, g = 1/(1 - rho), rho = contraction_rate of the stored Picard history; shares over the segments failing it (the propagator runs the cause test only then); cause: non-grav. if E_pert > E_grav (last 3 of A F_pert vs A(F - F_pert)); gap = gap_max of the bound-check table S (cut-off 1); called jump = non-grav. and gap > 1; called derivative discontinuity = non-grav. and gap <= 1", ctx, ...
    {'RelTol', 'segment', 'method', 'segments', 'error test failed', '% failed', '% blamed on non-grav.', '% called jump', '% called deriv. disc.', 'failed with gap'}, ...
    'Error-test failures and their classification by segment type and method, $N \\ge 12$, $\\delta \\ge 8$.');
% ---------------- T3 (bounds, last rows, as check_eps_bounds analyze)
B = Bt;
rows = {};  rowsN = {};
% T3 by regime (2026-12-27, user): the propagator's estimate e_r = 2 p^2 g E_tot
% (march_arc criterion_local, prop_est below), per RelTol (enters through rho only)
for it = 1:numel(ctx.RT)
    for m = 1:3
        for r = [ctx.REG "all"]
            x = B.method == ctx.MN(m) & B.label == "smooth" & B.conv & B.N >= 12;
            if r ~= "all", x = x & B.regime == r; end
            Bx = B(x, :);  Bx.be = Bx.be_prop(:, it);
            [u, ratio, n, na] = bstats(Bx, FL);
            rows(end + 1, :) = {ctx.RT(it), r, ctx.ML(m), n, u, na, ratio}; %#ok<AGROW>
        end
    end
end
% T3 by N (2026-12-27, user): the same propagator estimate, per RelTol
for it = 1:numel(ctx.RT)
    for m = 1:3
        for N = unique(B.N)'
            x = B.method == ctx.MN(m) & B.label == "smooth" & B.conv & B.N == N;
            Bx = B(x, :);  Bx.be = Bx.be_prop(:, it);
            [u, ratio, n, na] = bstats(Bx, FL);
            rowsN(end + 1, :) = {ctx.RT(it), N, ctx.ML(m), n, u, na, ratio}; %#ok<AGROW>
        end
    end
end
T3 = cell2table(rows, 'VariableNames', {'RelTol', 'regime', 'method', 'smooth_segments', 'unsafe_per_100k', 'segments_above_floor', 'median_estimate_over_true'});
put_table(T3, 'T3_error_estimate_by_regime', 'T3', srcs, ...
    "smooth converged segments, N >= 12; estimate = the propagator's (march_arc criterion_local, amgpi_local): e_r = 2 p^2 g E_tot, E_tot = last 3 coefficients of A F above 100 eps max|c|, g = 1/(1 - rho), rho = contraction_rate of the stored Picard history with the cut-off 0.1 min(tol_r, tol_v) at RelTol 1e-9 / 1e-12, AbsTol 1e-12 km, 1e-15 km/s; true = segment-end position error against refv2; unsafe = true end error above the floor and above the estimate, per 100,000 smooth segments; ratio = median estimate / true over true > 1e-8 km", ctx, ...
    {'RelTol', 'regime', 'method', 'smooth segments', 'unsafe per 100,000', 'segments above floor', 'estimate / true (median)'}, ...
    'Propagator error estimate against true segment-end error, smooth converged segments, $N \\ge 12$.');
T3N = cell2table(rowsN, 'VariableNames', {'RelTol', 'N', 'method', 'smooth_segments', 'unsafe_per_100k', 'segments_above_floor', 'median_estimate_over_true'});
put_table(T3N, 'T3_error_estimate_by_N', 'T3 appendix', srcs, "as T3, all regimes, per N (N = 8 to 25)", ctx, ...
    {'RelTol', 'N', 'method', 'smooth segments', 'unsafe per 100,000', 'segments above floor', 'estimate / true (median)'}, ...
    'Propagator error estimate against true segment-end error by $N$, smooth converged segments.');
% check: the N >= 12 rows of T3 by N add up to T3's "all" rows (segments, above floor, unsafe)
mx = 0;
for it = 1:numel(ctx.RT)
    for m = 1:3
        a = T3(T3.RelTol == ctx.RT(it) & T3.method == ctx.ML(m) & T3.regime == "all", :);
        q = T3N(T3N.RelTol == ctx.RT(it) & T3N.method == ctx.ML(m) & T3N.N >= 12, :);
        mx = max([mx, abs(sum(q.smooth_segments) - a.smooth_segments), abs(sum(q.segments_above_floor) - a.segments_above_floor), ...
            abs(sum(q.unsafe_per_100k .* q.smooth_segments) / sum(q.smooth_segments) - a.unsafe_per_100k)]);
    end
end
fprintf('T3 check: T3 by N (N >= 12) against T3 all regimes, largest difference %.2e\n', mx);
end

function [u, ratio, n, na] = bstats(T, FL)
n = height(T);
a = T.e_end > FL & isfinite(T.be) & ~isnan(T.be);
na = nnz(a);
u = 1e5 * nnz(a & T.e_end > T.be) / max(n, 1);
ratio = median(T.be(a) ./ T.e_end(a));
end

function [Q, Bt] = load_thrust(ctx)
base = ctx.M;
fl = dir(fullfile(base, 'thrust_refv2', 'arc_*.mat'));
nm = {fl.name};
MN = ctx.MN;  RT = ctx.RT;  ATr = ctx.ATr;  ATv = ctx.ATv;  nt = numel(RT);
parts = cell(numel(nm), 1);  bparts = cell(numel(nm), 1);
parfor k = 1:numel(nm)
    % one thrust run holds all three methods (thrust_refv2, bound check eps_check_refv2_500)
    L = load(fullfile(base, 'thrust_refv2', nm{k}), 'rows', 'nodes', 'switches', 'edge_events');
    E1 = load(fullfile(base, 'eps_check_refv2_500', nm{k}), 'S');
    R = L.rows;  ND = L.nodes;
    if height(R) ~= height(ND) || any(R.seg ~= ND.seg) || any(R.N ~= ND.N) || any(string(R.cell) ~= string(ND.cell))
        error('rows and nodes not aligned: %s', nm{k});
    end
    sw = L.switches(:);  ee = [];
    if isfield(L, 'edge_events') && ~isempty(L.edge_events), ee = L.edge_events.t(:); end
    c = string(R.cell);
    % cause test per row (march_arc criterion_tf)
    cp = false(height(R), 1);
    pp = false(height(R), nt);  pz = false(height(R), nt);  pe = NaN(height(R), nt);   % propagator: pass, cause, e_r
    st = containers.Map();
    for i = 1:height(R)
        F = ND.F{i};  Fp = ND.Fpert{i};
        if isempty(F), continue; end
        if isempty(Fp), Fp = zeros(size(F, 1), 3); end
        key = sprintf('%s_%d', c(i), R.N(i));
        if ~isKey(st, key)
            if c(i) == "interpolating MCPI"
                mo = picard_methods("interpolating MCPI").mopts;  mo.M = R.N(i);
                st(key) = mgpi_setup(R.N(i) + 1, mo.alpha, mo);
            else
                st(key) = mgpi_setup(R.N(i), 0.5 * (c(i) == "MGPI0.5"));
            end
        end
        A_ = st(key).A;
        mgr = vecnorm(A_ * (F(:, 4:6) - Fp), 2, 2);  mp = vecnorm(A_ * Fp, 2, 2);
        K = numel(mgr);  last = max(1, K - 2):K;
        Eg = sum(max(mgr(last) - 100 * eps * max(mgr), 0));  Ep = sum(max(mp(last) - 100 * eps * max(mp), 0));
        cp(i) = Ep > Eg;
        hist = ND.err_hist{i};  if iscell(hist), hist = hist{1}; end
        xe = R.x_end(i, :);  if ~all(isfinite(xe)), xe = ND.X{i}(end, :); end
        [pp(i, :), pz(i, :), pe(i, :)] = prop_est(A_ * F(:, 4:6), Eg, Ep, (R.te(i) - R.ts(i)) / 2, ...
            ND.X{i}(1, :), xe, hist, RT, ATr, ATv);
    end
    R.cause_pert = cp;  R.pass = pp;  R.pert = pz;  R.est = pe;
    S = E1.S;  S.cell = string(S.cell);
    R.cellS = c;
    kR = strcat(R.cellS, '_', string(R.delta), '_', string(R.N), '_', string(R.seg));
    kS = strcat(S.cell, '_', string(S.delta), '_', string(S.N), '_', string(S.seg));
    if numel(unique(kS)) ~= numel(kS), error('duplicate bound-check rows: %s', nm{k}); end
    [h, ii] = ismember(kR, kS);
    R.gap = NaN(height(R), 1);  R.gap(h) = S.gap_max(ii(h));
    W = R(c == MN(1), {'arc_id', 'regime', 'delta', 'N', 'seg', 'ts', 'te'});
    W = sortrows(W, {'delta', 'N', 'seg'});
    e = NaN(height(W), 3);  cv = false(height(W), 3);  cz = false(height(W), 3);  g = NaN(height(W), 3);
    ps = false(height(W), 3 * nt);  pr = false(height(W), 3 * nt);      % column m + 3 (it - 1)
    for m = 1:3
        X = sortrows(R(R.cellS == MN(m), :), {'delta', 'N', 'seg'});
        if height(X) ~= height(W) || any(X.seg ~= W.seg) || any(X.N ~= W.N) || any(X.delta ~= W.delta)
            error('method rows not aligned: %s %s', nm{k}, MN(m));
        end
        e(:, m) = X.e_end;  cv(:, m) = X.converged;  cz(:, m) = X.cause_pert;  g(:, m) = X.gap;
        ps(:, m + 3 * (0:nt - 1)) = X.pass;  pr(:, m + 3 * (0:nt - 1)) = X.pert;
    end
    lab = strings(height(W), 1);
    for i = 1:height(W)
        ks = any(sw > W.ts(i) & sw < W.te(i));  kk = any(ee > W.ts(i) & ee < W.te(i));
        if ks && kk, lab(i) = "both"; elseif ks, lab(i) = "kick"; elseif kk, lab(i) = "kink"; else, lab(i) = "smooth"; end
    end
    parts{k} = table(string(W.regime), W.delta, W.N, lab, e, cv, cz, g, ps, pr, ...
        'VariableNames', {'regime', 'delta', 'N', 'label', 'e', 'c', 'cause_pert', 'gap', 'pass', 'pert'});
    % bound-check rows (T3), with the arc's regime
    b2 = 2 * S.p.^2;  be = b2 .* S.eps_last_int;
    mg = S.cell == "MGPI0.5";  be(mg) = b2(mg) .* S.eps_last_int(mg).^2 ./ S.max_c(mg);
    bp = NaN(height(S), nt);  [hs, jj] = ismember(kS, kR);  bp(hs, :) = R.est(jj(hs), :);   % the propagator's e_r
    bparts{k} = table(repmat(string(L.rows.regime(1)), height(S), 1), S.cell, string(S.label), S.N, logical(S.conv), S.e_end, be, bp, ...
        'VariableNames', {'regime', 'method', 'label', 'N', 'conv', 'e_end', 'be', 'be_prop'});
end
Q = vertcat(parts{:});
Bt = vertcat(bparts{:});
end

function [pass, pert, est] = prop_est(c, Eg, Ep, p, x0, xe, hist, RT, ATr, ATv)
% The propagator's error test, cause and estimate for one stored segment (2026-12-27):
% march_arc criterion_local (lines 1288-1311) with g = feedback(contraction_rate) (1234,
% 935, 1394-1411), amgpi_local config (local tolerance, rho feedback on, defect off).
% c = A F (coefficients), Eg, Ep = floored last-3 sums of the gravity and a_pert parts.
% Per RelTol: pass = max(e_r / tol_r, e_v / tol_v) <= 1, pert = cause non-grav., est = e_r.
mt = vecnorm(c, 2, 2);  K = numel(mt);  last = max(1, K - 2):K;
flt = 100 * eps * max(mt);  Et = sum(max(mt(last) - flt, 0));
nt = numel(RT);  pass = false(1, nt);  pert = false(1, nt);  est = NaN(1, nt);
for it = 1:nt
    tr0 = ATr + RT(it) * norm(x0(1:3));  tv0 = ATv + RT(it) * norm(x0(4:6));
    h = hist(:);  h = h(h > 0.1 * min(tr0, tv0));  rho = NaN;           % contraction_rate
    if numel(h) >= 3, q = sqrt(h(3:end) ./ h(1:end - 2));  rho = median(q(max(1, end - 2):end)); end
    g = 1;  if isfinite(rho) && rho > 0, g = 1 / (1 - min(rho, 0.999)); end   % feedback
    sr = 2 * p^2 * g;  sv = 2 * p * g;
    tr = ATr + RT(it) * norm(xe(1:3));  tv = ATv + RT(it) * norm(xe(4:6));
    fr = sr * 3 * flt;  fv = sv * 3 * flt;
    if max(fr / tr, fv / tv) > 1, tr = max(tr, fr);  tv = max(tv, fv); end
    pass(it) = max(sr * Et / tr, sv * Et / tv) <= 1;
    pert(it) = max(sr * Ep / tr, sv * Ep / tv) > max(sr * Eg / tr, sv * Eg / tv);
    est(it) = sr * Et;
end
end

function f9(ctx)
for v = ""                      % one run: all three methods in one table
    src = fullfile(ctx.TB, "gap_cutoff_sensitivity_refv2_500" + v, 'gap_cutoff_by_N.csv');
    G = readtable(src, 'TextType', 'string');
    for c = unique(G.cell)'
        q = G(G.cell == c, :);
        Ns = unique(q.N)';
        cm = interp1([0 1], [0.75 0.85 1; ctx.C(3, :)], linspace(0, 1, numel(Ns)));
        yv = {'kick_detect', 'kink_as_jump'};  yl = {'% of jump segments called jumps', '% of derivative-discontinuity segments called jumps'};
        sfx = ["_jumps" "_derivdisc"];
        for p = 1:2
            f = fig(640, 420);  hold on;
            for j = 1:numel(Ns)
                r = q(q.N == Ns(j), :);
                plot(r.c, 100 * r.(yv{p}), '-', 'Color', cm(j, :), 'LineWidth', 1.2, 'DisplayName', sprintf('N = %d', Ns(j)));
            end
            xline(1, '--', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');  xline(0.5, ':', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');
            set(gca, 'XScale', 'log');  xlabel('cut-off c');  ylabel(yl{p});  style();
            legend('Location', 'eastoutside', 'Box', 'off', 'FontSize', 7);
            nmf = char("F9_gap_cutoff_" + replace(c, [" " "."], ["_" ""]) + sfx(p));
            save_fig(f, ctx, nmf, 'F9', src, "500 thrust arcs; " + c + "; " + yl{p});
        end
    end
end
end

%% ======================================================================= D2
function f10(ctx)
src = fullfile(ctx.TB, 'local_main', 'runs.csv');
R = readtable(src, 'TextType', 'string', 'Delimiter', ',');
R = R(~R.skipped & ~R.at_ref_end & isfinite(R.e_end), :);
R.group = R.family;
R.group(R.family == "natural" & ismember(R.regime, ["LEO" "MEO" "GEO"])) = "smooth natural";
R.group(R.family == "natural" & R.regime == "HEO") = "HEO";
R.group(R.family == "natural" & R.regime == "hard") = "hard";
R.group(R.family == "oneoff") = "burn";
grp = ["smooth natural" "HEO" "hard" "thrust" "burn"];
CTL = ["AlsMCPI_Nmin12" "AintMCPI_Nmin12" "AMGPI_Nmin12"];
BASE = ["lsMCPI" "intMCPI" "MGPI"];
rows = {};
for d = [8 16]
    for ig = 1:5
        f = fig(640, 560);  hold on;
        q = R(R.group == grp(ig) & R.delta == d, :);
        for m = 1:3
            x = q(q.method == CTL(m), :);
            [g, k] = findgroups(x.RelTol);
            if isempty(k), continue; end
            cpo = splitapply(@median, x.fevals_per_orbit, g);  e = splitapply(@median, x.e_end, g);  n = splitapply(@numel, x.e_end, g);
            plot(cpo, e, '-o', 'Color', ctx.C(m, :), 'LineWidth', 1.8, 'MarkerFaceColor', ctx.C(m, :), 'MarkerSize', 5, ...
                'DisplayName', ctx.ML(m) + " with controller");
            for i = 1:numel(k), rows(end + 1, :) = {d, grp(ig), ctx.ML(m) + " with controller", NaN, k(i), n(i), cpo(i), e(i)}; end %#ok<AGROW>
            for rt = [1e-9 1e-12]
                y = q(startsWith(q.method, BASE(m) + "_fixed") & q.RelTol == rt, :);
                [g2, k2] = findgroups(y.method);
                if isempty(k2), continue; end
                c2 = splitapply(@median, y.fevals_per_orbit, g2);  e2 = splitapply(@median, y.e_end, g2);  n2 = splitapply(@numel, y.e_end, g2);
                Nf = double(extractAfter(k2, "_fixed"));
                mk = 's';  if rt == 1e-9, mk = '^'; end
                plot(c2, e2, mk, 'Color', ctx.C(m, :), 'MarkerSize', 6, 'LineWidth', 1, 'MarkerFaceColor', 'w', ...
                    'DisplayName', sprintf('%s, fixed N, RelTol %.0e', ctx.ML(m), rt));
                for i = 1:numel(k2), rows(end + 1, :) = {d, grp(ig), ctx.ML(m) + " fixed N", Nf(i), rt, n2(i), c2(i), e2(i)}; end %#ok<AGROW>
            end
        end
        set(gca, 'XScale', 'log', 'YScale', 'log');
        xlabel('force evaluations per orbit');  ylabel('arc-end error, median (km)');
        style();  nice_logx(gca);
        legend('Location', 'southoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', 7);
        save_fig(f, ctx, char(sprintf("F10_error_vs_cost_delta%d_", d) + replace(grp(ig), " ", "_")), 'F10', src, ...
            sprintf("delta %d, %s; runs at the reference left out (at_ref_end); controller: median per RelTol 1e-8..1e-12; fixed N 12-48: median per N at RelTol 1e-9 (triangles) and 1e-12 (squares)", d, grp(ig)));
    end
end
D = cell2table(rows, 'VariableNames', {'delta', 'group', 'series', 'N', 'RelTol', 'runs', 'median_fevals_per_orbit', 'median_e_end_km'});
put_table(D, 'F10_error_vs_cost_points', 'F10', src, "the points of the F10 figures", ctx);
end

function t4(ctx)
d0 = fullfile(ctx.TB, 'weekend_1218_results_v2');
A = readtable(fullfile(d0, 'main_adaptive_by_group.csv'), 'TextType', 'string');
E = readtable(fullfile(d0, 'main_adaptive_vs_fixed_equal_error.csv'), 'TextType', 'string');
Fx = readtable(fullfile(d0, 'main_fixed_by_group.csv'), 'TextType', 'string');
grp = ["natural LEO" "natural MEO" "natural GEO" "natural HEO" "natural hard" "thrust" "oneoff"];
gl = ["natural LEO" "natural MEO" "natural GEO" "natural HEO" "natural hard" "thrust" "burn"];
CTL = ["AlsMCPI_Nmin12" "AintMCPI_Nmin12" "AMGPI_Nmin12"];
bl = struct('MGPI', "MGPI", 'lsMCPI', "l.s. MCPI", 'intMCPI', "interp. MCPI");
ra = {};  rb = {};  rc = {};
for rt = [1e-9 1e-12]
    for ig = 1:numel(grp)
        a = A(A.group == grp(ig) & A.RelTol == rt, :);
        v = NaN(1, 3);  c = NaN(1, 3);  pr = NaN(1, 3);
        for m = 1:3, x = a(a.method == CTL(m), :); v(m) = x.med_e; c(m) = x.med_cpo; pr(m) = x.pct_at_ref; end
        e = E(E.group == grp(ig) & E.RelTol == rt, :);
        mt = e(isfinite(e.N_match), :);
        if ~isempty(mt)
            [~, i] = min(mt.cpo_match);  bf = sprintf('%s N %d (match)', bl.(char(mt.fixed(i))), mt.N_match(i));  be = mt.e_match(i);  bc = mt.cpo_match(i);
        else
            f = Fx(Fx.group == grp(ig) & Fx.RelTol == rt, :);
            [~, i] = min(f.med_e);  bf = sprintf('%s N %d (best, no match)', bl.(char(f.base(i))), f.N(i));  be = f.med_e(i);  bc = f.med_cpo(i);
            if abs(be - min(e.best_fixed_e)) > 1e-12 * be, fprintf('T4 note: %s %g best fixed differs from best_fixed_e\n', grp(ig), rt); end
        end
        ra(end + 1, :) = {gl(ig), rt, v(1), v(2), v(3), string(bf), be}; %#ok<AGROW>
        rb(end + 1, :) = {gl(ig), rt, c(1), c(2), c(3), string(bf), bc}; %#ok<AGROW>
        if rt == 1e-12, rc(end + 1, :) = {gl(ig), pr(1), pr(2), pr(3)}; end %#ok<AGROW>
    end
end
src = "weekend_1218_results_v2/main_adaptive_by_group.csv, main_adaptive_vs_fixed_equal_error.csv, main_fixed_by_group.csv";
TA = cell2table(ra, 'VariableNames', {'group', 'RelTol', 'ls_ctl', 'interp_ctl', 'MGPI_ctl', 'best_fixed', 'best_fixed_value'});
put_table(TA, 'T4a_median_error', 'T4a', src, "median arc-end error (km) of runs not at the reference; best fixed N = cheapest fixed N matching MGPI-with-controller's median error, else the lowest fixed-N median error", ctx, ...
    {'group', 'RelTol', 'l.s. MCPI', 'interp. MCPI', 'MGPI', 'best fixed N', 'its error (km)'});
TB_ = cell2table(rb, 'VariableNames', {'group', 'RelTol', 'ls_ctl', 'interp_ctl', 'MGPI_ctl', 'best_fixed', 'best_fixed_value'});
put_table(TB_, 'T4b_median_cost', 'T4b', src, "median force evaluations per orbit; best fixed N as T4a", ctx, ...
    {'group', 'RelTol', 'l.s. MCPI', 'interp. MCPI', 'MGPI', 'best fixed N', 'its cost'});
TC = cell2table(rc, 'VariableNames', {'group', 'ls_ctl', 'interp_ctl', 'MGPI_ctl'});
put_table(TC, 'T4c_at_reference', 'T4c', src, "% of runs at the reference (e_end <= 10 x the arc's reference uncertainty), RelTol 1e-12", ctx, ...
    {'group', 'l.s. MCPI (%)', 'interp. MCPI (%)', 'MGPI (%)'});
fprintf('T4c, RelTol 1e-9 range of pct_at_ref: %g to %g\n', min(A.pct_at_ref(A.RelTol == 1e-9)), max(A.pct_at_ref(A.RelTol == 1e-9)));
end

function t5(ctx)
src = fullfile(ctx.TB, 'weekend_1218_results_v2', 'ablation_vs_full.csv');
A = readtable(src, 'TextType', 'string');
V = ["_noS" "_noK" "_fixed16" "_B1" "_B2" "_B3" "_B4" "_noL" "_noC" "_Nmin8" "_halve" "_noR"];
VN = ["no sectioning" "no gap test" "plain MGPI, N 16" "plain MGPI, N 24" "+ halving" "+ node-count control" ...
      "+ gap test, bridges and cuts" "never lower N" "no cause test" "node ladder 8/16/32" "halve instead of cutting" "halve instead of raising N"];
cols = {'natural', 1e-9; 'natural', 1e-12; 'thrust', 1e-9; 'thrust', 1e-12};
meas = {'err_ratio', 'T5a_error_ratio', 'median error ratio (variant / full)'; ...
        'pct_err_2x_worse', 'T5b_pct_2x_worse', '% of runs with more than 2x the error of the full propagator'; ...
        'cost_ratio', 'T5c_cost_ratio', 'median cost ratio (variant / full)'};
for q = 1:3
    rows = {};
    for i = 1:numel(V)
        v = NaN(1, 4);
        for j = 1:4
            x = A(A.variant == V(i) & A.family == cols{j, 1} & A.RelTol == cols{j, 2}, :);
            if height(x) == 1, v(j) = x.(meas{q, 1}); end
        end
        rows(end + 1, :) = {VN(i), V(i), v(1), v(2), v(3), v(4)}; %#ok<AGROW>
    end
    T = cell2table(rows, 'VariableNames', {'variant', 'code', 'natural_1e9', 'natural_1e12', 'thrust_1e9', 'thrust_1e12'});
    put_table(T, meas{q, 2}, meas{q, 2}(1:3), src, string(meas{q, 3}) + "; paired on arc, delta and RelTol, 200 runs per cell", ctx, ...
        {'variant', 'code', 'natural 1e-9', 'natural 1e-12', 'thrust 1e-9', 'thrust 1e-12'});
    if q == 1, Terr = T; elseif q == 3, Tcost = T; end
end
other = setdiff(unique(A.variant), V);
fprintf('T5: variants not in the rows: %s\n', strjoin(other', ' '));
% T5d per-regime detail
s2 = fullfile(ctx.TB, 'ablation_cut_vs_full', 'abl_cut_summary.csv');
S = readtable(s2, 'TextType', 'string');
S = S(ismember(S.regime, ["HEO" "hard"]), {'variant', 'family', 'regime', 'RelTol', 'delta', 'n', 'err_med', 'err_q75', 'err_p90', 'err_max', ...
    'cost_med', 'pct_err_gt2x', 'pct_err_lt_half', 'pct_identical'});
S.variant = replace(S.variant, ["_halve" "_noR"], ["halve instead of cutting" "halve instead of raising N"]);
put_table(S, 'T5d_halve_noR_HEO_hard', 'T5d', s2, "paired with the full propagator on arc, delta and RelTol; 20 runs per cell", ctx);
% F11
cl = [0.62 0.78 0.95; ctx.C(3, :); 0.99 0.75 0.6; ctx.C(1, :)];
lbl = ["natural 1e-9" "natural 1e-12" "thrust 1e-9" "thrust 1e-12"];
nm11 = ["F11a_ablation_error_ratio" "F11b_ablation_cost_ratio"];
for p = 1:2
    f = fig(640, 520);  hold on;
    T = Terr;  if p == 2, T = Tcost; end
    n = height(T);  y = n:-1:1;  off = [-0.3 -0.1 0.1 0.3];
    for j = 1:4
        x = T{:, 2 + j};
        for i = 1:n
            plot([1 x(i)], [y(i) y(i)] + off(j), '-', 'Color', cl(j, :), 'LineWidth', 4, 'HandleVisibility', 'off');
        end
        plot(NaN, NaN, '-', 'Color', cl(j, :), 'LineWidth', 4, 'DisplayName', lbl(j));
    end
    xline(1, '-', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    set(gca, 'YTick', 1:n, 'YTickLabel', flip(cellstr(T.variant)), 'YLim', [0.4 n + 0.6]);
    if p == 1, set(gca, 'XScale', 'log'); xlabel('median error ratio (variant / full)');
    else, xlabel('median cost ratio (variant / full)'); end
    legend('Location', 'southoutside', 'NumColumns', 2, 'Box', 'off');  style();
    save_fig(f, ctx, char(nm11(p)), 'F11', src, "bars from 1 to the median ratio; MGPI (AMGPI) only, as run");
end
end

function t6(ctx)
src = fullfile(ctx.TB, 'burn_catch_thresholds', 'burn_catch_thresholds.csv');
B = readtable(src, 'TextType', 'string');
B = B(B.delta == 8, :);
nu = splitapply(@(x) numel(unique(string(x))), B.L_ge9, findgroups(B(:, {'regime', 'kind', 'method'})));
fprintf('T6: RelTols %s; threshold constant across RelTol in every cell: %d\n', strjoin(string(unique(B.RelTol))', ' '), all(nu == 1));
B = B(B.RelTol == 1e-12, :);
meth = ["adaptive l.s. MCPI" "adaptive interp. MCPI" "AMGPI"];
rows = {};
for r = ["LEO" "MEO" "GEO" "HEO" "hard"]
    v = NaN(1, 6);
    for k = 1:2
        kd = ["len" "gap"];
        for m = 1:3
            x = B(B.regime == r & B.kind == kd(k) & B.method == meth(m), :);
            v(3 * (k - 1) + m) = x.L_ge9;
        end
    end
    rows(end + 1, :) = {r, v(1), v(2), v(3), v(4), v(5), v(6)}; %#ok<AGROW>
end
T = cell2table(rows, 'VariableNames', {'regime', 'burn_ls', 'burn_interp', 'burn_MGPI', 'pause_ls', 'pause_interp', 'pause_MGPI'});
put_table(T, 'T6_burn_thresholds', 'T6', src, "delta 8; shortest length (s) caught in at least 9 of 10 start times; caught = both switches inside bridge-flagged segments (+/- 1 s); NaN = never; the same at every RelTol", ctx, ...
    {'regime', 'burn, l.s.', 'burn, interp.', 'burn, MGPI', 'pause, l.s.', 'pause, interp.', 'pause, MGPI'});
end

%% ======================================================================= helpers
function f12(ctx)
% F12 (2026-12-27, user): long14 position error at the orbit ends against time, the three
% controllers at RelTol 1e-12, delta 8. Main: per day d (orbit ends with t in (d-1, d]
% days), median over all orbit ends of all runs; x = median t of those orbit ends (days).
% Gray: median reference uncertainty d_r (|ref T/4608 - ref T/9216|) over the same
% (arc, orbit end) pairs, and 10x it (the at-reference threshold). Standalone files per
% arc family; per regime as well if the regime medians on the last day differ by >= 100x.
% Two more CSVs for other binnings: per day, each run's last orbit end on or before day d
% (_lastorbit); per orbit index, median over runs (_perorbit).
src = fullfile(ctx.TB, 'local_long14', 'orbit_ends.csv');
O = readtable(src, 'TextType', 'string');
cm = ["AlsMCPI_Nmin12" "AintMCPI_Nmin12" "AMGPI_Nmin12"];        % order of ctx.ML / ctx.C
O = O(ismember(O.method, cm) & abs(O.RelTol - 1e-12) < 1e-18 & O.delta == 8, :);
O.day = ceil(O.t / 86400);
fprintf('F12: %d orbit-end rows; runs per method:', height(O));
for m = 1:3, fprintf(' %s %d', ctx.ML(m), numel(unique(O.arc_id(O.method == cm(m))))); end
fprintf('; days %d to %d\n', min(O.day), max(O.day));
fam = ["natural" "thrust"];  regs = ["all" ctx.REG];
rows = {};
for f = fam
    for r = regs
        x = O.family == f;  if r ~= "all", x = x & O.regime == r; end
        U = unique(O(x, {'arc_id', 'orbit_end', 'day', 'd_r'}), 'rows');
        for d = unique(O.day(x))'
            u = U.d_r(U.day == d);
            for m = 1:3
                y = x & O.method == cm(m) & O.day == d;
                rows(end + 1, :) = {f, r, d, ctx.ML(m), nnz(y), numel(unique(O.arc_id(y))), median(O.t(y)) / 86400, ...
                    median(O.e_r(y)), median(u), max(u)}; %#ok<AGROW>
            end
        end
    end
end
T = cell2table(rows, 'VariableNames', {'family', 'regime', 'day', 'method', 'orbit_ends', 'runs', 'median_t_days', ...
    'median_e_r_km', 'median_ref_unc_km', 'max_ref_unc_km'});
put_table(T, 'F12_long14_error_vs_time', 'F12', src, ...
    "long14, controllers at RelTol 1e-12, delta 8; day d = orbit ends with t in (d-1, d] days; median position error over all orbit ends of all runs in the day; reference uncertainty |ref T/4608 - ref T/9216| over the same (arc, orbit end) pairs", ctx, ...
    {'arcs', 'regime', 'day', 'method', 'orbit ends', 'runs', 'median t (days)', 'median error (km)', 'median ref. unc. (km)', 'largest ref. unc. (km)'}, ...
    'Median position error at the orbit ends against time, 14-day arcs, RelTol $10^{-12}$, $\\delta = 8$.');
% other binnings (CSV only)
rowsA = {};  rowsC = {};
for f = fam
    for r = regs
        x = O.family == f;  if r ~= "all", x = x & O.regime == r; end
        for m = 1:3
            X = O(x & O.method == cm(m), :);
            [g, ~] = findgroups(X.arc_id);
            for d = 1:max(X.day)
                v = NaN(max(g), 1);
                for k = 1:max(g)
                    j = find(g == k & X.t <= d * 86400, 1, 'last');
                    if ~isempty(j), v(k) = X.e_r(j); end
                end
                rowsA(end + 1, :) = {f, r, d, ctx.ML(m), nnz(~isnan(v)), median(v, 'omitnan')}; %#ok<AGROW>
            end
            for o = unique(X.orbit_end)'
                y = X.orbit_end == o;
                rowsC(end + 1, :) = {f, r, o, ctx.ML(m), nnz(y), median(X.t(y)) / 86400, median(X.e_r(y)), median(X.d_r(y))}; %#ok<AGROW>
            end
        end
    end
end
writetable(cell2table(rowsA, 'VariableNames', {'family', 'regime', 'day', 'method', 'runs', 'median_e_r_km'}), ...
    fullfile(ctx.td, 'F12_long14_error_vs_time_lastorbit.csv'));
writetable(cell2table(rowsC, 'VariableNames', {'family', 'regime', 'orbit_end', 'method', 'runs', 'median_t_days', 'median_e_r_km', 'median_ref_unc_km'}), ...
    fullfile(ctx.td, 'F12_long14_error_vs_time_perorbit.csv'));
global PAPER_MANIFEST %#ok<GVMIS>
PAPER_MANIFEST(end + 1, :) = {'tables/F12_long14_error_vs_time_lastorbit.csv', 'F12', char(src), 'as F12, per day d: each run''s last orbit end with t <= d days; median over runs'};
PAPER_MANIFEST(end + 1, :) = {'tables/F12_long14_error_vs_time_perorbit.csv', 'F12', char(src), 'as F12, per orbit index: median over runs (median t in days)'};
% figures
for f = fam
    q = T(T.family == f & T.regime ~= "all" & T.day == max(T.day(T.family == f)), :);
    rm = splitapply(@median, q.median_e_r_km, findgroups(q.regime));
    spread = max(rm) / min(rm);
    fprintf('F12 %s: regime medians on the last day differ by %.3g x\n', f, spread);
    rr = "all";  if spread >= 100, rr = regs; end
    for r = rr
        q = T(T.family == f & T.regime == r, :);
        if isempty(q), continue; end
        h = fig(560, 420);  hold on;
        a = q(q.method == ctx.ML(1), :);
        hl = gobjects(5, 1);
        hl(4) = plot(a.median_t_days, a.median_ref_unc_km, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2, 'DisplayName', 'reference uncertainty (median)');
        hl(5) = plot(a.median_t_days, 10 * a.median_ref_unc_km, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2, 'DisplayName', '10 \times reference uncertainty');
        for m = 1:3
            b = q(q.method == ctx.ML(m), :);
            hl(m) = plot(b.median_t_days, b.median_e_r_km, '-o', 'Color', ctx.C(m, :), 'MarkerFaceColor', ctx.C(m, :), ...
                'MarkerSize', 4, 'LineWidth', 1.5, 'DisplayName', ctx.ML(m));
        end
        set(gca, 'XScale', 'linear', 'YScale', 'log', 'XLim', [0 14], 'XTick', 0:2:14);
        xlabel('time along the arc (days)');  ylabel('median position error at orbit ends (km)');
        legend(hl, 'Location', 'northoutside', 'Orientation', 'horizontal', 'NumColumns', 3, 'Box', 'off', 'FontSize', 8);
        style();
        nm = "F12_long14_error_vs_time_" + f;  if r ~= "all", nm = nm + "_" + r; end
        save_fig(h, ctx, char(nm), 'F12', src, "as the F12 table, " + f + " arcs, regime " + r);
    end
end
end

function step(label, fn)
global PAPER_FAIL PAPER_ONLY %#ok<GVMIS>
if ~isempty(PAPER_ONLY) && ~any(startsWith(string(label), PAPER_ONLY)), return; end
fprintf('\n%s  ######## %s\n', char(datetime('now', 'Format', 'HH:mm:ss')), label);
t = tic;
try
    fn();
    fprintf('done: %s (%.0f s)\n', label, toc(t));
catch err
    PAPER_FAIL(end + 1) = string(label);
    fprintf(2, 'FAILED: %s (%.0f s)\n%s\n', label, toc(t), getReport(err, 'extended', 'hyperlinks', 'off'));
end
end

function T = add_unit(T)
for k = ["k0" "w0" "b"], T.(k)(isnan(T.(k))) = -1; end
T.unit = strcat(T.problem, '_', string(T.a), '_', string(T.t0), '_', string(T.k0), '_', string(T.w0), '_', string(T.b), '_', string(T.N));
end

function W = wide(T, MN, ecol)
% one row per unit, columns e(:, m) and c(:, m) in the order of MN; units with all methods
U = unique(T.unit);
e = NaN(numel(U), numel(MN));  c = false(numel(U), numel(MN));
for m = 1:numel(MN)
    X = T(T.cell == MN(m), :);
    [h, i] = ismember(U, X.unit);
    e(h, m) = X.(ecol)(i(h));  c(h, m) = X.converged(i(h));
end
W = table(U, e, c, 'VariableNames', {'unit', 'e', 'c'});
end

function bars(Y, xl, C, names, yl)
b = bar(Y, 'grouped', 'BarWidth', 0.8, 'EdgeColor', 'w', 'LineWidth', 1);
for m = 1:3, b(m).FaceColor = C(m, :); b(m).DisplayName = names(m); end
set(gca, 'YScale', 'log', 'XTick', 1:numel(xl), 'XTickLabel', cellstr(xl));
ylabel(yl);  legend('Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');  style();
end

function nice_logx(ax)
% readable ticks on a log x axis: 1, 2, 3, 5 x 10^k inside the limits; a narrow range is widened
lim = xlim(ax);
if lim(2) / lim(1) < 2.5, c = sqrt(lim(1) * lim(2)); lim = c * [1 / 1.6, 1.6]; xlim(ax, lim); end
cand = [1; 2; 3; 5] * 10.^(1:6);  cand = sort(cand(:));
t = cand(cand >= lim(1) & cand <= lim(2));
if numel(t) > 6, t = t(ismember(round(t ./ 10.^floor(log10(t))), [1 3])); end
if numel(t) >= 2, set(ax, 'XTick', t, 'XTickLabel', arrayfun(@(x) sprintf('%g', x), t, 'UniformOutput', false), 'XMinorTick', 'off'); end
end

function f = fig(w, h)
f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 w h]);
end

function style()
ax = gca;
set(ax, 'FontSize', 9, 'Box', 'off', 'TickDir', 'out', 'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3]);
grid(ax, 'on');  ax.GridColor = [0.85 0.85 0.85];  ax.GridAlpha = 1;  ax.MinorGridAlpha = 0;
end

function save_fig(f, ctx, name, item, src, rule)
global PAPER_MANIFEST %#ok<GVMIS>
p = fullfile(ctx.fd, name);
exportgraphics(f, [p '.png'], 'Resolution', 200);
try
    matlab2tikz([p '.tikz'], 'figurehandle', f, 'showInfo', false, 'checkForUpdates', false);
    tk = "png, tikz";
catch err
    tk = "png only (matlab2tikz failed: " + string(err.message) + ")";
    fprintf(2, 'matlab2tikz failed for %s: %s\n', name, err.message);
end
close(f);
PAPER_MANIFEST(end + 1, :) = {['figures/' name '.{png,tikz}'], char(item), char(string(src)), char(string(rule) + " [" + tk + "]")};
end

function put_table(T, name, item, src, rule, ctx, heads, caption)
% caption (optional, 2026-12-27): the table's caption as is (fprintf-escaped); default:
% the rule, escaped. The rule always goes to the manifest.
global PAPER_MANIFEST %#ok<GVMIS>
writetable(T, fullfile(ctx.td, [name '.csv']));
S = T;
vn = S.Properties.VariableNames;
for j = 1:numel(vn)
    x = S.(vn{j});
    if isnumeric(x) || islogical(x)
        S.(vn{j}) = arrayfun(@fmt, double(x));
    else
        S.(vn{j}) = string(x);
    end
end
hd = S.Properties.VariableNames;
if nargin >= 7 && ~isempty(heads), hd = heads; end
C = cellfun(@char, table2cell(S), 'UniformOutput', false);
L = cell2table(C, 'VariableNames', matlab.lang.makeUniqueStrings(cellstr(hd)));
cap = replace(char(string(rule)), {'\', '%', '&', '_', '#'}, {'/', '\\%%', '\\&', '\\_', 'no.'});
if nargin >= 8 && ~isempty(caption), cap = char(caption); end
tex = table2latex(L, name, cap);   % also prints the table to the log
fid = fopen(fullfile(ctx.td, [name '.tex']), 'w');  fprintf(fid, tex);  fclose(fid);
PAPER_MANIFEST(end + 1, :) = {['tables/' name '.{csv,tex}'], char(item), char(string(src)), char(string(rule))};
end

function s = fmt(x)
if isnan(x), s = "--"; return; end
if x == round(x) && abs(x) < 1e7, s = string(sprintf('%d', x)); return; end
a = abs(x);
if a >= 0.01 && a < 1e4, s = string(sprintf('%.3g', x)); else, s = string(sprintf('%.2e', x)); end
end

function c = hex(s)
c = sscanf(s(2:end), '%2x%2x%2x', [1 3]) / 255;
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
