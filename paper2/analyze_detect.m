function out = analyze_detect(run_dir, fpr, floor_km, out_name, out_dir)
%ANALYZE_DETECT  Detector ablation on saved node data (plan v3, section 4, "Detector
% tests"; gate G2). Natural events in the thrust run: thrust switches (kicks) and
% drag band-edge crossings (kinks), at their logged times. No new integration.
%
%   out = analyze_detect('thrust')          false-positive rate for the rate tables 0.01
%   out = analyze_detect(run_dir, fpr)
%
% Per segment row (arc, delta, segment, cell, N): label "kick" (a switch inside the
% segment), "kink" (a band-edge crossing inside), "both", or "smooth" (neither).
% Scores, all from the saved node values (a_pert = Fpert, the total force F):
%   tail_pert   coefficient tail of a_pert (coeff_tail: orthonormal scaling)
%   palg_pert   minus the decay exponent of a_pert (higher = slower decay)
%   nslope      N-slope: log residual of least-squares fits of a_pert at the nodes
%               (Chebyshev, degrees K/2, 3K/4, K-1) against log degree (near 0 for a
%               jump, about -1 for a kink, steep for smooth)
%   pa2, pa3    polynomial annihilation: largest m-th divided difference of a_pert
%               over consecutive nodes (m = 2, 3), relative to max |a_pert| (scaled
%               by the local node spacing so it is resolution-independent)
%   deriv       derivative detector: annihilation (m = 2) of the first differences
%   tail_total  baseline: coefficient tail of the total acceleration
%   tail_B      baseline: coefficient tail of the integrated state coefficients B
% Metrics, per cell and N: AUC for kick vs smooth and kink vs smooth (perfcurve);
% at the threshold giving false-positive rate fpr on smooth segments, the detection
% rate by event position (theta = arccos(tau) bins) and by relative event size; and
% the AUC of each score for predicting a large error (e_end > 10x the floor).
% Writes tables/detect/<run_dir>_{auc,by_position,by_size,large_error}.csv.
% floor_km, out_name, out_dir (optional, 2026-12-24): the floor (default 3e-8 km; large
% error = e_end > 10 floor_km), the file-name prefix (default run_dir) and the folder
% (default tables/detect). Only the large-error table depends on the floor.
if nargin < 1 || isempty(run_dir), run_dir = 'thrust'; end
if nargin < 2 || isempty(fpr),     fpr = 0.01;          end
if nargin < 3 || isempty(floor_km), floor_km = 3e-8;   end
if nargin < 4 || isempty(out_name), out_name = run_dir; end
root = paper2_paths();
dd = fullfile(root, 'paper2', 'results', run_dir);
td = fullfile(root, 'paper2', 'results', 'tables', 'detect');
if nargin >= 5 && ~isempty(out_dir), td = out_dir; end
if isfile(fullfile(td, [out_name '_auc.csv'])) || isfile(fullfile(td, [out_name '_large_error.csv']))   % 2026-12-23
    error('analyze_detect:exists', '%s_*.csv exist in %s; not overwritten', out_name, td);
end
files = dir(fullfile(dd, 'arc_*.mat'));
parts = cell(numel(files), 1);
parfor k = 1:numel(files)
    parts{k} = score_arc(fullfile(dd, files(k).name));
end
S = vertcat(parts{:});
fprintf('%s: %d segment rows; labels: smooth %d, kick %d, kink %d, both %d\n', run_dir, height(S), ...
    sum(S.label == "smooth"), sum(S.label == "kick"), sum(S.label == "kink"), sum(S.label == "both"));
if ~isfolder(td), mkdir(td); end
scores = ["tail_pert" "palg_pert" "nslope" "pa2" "pa3" "deriv" "tail_total" "tail_B"];
A = table();  P = table();  Z = table();  E = table();
[g, G] = findgroups(S(:, {'cell', 'N'}));
for i = 1:height(G)
    Si = S(g == i, :);
    sm = Si.label == "smooth";
    for sc = scores
        x = Si.(sc);
        for ev = ["kick" "kink"]
            m = Si.label == ev;
            if nnz(m) < 5 || nnz(sm) < 5, continue; end
            [~, ~, ~, auc] = perfcurve([false(nnz(sm), 1); true(nnz(m), 1)], [x(sm); x(m)], true);
            thr = quantile(x(sm), 1 - fpr);
            A = [A; table(G.cell(i), G.N(i), sc, ev, nnz(m), nnz(sm), auc, thr, mean(x(m) > thr), ...
                'VariableNames', {'cell', 'N', 'score', 'event', 'n_event', 'n_smooth', 'AUC', 'threshold', 'detect_rate'})]; %#ok<AGROW>
            th = acos(max(-1, min(1, Si.tau_ev(m))));  bins = discretize(th, linspace(0, pi, 7));
            for b = 1:6
                mb = bins == b;
                if any(mb)
                    P = [P; table(G.cell(i), G.N(i), sc, ev, b, nnz(mb), mean(x(find(m)) > thr & mb) / mean(mb), ... %#ok<AGROW>
                        'VariableNames', {'cell', 'N', 'score', 'event', 'theta_bin', 'n', 'detect_rate'})];
                end
            end
            lr = log10(Si.rel_size(m));  sb = discretize(lr, -9:1:0);
            for b = unique(sb(~isnan(sb)))'
                mb = sb == b;
                xm = x(m);
                Z = [Z; table(G.cell(i), G.N(i), sc, ev, b - 10, nnz(mb), mean(xm(mb) > thr), ... %#ok<AGROW>
                    'VariableNames', {'cell', 'N', 'score', 'event', 'log10_rel_size', 'n', 'detect_rate'})];
            end
        end
        big = Si.e_end > 10 * floor_km;
        if any(big) && any(~big)
            [~, ~, ~, auc] = perfcurve(big, x, true);
            E = [E; table(G.cell(i), G.N(i), sc, nnz(big), auc, 'VariableNames', {'cell', 'N', 'score', 'n_large', 'AUC'})]; %#ok<AGROW>
        end
    end
end
writetable(A, fullfile(td, [out_name '_auc.csv']));
writetable(P, fullfile(td, [out_name '_by_position.csv']));
writetable(Z, fullfile(td, [out_name '_by_size.csv']));
writetable(E, fullfile(td, [out_name '_large_error.csv']));
fprintf('\nAUC (median over cells and N), kick vs smooth / kink vs smooth:\n');
for sc = scores
    fprintf('  %-11s %.3f / %.3f\n', sc, median(A.AUC(A.score == sc & A.event == "kick")), median(A.AUC(A.score == sc & A.event == "kink")));
end
out = struct('scores', S, 'auc', A, 'by_position', P, 'by_size', Z, 'large_error', E);
end

% -------------------------------------------------------------------------
function T = score_arc(file)
L = load(file, 'nodes', 'rows', 'switches', 'edge_events');
nd = L.nodes;  R = L.rows;
n = height(nd);
sw = L.switches(:);  ee = [];  ea = [];
if isfield(L, 'edge_events') && ~isempty(L.edge_events), ee = L.edge_events.t(:);  ea = L.edge_events.adrag(:); end
lab = strings(n, 1);  tau_ev = NaN(n, 1);  rel = NaN(n, 1);
sc = NaN(n, 8);
setups = containers.Map();
for i = 1:n
    ts = R.ts(i);  te = R.te(i);
    ks = sw > ts & sw < te;  kk = ee > ts & ee < te;
    if any(ks) && any(kk), lab(i) = "both"; elseif any(ks), lab(i) = "kick"; elseif any(kk), lab(i) = "kink"; else, lab(i) = "smooth"; end
    F = nd.F{i};  Fp = nd.Fpert{i};
    if isempty(Fp) || isempty(F), continue; end
    atot = max(vecnorm(F(:, 4:6), 2, 2));
    if any(ks), tau_ev(i) = 2 * (sw(find(ks, 1)) - ts) / (te - ts) - 1;  rel(i) = 1e-7 / atot;
    elseif any(kk), j = find(kk, 1);  tau_ev(i) = 2 * (ee(j) - ts) / (te - ts) - 1;  rel(i) = ea(j) / atot; end
    key = sprintf('%s_%d', R.cell(i), nd.N(i));
    if ~isKey(setups, key)
        a = 0;  if contains(R.cell(i), "MGPI"), a = 0.5; end
        if R.cell(i) == "interpolating MCPI"    % square fit, N coefficients on N nodes,
            mo = picard_methods("interpolating MCPI").mopts;  mo.M = nd.N(i);   % as cell_opts (2026-12-23)
            setups(key) = mgpi_setup(nd.N(i) + 1, mo.alpha, mo);
        else
            setups(key) = mgpi_setup(nd.N(i), a);
        end
    end
    s = setups(key);
    sc(i, :) = scores_one(F, Fp, s);
end
T = table(R.arc_id, R.cell, R.delta, R.seg, R.N, R.e_end, lab, tau_ev, rel, ...
    'VariableNames', {'arc_id', 'cell', 'delta', 'seg', 'N', 'e_end', 'label', 'tau_ev', 'rel_size'});
names = {'tail_pert', 'palg_pert', 'nslope', 'pa2', 'pa3', 'deriv', 'tail_total', 'tail_B'};
for j = 1:8, T.(names{j}) = sc(:, j); end
end

function v = scores_one(F, Fp, s)
v = NaN(1, 8);
d = coeff_tail(Fp, s);
v(1) = log10(max(d.tail, 1e-17));  v(2) = -d.p_alg;
t = s.tau(:);  M = numel(t);  K = M - 1;
deg = unique(max(1, round([K / 2, 3 * K / 4, K - 1])));
res = zeros(size(deg));
for j = 1:numel(deg)
    V = cos((0:deg(j))' * acos(t'))';
    res(j) = max(vecnorm(Fp - V * (V \ Fp), 2, 2)) / max(vecnorm(Fp, 2, 2) + realmin);
end
if numel(deg) >= 2, p = polyfit(log(deg), log(max(res, 1e-17)), 1); v(3) = p(1); end
sc = max(vecnorm(Fp, 2, 2)) + realmin;
h = mean(diff(t));
v(4) = log10(max(dd_max(t, Fp, 2) * h^2 / sc, 1e-17));
v(5) = log10(max(dd_max(t, Fp, 3) * h^3 / sc, 1e-17));
D1 = diff(Fp) ./ diff(t);  tm = (t(1:end-1) + t(2:end)) / 2;
v(6) = log10(max(dd_max(tm, D1, 2) * h^3 / sc, 1e-17));
v(7) = log10(max(coeff_tail(F(:, 4:6), s).tail, 1e-17));
B = s.P_fwd * s.A * F(:, 4:6);
mb = vecnorm(B, 2, 2);  mb = mb / max(mb);  v(8) = log10(max(mean(mb(end-2:end)), 1e-17));
end

function m = dd_max(t, Y, order)
% largest norm of the order-th divided difference over consecutive nodes
D = Y;  x = t(:);
for k = 1:order
    D = (D(2:end, :) - D(1:end-1, :)) ./ (x(1+k:end) - x(1:end-k));
end
m = max(vecnorm(D, 2, 2));
end
