function res = ablation_cut_vs_full()
%ABLATION_CUT_VS_FULL  The two cut variants of the ablation against the full method
% (table T5d and its source): _halve and _noR paired with _full on arc, family, delta,
% RelTol. Read-only on the local_ablation runs.
%
%   res = ablation_cut_vs_full()   -> paper2/results/tables/ablation_cut_vs_full/
%                                    abl_cut_summary.csv, abl_cut_worse2x.csv
%
% Reads tables/local_ablation/runs.csv (analyze_local) and the band-edge cuts of the full
% runs (kink_cuts of paper2/results/local_ablation/*.mat).
% abl_cut_summary.csv, per variant x family x regime x RelTol x delta: n; error ratio
% e_end / e_end(_full): median, q75, p90, max; cost ratio fevals / fevals(_full): the same;
% % of runs with the error ratio > 2 and < 1/2; % identical (error and cost, and error
% only); full runs with band-edge cuts.
% abl_cut_worse2x.csv: every run with an error ratio above 2.
% Refuses an existing output folder.

root = fullfile(paper2_paths(), 'paper2', 'results');
out = fullfile(root, 'tables', 'ablation_cut_vs_full');
if isfolder(out), error('ablation_cut_vs_full:exists', 'refusing to overwrite %s', out); end
R = readtable(fullfile(root, 'tables', 'local_ablation', 'runs.csv'), 'TextType', 'string', 'Delimiter', ',');
R = R(~R.skipped, :);
R.variant = regexprep(R.method, '^.*_', '_');
fprintf('runs %d; variants %s\n', height(R), strjoin(unique(R.variant)', ' '));
% band-edge cuts per run, from the run files' kink_cuts
fl = dir(fullfile(root, 'local_ablation', '*.mat'));
C = table();
for k = 1:numel(fl)
    L = load(fullfile(fl(k).folder, fl(k).name), 'kink_cuts', 'arc_info');
    K = L.kink_cuts;
    if isempty(K) || height(K) == 0, continue; end
    K.config = strtrim(string(K.config));
    [g, G] = findgroups(K(:, {'config', 'delta'}));
    G.n_cuts = splitapply(@numel, K.delta, g);
    G.arc_id = repmat(L.arc_info.id, height(G), 1);
    C = [C; G]; %#ok<AGROW>
end
K0 = {'arc_id', 'family_src', 'delta', 'RelTol'};
F = R(R.variant == "_full", [K0, {'family', 'regime', 'H_s_p90', 'config', 'e_end', 'fevals'}]);
F.Properties.VariableNames(end-2:end) = {'config_full', 'e_full', 'f_full'};
F.n_cuts_full = zeros(height(F), 1);
if ~isempty(C)
    [ok, loc] = ismember(table(F.arc_id, F.config_full, F.delta), table(C.arc_id, C.config, C.delta));
    F.n_cuts_full(ok) = C.n_cuts(loc(ok));
    fprintf('full runs with band-edge cuts: %d of %d\n', nnz(F.n_cuts_full > 0), height(F));
end
res = table();  big = table();
for v = ["_halve" "_noR"]
    V = R(R.variant == v, [K0, {'config', 'e_end', 'fevals'}]);
    J = innerjoin(V, F, 'Keys', K0);
    fprintf('%s: %d runs, %d paired\n', v, height(V), height(J));
    J.er = J.e_end ./ J.e_full;  J.cr = J.fevals ./ J.f_full;
    [g, G] = findgroups(J(:, {'family', 'regime', 'RelTol', 'delta'}));
    G = [table(repmat(v, height(G), 1), 'VariableNames', {'variant'}) G]; %#ok<AGROW>
    G.n = splitapply(@numel, J.er, g);
    q = @(x, p) quantile(x, p);
    G.err_med = splitapply(@median, J.er, g);  G.err_q75 = splitapply(@(x) q(x, 0.75), J.er, g);
    G.err_p90 = splitapply(@(x) q(x, 0.9), J.er, g);  G.err_max = splitapply(@max, J.er, g);
    G.cost_med = splitapply(@median, J.cr, g);  G.cost_q75 = splitapply(@(x) q(x, 0.75), J.cr, g);
    G.cost_p90 = splitapply(@(x) q(x, 0.9), J.cr, g);  G.cost_max = splitapply(@max, J.cr, g);
    G.pct_err_gt2x = splitapply(@(x) 100 * mean(x > 2), J.er, g);
    G.pct_err_lt_half = splitapply(@(x) 100 * mean(x < 0.5), J.er, g);
    G.pct_identical = splitapply(@(a, b, c, d) 100 * mean(a == b & c == d), J.e_end, J.e_full, J.fevals, J.f_full, g);
    G.pct_identical_err = splitapply(@(a, b) 100 * mean(a == b), J.e_end, J.e_full, g);
    G.n_full_with_cuts = splitapply(@(c) nnz(c > 0), J.n_cuts_full, g);
    res = [res; G]; %#ok<AGROW>
    b = J(J.er > 2, {'family', 'regime', 'RelTol', 'delta', 'arc_id', 'e_end', 'e_full', 'er', 'cr', 'n_cuts_full', 'H_s_p90'});
    b.variant = repmat(v, height(b), 1);
    big = [big; b]; %#ok<AGROW>
end
mkdir(out);
writetable(res, fullfile(out, 'abl_cut_summary.csv'));
writetable(big, fullfile(out, 'abl_cut_worse2x.csv'));
end
