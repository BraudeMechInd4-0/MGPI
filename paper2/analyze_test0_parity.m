function out = analyze_test0_parity(run_dir, F, cellA, cellB, tname)
%ANALYZE_TEST0_PARITY  Test 0 (rerun) parity split and HEO R by segment length
% (plan v3, section 4, Test 0; predictions recorded 2026-12-02 before the rerun).
%
%   out = analyze_test0_parity('test0v3')          floor 3e-8 km
%   out = analyze_test0_parity(run_dir, F)
%
% 1. Parity. Each even node count N is paired with N+1 (8-9, 12-13, 16-17, 24-25),
%    segment by segment (same arc, delta, segment), per arm. Prediction: MGPI
%    behaves the same at both parities (Lobatto IIIA at both), MCPI is worse at the
%    odd count (its endpoint is no longer the measure-1 rule), so R is larger at odd
%    counts and the difference comes from MCPI's errors.
%    Reported per arm: d = log10 e(N+1) - log10 e(N) (errors floored at F; pairs
%    with both errors below F dropped), its median, and the share of segments where
%    the extra node made the error larger (d > 0); and d(MCPI) - d(MGPI), the change
%    of log10 R from N to N+1. By N and by regime.
% 2. HEO, R by delta and H_s decade, split by whether the segment contains perigee.
%    Prediction: R near 1 on perigee segments at delta = 4 (a quarter orbit, close to
%    Atallah & Bani Younes's third of an orbit), rising at shorter segments.
%    Uncensored ratios (both errors >= F) and the counts of the censored groups.
% Writes tables/<run_dir>/<pair>/parity_by_N.csv, parity_by_regime.csv, heo_R_by_delta_Hs.csv.
% cellA, cellB: the two arms compared, R = e(cellA) / e(cellB) (default
% "least-squares MCPI" vs "MGPI0.5"; the old Test 0 folder uses "MCPI"). Column names
% say MCPI for cellA and MGPI for cellB. Tables go to a per-pair subfolder (pair_tag).
% tname (optional, 2026-12-24): tables folder name in place of run_dir (or an absolute
% path); with tname the output must not exist yet (floor 1e-8 re-analysis).

if nargin < 1 || isempty(run_dir), run_dir = 'test0v3'; end
if nargin < 2 || isempty(F),       F = 3e-8;           end
if nargin < 3 || isempty(cellA),   cellA = "least-squares MCPI"; end
if nargin < 4 || isempty(cellB),   cellB = "MGPI0.5"; end
if nargin < 5, tname = ''; end
td = fullfile(paper2_paths(), 'paper2', 'results', 'tables', run_dir, pair_tag(cellA, cellB));
if ~isempty(tname)
    td = fullfile(paper2_paths(), 'paper2', 'results', 'tables', tname, pair_tag(cellA, cellB));
    if contains(tname, ':'), td = fullfile(tname, pair_tag(cellA, cellB)); end
    if isfile(fullfile(td, 'parity_by_N.csv')), error('analyze_test0_parity:exists', 'refusing to overwrite %s', td); end
end
if ~isfolder(td), mkdir(td); end
P = collect_pairs(run_dir, cellA, cellB);
fprintf('Pair: %s (MCPI columns) vs %s (MGPI columns)\n', cellA, cellB);
L = @(e) log10(max(e, F));
out = struct();

%% 1. Parity
Ne = unique(P.N(mod(P.N, 2) == 0))';
Ne = Ne(ismember(Ne + 1, P.N));
fprintf('Parity pairs: %s\n', mat2str([Ne; Ne + 1]'));
keys = {'arc_id', 'delta', 'seg'};
cols = [keys, {'regime', 'e_end', 'g_e_end', 'converged', 'g_converged'}];
J = table();
for N = Ne
    A = P(P.N == N, cols);  B = P(P.N == N + 1, [keys, {'e_end', 'g_e_end', 'converged', 'g_converged'}]);
    B.Properties.VariableNames(4:end) = {'eC1', 'eG1', 'cC1', 'cG1'};
    j = innerjoin(A, B, 'Keys', keys);
    j.N = repmat(N, height(j), 1);
    J = [J; j]; %#ok<AGROW>
end
okC = J.converged & J.cC1 & ~(J.e_end < F & J.eC1 < F);
okG = J.g_converged & J.cG1 & ~(J.g_e_end < F & J.eG1 < F);
J.dC = L(J.eC1) - L(J.e_end);   J.dG = L(J.eG1) - L(J.g_e_end);
ok = okC & okG;
J.dR = J.dC - J.dG;             % change of log10 R = log10(eC/eG) from N to N+1
fprintf('\nd = log10 e(N+1) - log10 e(N), floored at %.0e km (negative: the extra node helps)\n', F);
S = table();
for by = ["N" "regime"]
    [g, T] = findgroups(J(:, char(by)));
    T.n_MCPI = splitapply(@sum, okC, g);
    T.median_d_MCPI = splitapply(@(d, m) median(d(m)), J.dC, okC, g);
    T.share_MCPI_worse_at_odd = splitapply(@(d, m) mean(d(m) > 0), J.dC, okC, g);
    T.n_MGPI = splitapply(@sum, okG, g);
    T.median_d_MGPI = splitapply(@(d, m) median(d(m)), J.dG, okG, g);
    T.share_MGPI_worse_at_odd = splitapply(@(d, m) mean(d(m) > 0), J.dG, okG, g);
    T.n_both = splitapply(@sum, ok, g);
    T.median_dlog10R = splitapply(@(d, m) median(d(m)), J.dR, ok, g);
    T.mean_dlog10R = splitapply(@(d, m) mean(d(m)), J.dR, ok, g);
    fprintf('\n  by %s:\n', by);  disp(T);
    writetable(T, fullfile(td, "parity_by_" + by + ".csv"));
    S.(by) = {T};
end
out.parity = S;

%% 2. HEO: R by delta and H_s decade, perigee vs not
H = P(P.regime == "HEO" & P.converged & P.g_converged, :);
H.decade = floor(log10(max(H.H_s, 1e-16)));
eC = H.e_end;  eG = H.g_e_end;
H.unc = eC >= F & eG >= F;  H.onlyG = eG < F & eC >= F;  H.onlyC = eC < F & eG >= F;  H.both = eC < F & eG < F;
H.R = eC ./ eG;
[g, T] = findgroups(H(:, {'has_perigee', 'delta', 'decade'}));
T.n = splitapply(@numel, H.R, g);
T.uncensored = splitapply(@sum, H.unc, g);
T.median_R_unc = splitapply(@(r, m) median(r(m)), H.R, H.unc, g);
T.only_MGPI_below = splitapply(@sum, H.onlyG, g);
T.only_MCPI_below = splitapply(@sum, H.onlyC, g);
T.both_below = splitapply(@sum, H.both, g);
writetable(T, fullfile(td, 'heo_R_by_delta_Hs.csv'));
[g2, T2] = findgroups(H(:, {'has_perigee', 'delta'}));
T2.uncensored = splitapply(@sum, H.unc, g2);
T2.median_R_unc = splitapply(@(r, m) median(r(m)), H.R, H.unc, g2);
T2.only_MGPI_below = splitapply(@sum, H.onlyG, g2);
T2.only_MCPI_below = splitapply(@sum, H.onlyC, g2);
fprintf('\nHEO, R = e_MCPI / e_MGPI by delta, perigee segments vs others (uncensored median; censored counts):\n');  disp(T2);
writetable(T2, fullfile(td, 'heo_R_by_delta.csv'));   % the printed table, also on disk (2026-12-24; paper figure 2)
out.heo = T;  out.heo_by_delta = T2;
end
