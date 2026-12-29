function out = analyze_test0_censored(run_dir, floors, cellA, cellB, tname)
%ANALYZE_TEST0_CENSORED  Test 0 counts with censored ratios split out (plan v3,
% section 3.2), by regime, by (delta, N) and by node-count parity.
%
%   out = analyze_test0_censored('test0v3')            floors [3e-8 1e-8]
%   out = analyze_test0_censored(run_dir, floors)
%
% Converged pairs, e_C = MCPI e_end, e_G = MGPI e_end, F = floor, R = e_C / e_G:
%   both below      e_C < F, e_G < F      excluded
%   uncensored      both >= F             a real ratio
%   only MGPI below e_G < F <= e_C        R is a lower bound (MGPI at least this much better)
%   only MCPI below e_C < F <= e_G        R is an upper bound
% Per group: counts; uncensored: n, median R, shares MGPI worse 2x / 10x and
% better 2x / 10x; one-method-at-the-floor ratio (only MGPI below : only MCPI below).
% Also the mixed count (as in the first Test 0 report): every pair not both below.
% Writes tables/<run_dir>/<pair>/censored_by_{regime,delta_N,parity}.csv.
% cellA, cellB: the two arms compared, R = e(cellA) / e(cellB) (default
% "least-squares MCPI" vs "MGPI0.5"; the old Test 0 folder uses "MCPI"). Column names
% say MCPI for cellA and MGPI for cellB. Tables go to a per-pair subfolder (pair_tag).
% tname (optional, 2026-12-24): tables folder name in place of run_dir (or an absolute
% path); with tname the pair folder must not exist yet (floor 1e-8 re-analysis).

if nargin < 1 || isempty(run_dir), run_dir = 'test0v3'; end
if nargin < 2 || isempty(floors),  floors = [3e-8 1e-8]; end
if nargin < 3 || isempty(cellA),   cellA = "least-squares MCPI"; end
if nargin < 4 || isempty(cellB),   cellB = "MGPI0.5"; end
P = collect_pairs(run_dir, cellA, cellB);
fprintf('Pair: %s (MCPI columns) vs %s (MGPI columns)\n', cellA, cellB);
conv = P.converged & P.g_converged;
fprintf('%s: %d pairs, converged %d; non-converged MCPI %d, MGPI %d; node counts %s\n', run_dir, height(P), ...
    sum(conv), sum(~P.converged), sum(~P.g_converged), mat2str(unique(P.N)'));
P.parity = repmat("even", height(P), 1);  P.parity(mod(P.N, 2) == 1) = "odd";
if nargin < 5, tname = ''; end
td = fullfile(paper2_paths(), 'paper2', 'results', 'tables', run_dir, pair_tag(cellA, cellB));
if ~isempty(tname)
    td = fullfile(paper2_paths(), 'paper2', 'results', 'tables', tname, pair_tag(cellA, cellB));
    if contains(tname, ':'), td = fullfile(tname, pair_tag(cellA, cellB)); end
    if isfile(fullfile(td, 'censored_by_regime.csv')), error('analyze_test0_censored:exists', 'refusing to overwrite %s', td); end
end
if ~isfolder(td), mkdir(td); end
out = struct();
for F = floors
    eC = P.e_end;  eG = P.g_e_end;  R = eC ./ eG;
    grp = strings(height(P), 1);
    grp(conv & eC < F & eG < F) = "both_below";
    grp(conv & eC >= F & eG >= F) = "uncensored";
    grp(conv & eG < F & eC >= F) = "only_MGPI_below";
    grp(conv & eC < F & eG >= F) = "only_MCPI_below";
    fprintf('\n=================== floor %.0e km\n', F);
    for g = ["both_below" "uncensored" "only_MGPI_below" "only_MCPI_below"]
        fprintf('  %-16s %9d\n', g, sum(grp == g));
    end
    mixed = conv & grp ~= "both_below";
    fprintf('  mixed count (not both below): %d; MGPI 2x better %.1f%%, 2x worse %.2f%%, 10x worse %d\n', ...
        sum(mixed), 100 * mean(R(mixed) > 2), 100 * mean(R(mixed) < 0.5), sum(R(mixed) < 0.1));
    for by = ["regime" "delta_N" "parity"]
        switch by
            case "regime",  keys = {'regime'};
            case "delta_N", keys = {'delta', 'N'};
            case "parity",  keys = {'parity'};
        end
        T = summarise(P, grp, R, keys);
        T.floor_km = repmat(F, height(T), 1);
        fprintf('\n  by %s (floor %.0e):\n', by, F);
        disp(T);
        f = fullfile(td, "censored_by_" + by + ".csv");
        if F == floors(1), writetable(T, f); else, writetable(T, f, 'WriteMode', 'append'); end
        out.(sprintf('%s_%s', by, strrep(sprintf('%.0e', F), '-', 'm'))) = T;
    end
end
end

function T = summarise(P, grp, R, keys)
G = P(:, keys);
[gid, T] = findgroups(G);
u = grp == "uncensored";
T.n_pairs        = splitapply(@numel, grp, gid);
T.n_converged    = splitapply(@(g) sum(g ~= ""), grp, gid);
T.both_below     = splitapply(@(g) sum(g == "both_below"), grp, gid);
T.uncensored     = splitapply(@sum, u, gid);
T.only_MGPI      = splitapply(@(g) sum(g == "only_MGPI_below"), grp, gid);
T.only_MCPI      = splitapply(@(g) sum(g == "only_MCPI_below"), grp, gid);
T.floor_ratio    = T.only_MGPI ./ max(T.only_MCPI, 1);
T.median_R_unc   = splitapply(@(r, m) median(r(m)), R, u, gid);
T.worse2x_pct    = splitapply(@(r, m) 100 * mean(r(m) < 0.5), R, u, gid);
T.worse10x_pct   = splitapply(@(r, m) 100 * mean(r(m) < 0.1), R, u, gid);
T.better2x_pct   = splitapply(@(r, m) 100 * mean(r(m) > 2), R, u, gid);
T.better10x_pct  = splitapply(@(r, m) 100 * mean(r(m) > 10), R, u, gid);
lb = grp == "only_MGPI_below";
T.median_R_lower_bounds = splitapply(@(r, m) median(r(m)), R, lb, gid);
end
