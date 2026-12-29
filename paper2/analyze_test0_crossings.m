function out = analyze_test0_crossings(run_dir, floors, n_boot, subset, cellA, cellB, lean, tname)
%ANALYZE_TEST0_CROSSINGS  Test 0, Part 2 of MGPI_test0_logit_refit_instructions.md:
% drag band-edge crossings per segment from the saved altitudes, then models
% B, C, D on the Part 1 dataset (decided censored segments included).
%
%   out = analyze_test0_crossings('test0')              floors [3e-8 1e-8], 200 bootstrap replicates
%   out = analyze_test0_crossings(run_dir, floors, n_boot, subset)
%
% subset: "all" (default), "even" or "odd" node counts (plan v3: parity). With
% "all" and both parities present, the models get an odd-N indicator (odd_N).
% Tables go to tables/<run_dir>/ for "all", tables/<run_dir>_<subset>/ otherwise.
% n_boot = 0 skips the bootstrap (bootstrap CIs NaN).
% cellA, cellB: the two arms compared, R = e(cellA) / e(cellB) (default
% "least-squares MCPI" vs "MGPI0.5"; the old Test 0 folder uses "MCPI"). Column names
% say MCPI for cellA and MGPI for cellB. Tables go to a per-pair subfolder (pair_tag).
% The crossing table depends only on the segments (arcs, delta), not on N or the
% method; it is computed once and cached in paper2/results/test0_crossings.mat.
%
% Crossings (no trajectory): per segment, h_start and h_end from the saved
% segment-start states (h_end = the next segment's start; the last segment of
% each delta has no saved end state and is dropped), h_min from r_min. Cases:
%   perigee  (has_perigee): down from h_start to h_min, up to h_end
%   apogee   (osculating mean-anomaly span from the start state contains 180 deg):
%            up to h_max = a(1+e) - Re, then down to h_end
%   monotone otherwise: between h_start and h_end
% An edge h_b is crossed once on each side whose open altitude range contains it.
% adrag_cross: the largest |a_drag| over the crossed edges, from drag_accel at
% altitude h_b with the vis-viva speed (start-state a). Edges: the drag table's.
% Models (regime baseline LEO; a regime with zero events left out):
%   B: log10 H_s + |tau_p| + regime + log2 delta + log2 N
%   C: B + crosses
%   D: C + crosses x (log10 adrag_cross - median over crossing segments)
%   E: C + crosses x regime (HEO, hard; LEO baseline; outcome y only): does one
%      crossing effect fit all regimes? (plan v3, Part 2 regime check)
% Also: MGPI-2x-worse rate with vs without a crossing, per regime.
% B is refit on the same rows as C and D (last segments dropped).
% Two outcomes: y = 1{MGPI at least 2x worse} on the Part 1 dataset (models B, C,
% D), and y' "measurable loss" (MGPI at least 2x worse and above the floor) on
% every converged segment except undecided "only MCPI below" (models B, C). y' is
% fitted on a weighted case-control subsample: all events, 10% of non-events with
% weight 10 (plan v2_2, decided 2026-12-01); AUC and R2 on all rows.
% Writes paper2/results/test0_crossings.mat and tables/<run_dir>/logit_crossings.csv.
% lean (default false; 2026-12-12): outcome y only, models B and C only (what the
% paper quotes: model C's crossing term and the rate table).
% tname (optional, 2026-12-24): tables folder name in place of run_dir (or an absolute
% path); with tname the output must not exist yet (floor 1e-8 re-analysis).

if nargin < 1 || isempty(run_dir), run_dir = 'test0';  end
if nargin < 2 || isempty(floors),  floors = [3e-8 1e-8]; end
if nargin < 3 || isempty(n_boot),  n_boot = 200;        end
if nargin < 4 || isempty(subset),  subset = "all";      end
subset = string(subset);
root = paper2_paths();
if nargin < 5 || isempty(cellA),   cellA = "least-squares MCPI"; end
if nargin < 6 || isempty(cellB),   cellB = "MGPI0.5"; end
if nargin < 7 || isempty(lean),    lean = false; end
if nargin < 8, tname = ''; end
tag = string(run_dir);  if subset ~= "all", tag = tag + "_" + subset; end
tag = fullfile(tag, pair_tag(cellA, cellB));
cache = fullfile(root, 'paper2', 'results', 'test0_crossings.mat');
c = earthConstants();
edges = drag_band_edges();

%% 1. Crossing table
S = load(fullfile(root, 'paper2', 'results', 'arcs.mat'), 'arcs');
arcs = S.arcs;
ids = [arcs.id];
dd = fullfile(root, 'paper2', 'results', run_dir);
files = dir(fullfile(dd, 'arc_*.mat'));
if isfile(cache)
    C0 = load(cache, 'crossings');
    X = C0.crossings;
    fprintf('Crossing table loaded from %s: %d segments, %d with a crossing\n', cache, height(X), sum(X.crosses));
else
parts = cell(numel(files), 1);
parfor k = 1:numel(files)
    L = load(fullfile(dd, files(k).name), 'rows', 'bounds');
    R = L.rows(L.rows.cell == L.rows.cell(1) & L.rows.N == L.rows.N(1), {'arc_id', 'delta', 'seg', 'n_seg', 'ts', 'te', 'r_min', 'has_perigee'});
    arc = arcs(ids == R.arc_id(1));
    parts{k} = crossings_one_arc(R, L.bounds, arc, c, edges);
end
X = vertcat(parts{:});
fprintf('Crossing table: %d segments (%d last segments dropped); cases: perigee %d, apogee %d, monotone %d\n', ...
    height(X), sum(isnan(X.h_end)), sum(X.case == "perigee"), sum(X.case == "apogee"), sum(X.case == "monotone"));
X = X(~isnan(X.h_end), :);
fprintf('Segments with a crossing: %d (%.2f%%); by regime:\n', sum(X.crosses), 100 * mean(X.crosses));
disp(groupsummary(X, 'regime', 'mean', 'crosses'));
crossings = X; %#ok<NASGU>
save(cache, 'crossings', 'edges');
end

%% 2. Fits
P = collect_pairs(run_dir, cellA, cellB);
fprintf('Pair: %s (MCPI columns) vs %s (MGPI columns)\n', cellA, cellB);
P = subset_rows(P, subset);
fprintf('\nSubset "%s": node counts %s, %d pairs\n', subset, mat2str(unique(P.N)'), height(P));
P = innerjoin(P, X(:, {'arc_id', 'delta', 'seg', 'crosses', 'n_cross', 'adrag_cross'}), 'Keys', {'arc_id', 'delta', 'seg'});
conv = P.converged & P.g_converged;
csv = table();  rate = table();
for F = floors
    eC = P.e_end;  eG = P.g_e_end;
    U = conv & eC >= F & eG >= F;  L = conv & eG < F & eC >= F;
    Uc = conv & eC < F & eG >= F;  UcD = Uc & eG > 2 * F;
    y = false(height(P), 1);  y(U) = eC(U) ./ eG(U) < 0.5;  y(UcD) = true;
    % outcome y (Part 1 dataset): uncensored + decided censored
    % outcome y' (measurable loss): every converged segment except undecided
    % "only MCPI below"; both-below and only-MGPI-below are y' = 0
    sets = {"y", U | L | UcD; "yprime", conv & ~(Uc & ~UcD)};
    if lean, sets = sets(1, :); end
    for si = 1:size(sets, 1)
        [oname, m] = sets{si, :};
        [Xd, names, keep, arcid, dropped] = design(P, m, y);
        yy = y(keep);
        if ~any(yy) || all(yy)
            fprintf('\n=================== floor %.0e km, outcome %s: n = %d, events = %d: only one outcome class, no fit\n', F, oname, numel(yy), sum(yy));
            continue
        end
        cr = double(P.crosses(keep));
        la = log10(max(P.adrag_cross(keep), realmin));
        med = median(la(cr == 1));
        inter = cr .* (la - med);
        w = ones(numel(yy), 1);  sub = true(numel(yy), 1);
        if oname == "yprime"
            % weighted case-control subsample: all events, 10% of non-events (weight 10)
            rs = RandStream('mlfg6331_64', 'Seed', 7);
            sub = yy | rand(rs, numel(yy), 1) < 0.1;
            w(~yy) = 10;
        end
        fprintf('\n=================== floor %.0e km, outcome %s: n = %d, events %d (%.3f%%), crossing segments %d', ...
            F, oname, numel(yy), sum(yy), 100 * mean(yy), sum(cr));
        if oname == "yprime", fprintf(';  fitted on %d rows (all events + 10%% of non-events, weight 10)', sum(sub)); end
        if dropped ~= "", fprintf(';  left out (0 events): %s', dropped); end
        fprintf('\n  (model D: strength centred at median log10 |a_drag| over crossing segments = %.2f)\n', med);
        rg = string(P.regime(keep));
        specs = {"B", Xd, names; "C", [Xd, cr], [names, "crosses"]; "D", [Xd, cr, inter], [names, "crosses", "crosses_x_log10_adrag"]};
        XE = [Xd, cr];  nE = [names, "crosses"];
        for r = ["HEO" "hard"]
            if any(names == r + "_vs_LEO") && any(cr .* (rg == r)), XE = [XE, cr .* (rg == r)]; nE = [nE, "crosses_x_" + r]; end %#ok<AGROW>
        end
        if numel(nE) > numel(names) + 1, specs(end+1, :) = {"E", XE, nE}; end
        if oname == "yprime" || lean, specs = specs(1:2, :); end
        for i = 1:size(specs, 1)
            [mdl, Xm, nm] = specs{i, :};
            [b, ~, st] = glmfit(Xm(sub, :), yy(sub), 'binomial', 'Weights', w(sub));
            pr = glmval(b, Xm, 'logit');                      % AUC and R2 on all rows
            [~, ~, ~, auc] = perfcurve(yy, pr, true);
            R2 = 1 - deviance_of(yy, pr) / deviance_of(yy, repmat(mean(yy), size(yy)));
            lo = exp(b - 1.96 * st.se);  hi = exp(b + 1.96 * st.se);
            [blo, bhi] = cluster_boot(Xm(sub, :), yy(sub), w(sub), arcid(sub), n_boot);
            fprintf('\n  Model %s (floor %.0e, outcome %s)   AUC %.3f   deviance R2 %.3f\n', mdl, F, oname, auc, R2);
            fprintf('  %-22s %9s  %-21s  %-21s\n', 'term', 'OR', 'Wald 95% CI', 'arc-bootstrap 95% CI');
            terms = ["(Intercept)", nm];
            for k = 1:numel(b)
                fprintf('  %-22s %9.4g  [%8.4g, %8.4g]   [%8.4g, %8.4g]\n', terms(k), exp(b(k)), lo(k), hi(k), exp(blo(k)), exp(bhi(k)));
                csv = [csv; table(F, oname, mdl, terms(k), exp(b(k)), lo(k), hi(k), exp(blo(k)), exp(bhi(k)), b(k), st.se(k), ...
                    numel(yy), sum(yy), sum(sub), auc, R2, string(dropped), med, subset, ...
                    'VariableNames', {'floor_km', 'outcome', 'model', 'term', 'OR', 'OR_wald_lo', 'OR_wald_hi', 'OR_boot_lo', 'OR_boot_hi', ...
                    'beta', 'se', 'n', 'events', 'n_fitted', 'AUC', 'dev_R2', 'left_out', 'adrag_centre_log10', 'subset'})]; %#ok<AGROW>
            end
        end
    end
    % MGPI-2x-worse rate (outcome y) with vs without a crossing, per regime
    m = U | L | UcD;
    fprintf('\n  Floor %.0e, outcome y: MGPI-2x-worse rate, crossing vs no crossing, per regime (n in brackets)\n', F);
    for r = ["LEO" "MEO" "GEO" "HEO" "hard"]
        a = m & P.regime == r;  wc = a & P.crosses;  o = a & ~P.crosses;
        fprintf('  %-4s  %6.2f%% (%7d) vs %6.2f%% (%7d)\n', r, 100 * mean(y(wc)), sum(wc), 100 * mean(y(o)), sum(o));
        rate = [rate; table(F, r, 100 * mean(y(wc)), sum(wc), 100 * mean(y(o)), sum(o), 'VariableNames', ...
            {'floor_km', 'regime', 'rate_crossing_pct', 'n_crossing', 'rate_no_crossing_pct', 'n_no_crossing'})]; %#ok<AGROW>
    end
    % hard regime: the same by (delta, N)
    fprintf('\n  Hard regime, floor %.0e, outcome y: MGPI-2x-worse rate, crossing vs no crossing (n in brackets)\n', F);
    h = m & P.regime == 'hard';
    for d = [4 8 16 32]
        fprintf('  delta %2d:', d);
        for N = unique(P.N)'
            a = h & P.delta == d & P.N == N;
            wc = a & P.crosses;  o = a & ~P.crosses;
            fprintf('  N%2d %5.1f%% (%6d) vs %5.1f%% (%6d) |', N, 100 * mean(y(wc)), sum(wc), 100 * mean(y(o)), sum(o));
        end
        fprintf('\n');
    end
end
td = fullfile(root, 'paper2', 'results', 'tables', tag);
if ~isempty(tname)
    td = fullfile(root, 'paper2', 'results', 'tables', tname, pair_tag(cellA, cellB));
    if contains(tname, ':'), td = fullfile(tname, pair_tag(cellA, cellB)); end
    if isfile(fullfile(td, 'logit_crossings.csv')), error('analyze_test0_crossings:exists', 'refusing to overwrite %s', td); end
end
if ~isfolder(td), mkdir(td); end
writetable(csv, fullfile(td, 'logit_crossings.csv'));
writetable(rate, fullfile(td, 'crossing_rate_by_regime.csv'));   % the printed rate table, also on disk (2026-12-24; paper figure 3)
out.table = csv;
end

% -------------------------------------------------------------------------
function T = crossings_one_arc(R, bounds, arc, c, edges)
n = height(R);
h_start = NaN(n, 1);  h_end = NaN(n, 1);  h_ext = NaN(n, 1);
cs = strings(n, 1);  ncr = zeros(n, 1);  adr = zeros(n, 1);
for i = 1:n
    b = bounds([bounds.delta] == R.delta(i));
    s = R.seg(i);
    x0 = b.x_ts(s, :);
    h_start(i) = norm(x0(1:3)) - c.Re;
    if s < numel(b.ts), h_end(i) = norm(b.x_ts(s + 1, 1:3)) - c.Re; end
    [a, e, ~, ~, ~, nu] = kep_elements(x0(1:3)', x0(4:6)', c.mu);
    if R.has_perigee(i)
        cs(i) = "perigee";  h_ext(i) = R.r_min(i) - c.Re;
        ranges = [h_ext(i), h_start(i); h_ext(i), h_end(i)];
    else
        E0 = 2 * atan2(sqrt(1 - e) * sin(nu / 2), sqrt(1 + e) * cos(nu / 2));
        M0 = mod(E0 - e * sin(E0), 2 * pi);
        M1 = M0 + sqrt(c.mu / a^3) * (R.te(i) - R.ts(i));
        if M0 < pi && M1 > pi || M1 > 3 * pi
            cs(i) = "apogee";  h_ext(i) = a * (1 + e) - c.Re;
            ranges = [h_start(i), h_ext(i); h_end(i), h_ext(i)];
        else
            cs(i) = "monotone";
            ranges = sort([h_start(i), h_end(i)]);
        end
    end
    if isnan(h_end(i)), ranges = ranges(1, :); end           % last segment: dropped later
    crossed = [];
    for r = 1:size(ranges, 1)
        lo = min(ranges(r, :));  hi = max(ranges(r, :));
        crossed = [crossed, edges(edges > lo & edges < hi)]; %#ok<AGROW>
    end
    ncr(i) = numel(crossed);
    for hb = crossed
        rb = c.Re + hb;
        v = sqrt(c.mu * (2 / rb - 1 / a));
        ad = drag_accel([rb 0 0 0 v 0], c.Cd, arc.A, arc.m, c.Re);
        adr(i) = max(adr(i), norm(ad));
    end
end
T = table(R.arc_id, repmat(categorical(string(arc.regime)), n, 1), R.delta, R.seg, h_start, h_ext, h_end, cs, ncr, ncr > 0, adr, ...
    'VariableNames', {'arc_id', 'regime', 'delta', 'seg', 'h_start', 'h_extremum', 'h_end', 'case', 'n_cross', 'crosses', 'adrag_cross'});
end

function [X, names, keep, arc, dropped] = design(P, m, y)
reg = string(P.regime);
dropped = "";
regs = ["LEO" "MEO" "GEO" "HEO" "hard"];
for r = regs
    if any(m & reg == r) && ~any(m & reg == r & y), m = m & reg ~= r; dropped = strjoin([dropped(dropped ~= "") r], ', '); end
end
keep = m;
R = reg(keep);
X = [log10(max(P.H_s(keep), 1e-16)), abs(P.tau_p(keep))];
names = ["log10_H", "abs_tau_p"];
for r = regs(2:end)
    if any(R == r), X = [X, double(R == r)]; names = [names, r + "_vs_LEO"]; end %#ok<AGROW>
end
X = [X, log2(P.delta(keep)), log2(P.N(keep))];
names = [names, "log2_delta", "log2_N"];
odd = mod(P.N(keep), 2) == 1;
if any(odd) && ~all(odd), X = [X, double(odd)]; names = [names, "odd_N"]; end
arc = P.arc_id(keep);
end

function P = subset_rows(P, subset)
switch subset
    case "all"
    case "even", P = P(mod(P.N, 2) == 0, :);
    case "odd",  P = P(mod(P.N, 2) == 1, :);
    otherwise, error('subset must be all, even or odd');
end
end

function [lo, hi] = cluster_boot(X, y, w, arc, n_boot)
% Percentile CIs of the coefficients from resampling arcs with replacement
% (rows keep their weights).
lo = NaN(size(X, 2) + 1, 1);  hi = lo;
if n_boot < 1, return; end
[ua, ~, g] = unique(arc);
rows = accumarray(g, (1:numel(g))', [], @(v) {v});
na = numel(ua);
B = NaN(size(X, 2) + 1, n_boot);
parfor k = 1:n_boot
    rs = RandStream('mlfg6331_64', 'Seed', 2026);
    rs.Substream = k;
    pick = randi(rs, na, na, 1);
    idx = vertcat(rows{pick});
    ws = warning('off', 'all');
    B(:, k) = glmfit(X(idx, :), y(idx), 'binomial', 'Weights', w(idx));
    warning(ws);
end
lo = prctile(B, 2.5, 2);  hi = prctile(B, 97.5, 2);
end

function d = deviance_of(y, p)
p = min(max(p, eps), 1 - eps);
d = -2 * sum(y .* log(p) + (1 - y) .* log(1 - p));
end
