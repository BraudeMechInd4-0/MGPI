function T = silent_failure_table(run_dir, out_name, cellA, cellB, run_dir2, F)
%SILENT_FAILURE_TABLE  The silent failure (results section 4.1, open item O3; user,
% 2026-12-14) on the saved rows of a thrust run: segments that contain a thrust switch
% against segments that do not, least-squares MCPI vs MGPI 0.5. Read-only on the run.
%
%   T = silent_failure_table()                 run_dir 'thrust_refv2' (344 arcs, refv2)
%   T = silent_failure_table(run_dir, out_name, cellA, cellB, run_dir2)
%        any pair of methods (2026-12-23, three-way thrust comparison as Test 0):
%        R = e(cellA) / e(cellB); rows of run_dir2 (same arc files, e.g. the
%        interpolating MCPI run thrust_refv2_imcpi) are added to those of run_dir.
%        Tables go to tables/<out_name>/<pair_tag(cellA, cellB)>/.
%
% Pairs: the two methods' rows of the same (arc, delta, N, seg). Label per segment, as
% analyze_detect: "kick" (a thrust switch strictly inside (ts, te)), "kink" (a band-edge
% crossing of the reference inside), "both", "smooth" (neither).
% Per group: pairs; % of pairs where both converged; over pairs where both converged:
% median e_end of each method [km], median R = e(A) / e(B) (raw, no floor);
% % where B is at least 2x worse (raw); with the floor 3e-8 km: both below, only one
% below, uncensored and the uncensored median R.
% Groups: label; label x regime; label x N; label x delta.
% Writes tables/silent_failure_<run_dir>/*.csv (refuses to overwrite the folder).
% Column names carry the method short names (lsMCPI, intMCPI, MGPI); the default pair
% gives the same names as before.
% F (optional, 2026-12-24): the floor, default 3e-8 km (1e-8 re-analysis); out_name may
% be an absolute path.

% out_name (optional, 2026-12-21): the tables folder name; default silent_failure_<run_dir>.
if nargin < 1 || isempty(run_dir), run_dir = 'thrust_refv2'; end
if nargin < 2 || isempty(out_name), out_name = ['silent_failure_' run_dir]; end
pairmode = nargin >= 3;
if nargin < 3 || isempty(cellA), cellA = "least-squares MCPI"; end
if nargin < 4 || isempty(cellB), cellB = "MGPI0.5"; end
if nargin < 5, run_dir2 = ''; end
if nargin < 6 || isempty(F), F = 3e-8; end
cellA = string(cellA);  cellB = string(cellB);
sa = short_name(cellA);  sb = short_name(cellB);
base = fullfile(paper2_paths(), 'paper2', 'results');
td = fullfile(base, 'tables', out_name);
if contains(out_name, ':'), td = out_name; end
if pairmode, td = fullfile(td, char(pair_tag(cellA, cellB))); end
if isfolder(td), error('silent_failure_table:exists', 'refusing to overwrite %s', td); end
fl = dir(fullfile(base, run_dir, 'arc_*.mat'));
nm = fullfile({fl.folder}, {fl.name});
nm2 = {};
if ~isempty(run_dir2)
    nm2 = fullfile(base, run_dir2, {fl.name});
    miss = ~cellfun(@isfile, nm2);
    if any(miss), error('silent_failure_table:missing', '%d arc files of %s missing in %s', nnz(miss), run_dir, run_dir2); end
end
parts = cell(numel(nm), 1);  nsw = zeros(numel(nm), 1);
parfor k = 1:numel(nm)
    L = load(nm{k}, 'rows', 'switches', 'edge_events');
    R = L.rows;  sw = L.switches(:);  nsw(k) = numel(sw);
    if ~isempty(nm2)                    % second run of the same arc: its switches must agree
        L2 = load(nm2{k}, 'rows', 'switches');
        if ~isequal(L2.switches(:), sw), error('silent_failure_table:switches', 'switch times differ: %s', nm2{k}); end
        R = [R; L2.rows];
    end
    ee = [];  if isfield(L, 'edge_events') && ~isempty(L.edge_events), ee = L.edge_events.t(:); end
    c = string(R.cell);
    A = R(c == cellA, {'arc_id', 'regime', 'delta', 'N', 'seg', 'ts', 'te', 'e_end', 'converged'});
    B = R(c == cellB, {'arc_id', 'delta', 'N', 'seg', 'e_end', 'converged'});
    B.Properties.VariableNames(end-1:end) = {'e_G', 'conv_G'};
    A.Properties.VariableNames(end-1:end) = {'e_C', 'conv_C'};
    P = innerjoin(A, B, 'Keys', {'arc_id', 'delta', 'N', 'seg'});
    lab = strings(height(P), 1);
    for i = 1:height(P)
        ks = any(sw > P.ts(i) & sw < P.te(i));  kk = any(ee > P.ts(i) & ee < P.te(i));
        if ks && kk, lab(i) = "both"; elseif ks, lab(i) = "kick"; elseif kk, lab(i) = "kink"; else, lab(i) = "smooth"; end
    end
    P.label = lab;  P.regime = string(P.regime);
    parts{k} = P;
end
P = vertcat(parts{:});
fprintf('%s: %d arc files, %d with thrust switches (%d switches); %d segment pairs (%s vs %s)\n', ...
    run_dir, numel(nm), nnz(nsw), sum(nsw), height(P), cellA, cellB);
mkdir(td);
T = struct();
keys = {{'label'}, {'label', 'regime'}, {'label', 'N'}, {'label', 'delta'}};
names = {'by_label', 'by_label_regime', 'by_label_N', 'by_label_delta'};
for k = 1:numel(keys)
    G = summarize(P, keys{k}, F, sa, sb);
    writetable(G, fullfile(td, [names{k} '.csv']));
    T.(names{k}) = G;
end
fprintf('\nSilent failure, %s, by label:\n', run_dir);  disp(T.by_label);
fprintf('written to %s\n', td);
end

function G = summarize(P, keys, F, sa, sb)
% A = cellA (columns e_C, conv_C), B = cellB (e_G, conv_G); R = e_A / e_B
[g, G] = findgroups(P(:, keys));
G.pairs = splitapply(@numel, P.e_C, g);
cv = P.conv_C & P.conv_G;
G.both_converged_pct = splitapply(@(c) 100 * mean(c), cv, g);
G.(['median_e_' sa '_km']) = splitapply(@(e, c) median(e(c)), P.e_C, cv, g);
G.(['median_e_' sb '_km']) = splitapply(@(e, c) median(e(c)), P.e_G, cv, g);
R = P.e_C ./ P.e_G;
G.median_R_raw = splitapply(@(r, c) median(r(c)), R, cv, g);
G.([sb '_worse2x_raw_pct']) = splitapply(@(r, c) 100 * mean(r(c) <= 0.5), R, cv, g);
bb = cv & P.e_C < F & P.e_G < F;
un = cv & P.e_C >= F & P.e_G >= F;
G.both_below_floor = splitapply(@sum, bb, g);
G.(['only_' sb '_below']) = splitapply(@sum, cv & P.e_G < F & P.e_C >= F, g);
G.(['only_' sa '_below']) = splitapply(@sum, cv & P.e_C < F & P.e_G >= F, g);
G.uncensored = splitapply(@sum, un, g);
G.median_R_uncensored = splitapply(@(r, u) median(r(u)), R, un, g);
G.floor_km = repmat(F, height(G), 1);
end

function s = short_name(c)
switch c
    case "least-squares MCPI", s = 'lsMCPI';
    case "interpolating MCPI", s = 'intMCPI';
    case "MGPI0.5",            s = 'MGPI';
    otherwise,                 s = matlab.lang.makeValidName(char(c));
end
end
