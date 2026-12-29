function [Lsum, Lrun] = ledger_local(folder)
%LEDGER_LOCAL  Per-segment error ledger of the local-mode runs (decided 2026-12-17,
% user). Report only: it never stops a chain.
%
%   [Lsum, Lrun] = ledger_local(folder)    folder under paper2/results (march_set
%                                          files with a 'segments' table)
% Per segment: the change in osculating semi-major axis error (method minus reference)
% and in position error |r - r_ref| from its start to its end. Tags (segment_table):
% bridge, nbr, kink, kick, perigee; "plain" = none (a segment can carry several).
% Family (family3, 2026-12-18, user): natural, thrust, oneoff; the band-edge share is the
% kink tag. family_src = the file's own family.
% Lrun: per run (arc x config x delta) and tag: segments, sum |d_da|, net d_da, +/- counts,
%       sum |d_dr|, net d_dr; H_s_p90 of the arc (arc_Hs).
% Lsum: per regime x family x method x RelTol x tag: the same summed over runs, and the
%       share of sum |d_da| and of sum |d_dr| (of all segments of those runs; tags overlap,
%       so shares can add to more than 100%).
% -> paper2/results/tables/<folder>/ledger_runs.csv, ledger_summary.csv
%    (refuses to overwrite).
root = paper2_paths();
src = fullfile(root, 'paper2', 'results', folder);
td = fullfile(root, 'paper2', 'results', 'tables', folder);
f1 = fullfile(td, 'ledger_runs.csv');  f2 = fullfile(td, 'ledger_summary.csv');
if isfile(f1) || isfile(f2), error('ledger_local: %s exists, refusing to overwrite', f1); end
fl = dir(fullfile(src, '*_*.mat'));  fl = fl(~strcmp({fl.name}, 'sweep_arcs.mat'));
nm = fullfile({fl.folder}, {fl.name});
mu = earthConstants().mu;
parts = cell(numel(nm), 1);
parfor k = 1:numel(nm)
    parts{k} = one_file(nm{k}, mu);
end
Lrun = vertcat(parts{:});
if isempty(Lrun), warning('ledger_local: no segments in %s', folder);  Lsum = table();  return; end
keys = {'regime', 'family', 'method', 'RelTol', 'tag'};
[g, Lsum] = findgroups(Lrun(:, keys));
for v = ["n_seg" "sum_abs_da" "net_da" "n_pos" "n_neg" "sum_abs_dr" "net_dr" "run_abs_da" "run_abs_dr"]
    Lsum.(v) = splitapply(@sum, Lrun.(v), g);
end
Lsum.n_runs = splitapply(@numel, Lrun.n_seg, g);
Lsum.share_da = Lsum.sum_abs_da ./ Lsum.run_abs_da;
Lsum.share_dr = Lsum.sum_abs_dr ./ Lsum.run_abs_dr;
Lsum = removevars(Lsum, {'run_abs_da', 'run_abs_dr'});
if ~isfolder(td), mkdir(td); end
writetable(Lrun, f1);  writetable(Lsum, f2);
fprintf('ledger_local %s: %d runs, %d groups -> %s\n', folder, numel(unique(Lrun.run)), height(Lsum), td);
end

function T = one_file(file, mu)
T = table();
L = load(file);
if ~isfield(L, 'segments') || isempty(L.segments), return; end
G = L.segments;
F = L.finals;
sma = @(X) 1 ./ (2 ./ vecnorm(X(:, 1:3), 2, 2) - sum(X(:, 4:6).^2, 2) / mu);
da0 = sma(G.x0) - sma(G.xr0);  da1 = sma(G.xe) - sma(G.xre);
dr0 = vecnorm(G.x0(:, 1:3) - G.xr0(:, 1:3), 2, 2);  dr1 = vecnorm(G.xe(:, 1:3) - G.xre(:, 1:3), 2, 2);
G.d_da = da1 - da0;  G.d_dr = dr1 - dr0;
fam = string(G.family(1));
cls = family3(fam);
hs = arc_Hs(L.arc_info);
G.plain = ~(G.bridge | G.nbr | G.kink | G.kick | G.perigee);
tags = ["bridge" "nbr" "kink" "kick" "perigee" "plain"];
[g, R] = findgroups(G(:, {'config', 'delta'}));
rows = {};
for i = 1:height(R)
    m = g == i;  Gi = G(m, :);
    ra = sum(abs(Gi.d_da));  rr = sum(abs(Gi.d_dr));
    fi = F(F.config == R.config(i) & F.delta == R.delta(i), :);
    rel = NaN;  if height(fi) > 0, rel = fi.RelTol(1); end
    for t = tags
        s = Gi.(t);  x = Gi.d_da(s);  y = Gi.d_dr(s);
        rows(end + 1, :) = {sprintf('%d|%s|%d', L.arc_info.id, R.config(i), R.delta(i)), L.arc_info.id, ...
            string(L.arc_info.regime), hs, cls, fam, regexprep(R.config(i), '_loc[0-9.eE+-]+', ''), rel, R.delta(i), t, ...
            sum(s), sum(abs(x)), sum(x), sum(x > 0), sum(x < 0), sum(abs(y)), sum(y), ra, rr}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'run', 'arc_id', 'regime', 'H_s_p90', 'family', 'family_src', 'method', 'RelTol', 'delta', 'tag', ...
    'n_seg', 'sum_abs_da', 'net_da', 'n_pos', 'n_neg', 'sum_abs_dr', 'net_dr', 'run_abs_da', 'run_abs_dr'});
end
