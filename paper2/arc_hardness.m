function H = arc_hardness()
%ARC_HARDNESS  Per-arc Test 1 hardness (2026-12-17, user: pick the 14-day natural arcs
% spread in hardness): for every arc of Test 0 (paper2/results/test0v3_refv2), the
% 50th and 90th percentiles of H_s over its converged least-squares MCPI rows (H_s is
% the same for every method; as test1_values, per arc instead of per regime).
%
%   H = arc_hardness()   -> paper2/results/tables/arc_hardness/arc_hardness.csv
%                           (refuses to overwrite; loads it if it exists)
root = paper2_paths();
td = fullfile(root, 'paper2', 'results', 'tables', 'arc_hardness');
outf = fullfile(td, 'arc_hardness.csv');
if isfile(outf), H = readtable(outf, 'TextType', 'string'); return; end
fl = dir(fullfile(root, 'paper2', 'results', 'test0v3_refv2', 'arc_*.mat'));
nm = fullfile({fl.folder}, {fl.name});
id = cellfun(@(s) sscanf(s, 'arc_%d.mat'), {fl.name})';
n = numel(nm);
p50 = nan(n, 1);  p90 = nan(n, 1);  nr = zeros(n, 1);
parfor k = 1:n
    L = load(nm{k}, 'rows');
    R = L.rows;
    if isempty(R), continue; end
    m = string(R.cell) == "least-squares MCPI" & R.converged;
    nr(k) = sum(m);
    if nr(k) > 0, p50(k) = median(R.H_s(m));  p90(k) = prctile(R.H_s(m), 90); end
end
S = load(fullfile(root, 'paper2', 'results', 'arcs.mat'), 'arcs');  S = S.arcs;
[ok, j] = ismember(id, [S.id]);
assert(all(ok), 'arc_hardness: Test 0 arc not in arcs.mat');
H = table(id, string({S(j).regime})', [S(j).nrev]', nr, p50, p90, ...
    'VariableNames', {'id', 'regime', 'nrev', 'n_rows', 'H_s_p50', 'H_s_p90'});
mkdir(td);
writetable(H, outf);
fprintf('arc_hardness: %d arcs (%d with rows) -> %s\n', n, sum(nr > 0), outf);
end
