function [T, timing] = collect_results(out_dir)
%COLLECT_RESULTS  Assemble the per-arc files of a run_reference_started run.
%
%   [T, timing] = collect_results(out_dir)
%
% T is the long table (one row per arc x delta x N x segment x cell); timing is
% a table of per-arc reference and total wall times.

root = paper2_paths();
if ~(numel(out_dir) > 1 && (out_dir(2) == ':' || out_dir(1) == filesep))
    out_dir = fullfile(root, 'paper2', 'results', out_dir);
end
files = dir(fullfile(out_dir, 'arc_*.mat'));
parts = cell(numel(files), 1);
tim = zeros(numel(files), 3);
for k = 1:numel(files)
    S = load(fullfile(files(k).folder, files(k).name), 'rows', 'timing');
    parts{k} = S.rows;
    tim(k, :) = [S.rows.arc_id(1), S.timing.ref_s, S.timing.total_s];
end
T = vertcat(parts{:});
timing = array2table(tim, 'VariableNames', {'arc_id', 'ref_s', 'total_s'});
end
