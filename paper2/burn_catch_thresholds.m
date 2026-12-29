function out = burn_catch_thresholds()
%BURN_CATCH_THRESHOLDS  Burn catch thresholds (source of table T6): per regime x sweep
% kind x controller x delta x RelTol, the shortest burn length (or off gap) caught in at
% least 9 and in all 10 start times. Read-only.
%
%   out = burn_catch_thresholds()   -> paper2/results/tables/burn_catch_thresholds/
%                                     burn_catch_thresholds.csv
%
% Reads tables/weekend_1218_analysis2/p3_burn_catch.csv (arc_level_analysis: per length, the
% number of the 10 start times in which both switches lie in bridge-flagged segments).
% Columns: L_ge9, L_all10 (Inf = never), longer_all_ge9 / longer_all10 (every longer
% length also reaches the count), caught_by_length (the counts in length order).
% Refuses an existing output folder.

tb = fullfile(paper2_paths(), 'paper2', 'results', 'tables');
od = fullfile(tb, 'burn_catch_thresholds');
if isfolder(od), error('burn_catch_thresholds:exists', 'refusing to overwrite %s', od); end
T = readtable(fullfile(tb, 'weekend_1218_analysis2', 'p3_burn_catch.csv'), 'TextType', 'string');
M = ["AMGPI" "adaptive l.s. MCPI" "adaptive interp. MCPI"];
T = T(ismember(T.method, M), :);
assert(all(T.starts == 10), 'burn_catch_thresholds: expected 10 start times per row');
regs = ["LEO" "MEO" "GEO" "HEO" "hard"];  kinds = ["len" "gap"];  rts = unique(T.RelTol)';
out = table();
for r = regs, for k = kinds, for m = M, for d = [8 16], for rt = rts
    q = T(T.regime == r & T.kind == k & T.method == m & T.delta == d & abs(T.RelTol - rt) < 1e-3 * rt, :);
    q = sortrows(q, 'length');
    L9 = min([q.length(q.caught >= 9); Inf]);  L10 = min([q.length(q.caught == 10); Inf]);
    mono9 = all(q.caught(q.length >= L9) >= 9);  mono10 = all(q.caught(q.length >= L10) == 10);
    out = [out; table(r, k, m, d, rt, L9, L10, mono9, mono10, string(mat2str(q.caught')), ...
        'VariableNames', {'regime', 'kind', 'method', 'delta', 'RelTol', 'L_ge9', 'L_all10', ...
        'longer_all_ge9', 'longer_all10', 'caught_by_length'})]; %#ok<AGROW>
end, end, end, end, end
mkdir(od);
writetable(out, fullfile(od, 'burn_catch_thresholds.csv'));
fprintf('burn_catch_thresholds: %d rows; non-monotone: ge9 %d, all10 %d\n', height(out), ...
    sum(~out.longer_all_ge9), sum(~out.longer_all10));
end
