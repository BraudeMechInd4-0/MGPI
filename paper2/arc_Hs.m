function h = arc_Hs(ai)
%ARC_HS  An arc's hardness: the 90th percentile of H_s (arc_hardness.csv, from the Test 0
% rows of its natural arc; 2026-12-18, user). ai = arc_info of a run file: hard_id
% (march_set, from 2026-12-18) or, in older files, id (14xxx / 15xxx: the source id
% 14-day arcs carry). NaN if the arc is not in the table.
persistent T
if isempty(T)
    T = readtable(fullfile(paper2_paths(), 'paper2', 'results', 'tables', 'arc_hardness', 'arc_hardness.csv'));
end
if isfield(ai, 'hard_id'), id = ai.hard_id;
else
    id = ai.id;
    if id >= 14000 && id < 15000, id = id - 14000; elseif id >= 15000 && id < 16000, id = id - 15000; end
end
i = find(T.id == id, 1);
h = NaN;  if ~isempty(i), h = T.H_s_p90(i); end
end
