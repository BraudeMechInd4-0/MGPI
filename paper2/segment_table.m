function G = segment_table(Lv, ev, sol, tper)
%SEGMENT_TABLE  Every accepted segment of one march_arc run, for the ledger
% (ledger_local; decided 2026-12-17, user). Logging only.
%
%   G = segment_table(Lv, ev, sol, tper)
%   Lv    march_arc's 4th output (leafI, leafN, leafX per section)
%   ev    the run's event table (t, kind: "kick" / "kink")
%   sol   the reference (refv2) the run is scored against
%   tper  perigee times of the reference ([] for arcs with e < 0.1)
% Columns: ta, tb, N, x0, xe (method state at the start / end, 1 x 6 each), xr0, xre
% (reference state there), and tags: bridge (width <= 0.05 s, a kick bridge), nbr (just
% before or after a bridge), kink (contains a band-edge crossing), kick (contains a kick,
% not a bridge), perigee (contains a perigee time). A segment can carry several tags.
Lv = Lv(~cellfun(@isempty, Lv(:)));            % steps a run never reached (it ended early)
I = cell2mat(cellfun(@(v) v.leafI, Lv(:), 'UniformOutput', false));
N = cell2mat(cellfun(@(v) v.leafN, Lv(:), 'UniformOutput', false));
X = cell2mat(cellfun(@(v) v.leafX, Lv(:), 'UniformOutput', false));
if isempty(I)
    G = table();  return
end
[~, o] = sort(I(:, 1));  I = I(o, :);  N = N(o);  X = X(o, :);
n = size(I, 1);
xr0 = ref_deval(sol, I(:, 1)')';  xre = ref_deval(sol, I(:, 2)')';
inside = @(t) arrayfun(@(i) any(t > I(i, 1) & t < I(i, 2)), (1:n)');
bridge = (I(:, 2) - I(:, 1)) <= 0.05;
nbr = false(n, 1);  ib = find(bridge);
nbr(max(ib - 1, 1)) = true;  nbr(min(ib + 1, n)) = true;  nbr(bridge) = false;
kink = inside(ev.t(ev.kind == "kink"));
kick = inside(ev.t(ev.kind == "kick")) & ~bridge;
perigee = false(n, 1);  if ~isempty(tper), perigee = inside(tper(:)); end
G = table(I(:, 1), I(:, 2), N, X(:, 1:6), X(:, 7:12), xr0, xre, bridge, nbr, kink, kick, perigee, ...
    'VariableNames', {'ta', 'tb', 'N', 'x0', 'xe', 'xr0', 'xre', 'bridge', 'nbr', 'kink', 'kick', 'perigee'});
end
