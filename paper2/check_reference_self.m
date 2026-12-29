function T = check_reference_self(n_per_regime, deltas)
%CHECK_REFERENCE_SELF  Self-convergence of reference v2 (Encke, terminal band
% edges, reference_arc_encke), per segment. The v2 counterpart of
% check_reference_self (which checked v1). Read-only on results.
%
%   T = check_reference_self()                  2 arcs per regime, delta = [4 32]
%   T = check_reference_self(n_per_regime, deltas)
%
% Same arcs as check_reference_self (arcs.mat, nrev >= 5, rng(3)). Per arc: the
% reference as every runner builds it (ode89, 1e-13, MaxStep T/4608, drag band
% edges). Per segment [ts, te]: reference_arc_encke restarted from the reference
% state at ts (arc.t_start = ts, tm = te) with MaxStep T/9216, same tolerance and
% edges; d_r = |r_fine(te) - r_ref(te)|, d_v likewise. crosses = a band-edge
% crossing of the reference inside (ts, te).
% -> paper2/results/ref_selfcheck_v2/{segments.csv, summary.csv}; refuses to overwrite.

if nargin < 1 || isempty(n_per_regime), n_per_regime = 2;      end
if nargin < 2 || isempty(deltas),       deltas = [4 32];       end
root = paper2_paths();
out = fullfile(root, 'paper2', 'results', 'ref_selfcheck_v2');
if isfolder(out), error('check_reference_self: %s exists, refusing to overwrite', out); end
S = load(fullfile(root, 'paper2', 'results', 'arcs.mat'), 'arcs');
arcs = S.arcs;  c = earthConstants();
regimes = {'LEO', 'MEO', 'GEO', 'HEO', 'hard'};
rng(3);  pick = zeros(1, 0);
for r = 1:numel(regimes)
    idx = find(strcmp({arcs.regime}, regimes{r}) & [arcs.nrev] >= 5);
    pick = [pick, idx(randperm(numel(idx), n_per_regime))]; %#ok<AGROW>
end
sub = reshape(arcs(pick), 1, []);
edges = drag_band_edges();
if isempty(gcp('nocreate')), parpool('Processes', 4); end
t0 = tic;
rows = cell(numel(sub), 1);
parfor k = 1:numel(sub)
    a = sub(k);  t1 = tic;
    ref = reference_arc_encke(a, c, 1e-13, 'ode89', a.T_orb / 4608, edges);
    tev = [];
    if isfield(ref, 'edge_events'), tev = ref.edge_events.t; end
    R = table();
    for di = 1:numel(deltas)
        [ts, te] = segments(a.T_orb, deltas(di), a.tm);
        n = numel(ts);  dr = zeros(n, 1);  dv = dr;  cr = false(n, 1);
        for s = 1:n
            x0 = ref_deval(ref, ts(s));
            b = a;  b.r0 = x0(1:3);  b.v0 = x0(4:6);  b.t_start = ts(s);  b.tm = te(s);
            fine = reference_arc_encke(b, c, 1e-13, 'ode89', a.T_orb / 9216, edges);
            xf = ref_deval(fine, te(s));  xr = ref_deval(ref, te(s));
            dr(s) = norm(xf(1:3) - xr(1:3));  dv(s) = norm(xf(4:6) - xr(4:6));
            cr(s) = any(tev > ts(s) & tev < te(s));
        end
        R = [R; table(repmat(a.id, n, 1), repmat(string(a.regime), n, 1), repmat(a.nrev, n, 1), ...
            repmat(deltas(di), n, 1), (1:n)', ts, te, cr, dr, dv, ...
            'VariableNames', {'arc_id', 'regime', 'nrev', 'delta', 'seg', 'ts', 'te', 'crosses', 'd_r', 'd_v'})]; %#ok<AGROW>
    end
    rows{k} = R;
    fprintf('%s  arc %4d %-4s nrev %2d: %d segments, max d_r %.2e km (%.0f s)\n', ...
        char(datetime('now', 'Format', 'HH:mm:ss')), a.id, a.regime, a.nrev, height(R), max(R.d_r), toc(t1));
end
T = vertcat(rows{:});
[g, Sm] = findgroups(T(:, {'regime', 'delta'}));
Sm.n_seg = splitapply(@numel, T.d_r, g);
Sm.max_d_r = splitapply(@max, T.d_r, g);
Sm.median_d_r = splitapply(@median, T.d_r, g);
Sm.n_above_3e8 = splitapply(@(x) sum(x > 3e-8), T.d_r, g);
Sm.n_cross = splitapply(@sum, T.crosses, g);
Sm.max_d_r_cross = splitapply(@(x, q) max([x(q); NaN]), T.d_r, T.crosses, g);
Sm.max_d_v = splitapply(@max, T.d_v, g);
mkdir(out);
writetable(T, fullfile(out, 'segments.csv'));
writetable(Sm, fullfile(out, 'summary.csv'));
disp(Sm);
fprintf('ref v2, Encke T/9216 vs reference T/4608, per segment: max d_r %.2e km (floor 3e-8 km); %.0f s\n', ...
    max(T.d_r), toc(t0));
end
