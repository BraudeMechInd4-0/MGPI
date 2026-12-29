function W = burn_sweep_arcs()
%BURN_SWEEP_ARCS  The 900 burn-sweep arcs, saved as paper2/results/burn_sweep_refv2/
% sweep_arcs.mat (variable W), the file run_local('burn'), arc_level_tables and
% arc_level_analysis read. Refuses to overwrite.
%
% Extracted 2026-12-22 (user) from archive/run_burn_sweep.m, whose first step wrote this
% file before its own sweep (run_burn_sweep('full', '_refv2')). The arc-building
% function below is that file's sweep_arcs, unchanged, with the full grid
% (li = 1:9, ni = 1:10): 5 regimes x 2 kinds x 9 lengths x 10 start times.
% Arcs: per regime one single-orbit arc (nrev 0) of arcs.mat that is not held out
% (arc_level_sets), the one with tm closest to 0.75 T. Burns 1e-7 km/s^2 along the velocity.
%   kind "len": one burn of length L, start uniform in [0.05 tm, 0.95 tm - L]
%   kind "gap": two burns of length T/16 with an off-gap g between them
% L, g in {1 2 5 10 20 50 100 200 600} s; start times from RandStream seed 2031.
% Arc id = 10000 regime + 1000 kind + 10 (length index - 1) + start index (1..10).
root = paper2_paths();
out = fullfile(root, 'paper2', 'results', 'burn_sweep_refv2');
wf = fullfile(out, 'sweep_arcs.mat');
if isfile(wf), error('burn_sweep_arcs:exists', 'refusing to overwrite %s', wf); end
[~, W] = sweep_arcs(root, 1:9, 1:10);
if ~isfolder(out), mkdir(out); end
save(wf, 'W');
fprintf('burn_sweep_arcs: %d arcs -> %s\n', height(W), wf);
end

function [arcs, W] = sweep_arcs(root, li, ni)
S = load(fullfile(root, 'paper2', 'results', 'arcs.mat'), 'arcs');  S = S.arcs;
A = arc_level_sets();
heldid = cellfun(@(a) a.id, A.held(cellfun(@(a) a.family ~= "thrust", A.held)));
L = [1 2 5 10 20 50 100 200 600];
regs = ["LEO" "MEO" "GEO" "HEO" "hard"];
kinds = ["len" "gap"];
rs = RandStream('mt19937ar', 'Seed', 2031);
U = rand(rs, numel(regs), numel(kinds), numel(L), 10);      % fixed draws: smoke = subset of full
arcs = {};  W = table();
for r = 1:numel(regs)
    i = find(string({S.regime}) == regs(r) & [S.nrev] == 0 & ~ismember([S.id], heldid));
    [~, j] = min(abs([S(i).tm] ./ [S(i).T_orb] - 0.75));
    b = S(i(j));
    for k = 1:2
        for l = li
            for n = ni
                a = b;  a.family = "burn";  a.burn_acc = 1e-7;
                a.base_id = b.id;
                a.id = 10000 * r + 1000 * k + 10 * (l - 1) + n;
                u = U(r, k, l, n);
                if kinds(k) == "len"
                    t0 = 0.05 * a.tm + u * (0.9 * a.tm - L(l));
                    a.burns = [t0, t0 + L(l)];
                else
                    Lf = a.T_orb / 16;
                    room = a.tm - 2 * Lf - L(l) - 0.1 * a.tm;
                    t0 = 0.05 * a.tm + Lf + u * room;           % gap start
                    a.burns = [t0 - Lf, t0; t0 + L(l), t0 + L(l) + Lf];
                end
                arcs{end + 1} = a; %#ok<AGROW>
                W = [W; table(a.id, b.id, regs(r), kinds(k), L(l), n, {a.burns}, a.tm, a.T_orb, ...
                    'VariableNames', {'arc_id', 'base_id', 'regime', 'kind', 'length', 'start', 'burns', 'tm', 'T_orb'})]; %#ok<AGROW>
            end
        end
    end
end
end
