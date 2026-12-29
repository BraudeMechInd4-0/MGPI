function A = arc_level_sets()
%ARC_LEVEL_SETS  The Test 6 arc sets (plan v3, section 4, decided 2026-12-06). Built once
% (seed 2029) and saved to paper2/results/test6_arcs.mat; later calls load it,
% so every run and the calibration see the same sets. Never overwritten.
%
% A.held     cell array of arc structs, 300 held-out arcs, each with .family:
%            "thrust" (100: 20 per regime from arcs_thrust.mat), "oneoff" (100: 20
%            per regime from arcs.mat, with one-off burns), "hard" and "HEO" (50 each,
%            Test 0 arcs from arcs.mat, no thrust)
% A.cal_idx  indices into arcs_thrust.mat of the 400 calibration thrust arcs
% A.cal32_idx 100 of them (20 per regime) for the N = 32 calibration run
%
% One-off burns: 1 to 3 per arc, none on 25% of the arcs; length uniform in
% 1 to 10 min; 1e-7 km/s^2 along the velocity; start uniform over the arc; burns
% do not overlap. Stored as arc.burns ([t_on t_off] rows) and arc.burn_acc.
root = paper2_paths();
file = fullfile(root, 'paper2', 'results', 'test6_arcs.mat');
if isfile(file), A = load(file); return; end
rs = RandStream('mt19937ar', 'Seed', 2029);
T = load(fullfile(root, 'paper2', 'results', 'arcs_thrust.mat'), 'arcs');  T = T.arcs;
S = load(fullfile(root, 'paper2', 'results', 'arcs.mat'), 'arcs');  S = S.arcs;
regs = ["LEO" "MEO" "GEO" "HEO" "hard"];
held = {};
% thrust: 20 per regime held out, the rest for calibration
treg = string({T.regime});
hold_t = [];
for r = regs
    i = find(treg == r);
    hold_t = [hold_t, i(randperm(rs, numel(i), 20))]; %#ok<AGROW>
end
cal_idx = setdiff(1:numel(T), hold_t);
cal32 = [];
for r = regs
    i = cal_idx(treg(cal_idx) == r);
    cal32 = [cal32, i(randperm(rs, numel(i), min(20, numel(i))))]; %#ok<AGROW>
end
for i = hold_t, a = T(i); a.family = "thrust"; held{end+1} = a; end %#ok<AGROW>
% Test 0 arcs: 50 hard, 50 HEO; one-off: 20 per regime from the rest
sreg = string({S.regime});
used = [];
for r = ["hard" "HEO"]
    i = find(sreg == r);
    pick = i(randperm(rs, numel(i), 50));
    used = [used, pick]; %#ok<AGROW>
    for j = pick, a = S(j); a.family = r; held{end+1} = a; end %#ok<AGROW>
end
for r = regs
    i = setdiff(find(sreg == r), used);
    pick = i(randperm(rs, numel(i), 20));
    for j = pick
        a = S(j);  a.family = "oneoff";  a.burn_acc = 1e-7;
        nb = 0;  if rand(rs) >= 0.25, nb = randi(rs, 3); end
        B = zeros(0, 2);
        while size(B, 1) < nb
            L = 60 + 540 * rand(rs);
            t0 = (a.tm - L) * rand(rs);
            if all(t0 + L <= B(:, 1) | t0 >= B(:, 2)), B(end+1, :) = [t0, t0 + L]; end %#ok<AGROW>
        end
        a.burns = sortrows(B);
        held{end+1} = a; %#ok<AGROW>
    end
end
A = struct('held', {held}, 'cal_idx', cal_idx, 'cal32_idx', cal32, 'seed', 2029, ...
    'made', char(datetime('now')));
save(file, '-struct', 'A');
end
