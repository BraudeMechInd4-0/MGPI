function arc_suite()
%ARC_SUITE  The arcs of the new test suite (decided 2026-12-17, user;
% MGPI_1217_decisions_and_changes.md, section 1, items 9 to 12). All from arcs.mat.
%
% 1. paper2/results/arcs_long14.mat: 14-day arcs, per regime (LEO MEO GEO HEO hard):
%    - 4 natural arcs spread in hardness: arc_hardness H_s_p90, the arc nearest (in log)
%      to the quantiles 1/8, 3/8, 5/8, 7/8 of the regime's arcs with nrev >= 1;
%    - 2 thrust twins: the easiest and the hardest of those 4 with apogee thrust
%      (thrust_window, 1e-4 m/s^2, +-30 deg, as thrust_arcs);
%    - 2 random thrust arcs of arcs_thrust.mat (not the twins' sources).
%    tm = 14 days, nrev = floor(tm / T_orb). Screened as long30_arcs (ode78 1e-10,
%    stop at 100 km altitude); a natural arc is taken only if it, and for the easiest
%    and hardest its thrust twin, stays up; otherwise the next nearest arc.
%    id = 14000 + source id (natural), 15000 + source id (thrust).
% 2. paper2/results/suite_1217_natural.mat: natural arcs (no thrust, no burns),
%    random (seed 1217) from arcs.mat, none already in arc_level_sets' held set:
%    main_nat  50 each LEO, MEO, GEO (family = regime, as arc_level_sets' hard and HEO);
%    abl_nat   20 per regime (family "natural"), none in main_nat.
% Both files refuse to overwrite.
root = paper2_paths();
d = fullfile(root, 'paper2', 'results');
f1 = fullfile(d, 'arcs_long14.mat');  f2 = fullfile(d, 'suite_1217_natural.mat');
if isfile(f1) || isfile(f2), error('arc_suite: %s or %s exists, refusing to overwrite', f1, f2); end
c = earthConstants();
S = load(fullfile(d, 'arcs.mat'), 'arcs');  S = S.arcs;
T = load(fullfile(d, 'arcs_thrust.mat'), 'arcs');  T = T.arcs;
H = arc_hardness();
regs = ["LEO" "MEO" "GEO" "HEO" "hard"];
days = 14;  tm = days * 86400;
rs = RandStream('mt19937ar', 'Seed', 1217);

% ---- 1. 14-day arcs
L = {};  log_ = strings(0, 1);
for r = regs
    hr = H(H.regime == r & H.nrev >= 1 & isfinite(H.H_s_p90), :);
    lh = log10(hr.H_s_p90);
    q = quantile(lh, [1 3 5 7] / 8);
    used = [];
    for iq = 1:4
        [~, ord] = sort(abs(lh - q(iq)));
        got = false;
        for j = ord'
            id = hr.id(j);
            if ismember(id, used), continue; end
            a = S([S.id] == id);
            an = extend(a, tm, "long_natural", 14000);
            [down, hmin] = screen(an, c);
            msg = sprintf('%s natural q%d/8 source %d H_s_p90 %.2e: min alt %.0f km', r, 2 * iq - 1, id, hr.H_s_p90(j), hmin);
            if down, log_(end + 1) = msg + " -> down"; continue; end %#ok<AGROW>
            if iq == 1 || iq == 4                      % easiest, hardest: the thrust twin must stay up too
                at = a;  at.thrust = thrust_window(a.r0, a.v0, c.mu, 1e-4, 30);
                at = extend(at, tm, "long_thrust", 15000);
                [downt, hmint] = screen(at, c);
                if downt, log_(end + 1) = msg + sprintf(", twin min alt %.0f km -> twin down", hmint); continue; end %#ok<AGROW>
                at.min_alt = hmint;  at.hardness_q = 2 * iq - 1;  at.twin = true;
            end
            an.min_alt = hmin;  an.hardness_q = 2 * iq - 1;  an.twin = false;
            L{end + 1} = an; %#ok<AGROW>
            if iq == 1 || iq == 4, L{end + 1} = at; end %#ok<AGROW>
            log_(end + 1) = msg; %#ok<AGROW>
            used(end + 1) = id; %#ok<AGROW>
            got = true;  break
        end
        if ~got, error('arc_suite: no %s arc near quantile %d/8 stays up', r, 2 * iq - 1); end
    end
    % 2 random thrust arcs, not the twins' sources
    it = find(string({T.regime}) == r & ~ismember([T.id], used));
    it = it(randperm(rs, numel(it)));
    k = 0;
    for j = it
        at = extend(T(j), tm, "long_thrust", 15000);
        [down, hmin] = screen(at, c);
        msg = sprintf('%s thrust random source %d: min alt %.0f km', r, T(j).id, hmin);
        if down, log_(end + 1) = msg + " -> down"; continue; end %#ok<AGROW>
        at.min_alt = hmin;  at.hardness_q = NaN;  at.twin = false;
        L{end + 1} = at; %#ok<AGROW>
        log_(end + 1) = msg; %#ok<AGROW>
        k = k + 1;  if k == 2, break; end
    end
    if k < 2, error('arc_suite: not enough %s thrust arcs stay up', r); end
end
for i = 1:numel(L), if ~isfield(L{i}, 'thrust'), L{i}.thrust = []; end, end
fn = fieldnames(L{1});
for i = 1:numel(L), L{i} = orderfields(L{i}, fn); end
arcs = [L{:}];
info = struct('days', days, 'tm', tm, 'quantiles', [1 3 5 7] / 8, 'hardness', 'arc_hardness H_s_p90, nrev >= 1', ...
    'thrust', '1e-4 m/s^2, +-30 deg (thrust_window)', 'seed', 1217, 'log', log_, 'made', string(datetime('now')));
save(f1, 'arcs', 'info');
fprintf('%s\n', log_);
fprintf('arc_suite: %d 14-day arcs -> %s\n', numel(arcs), f1);

% ---- 2. natural arcs for main and ablation
A = arc_level_sets();
held = cellfun(@(a) a.id, A.held);
sreg = string({S.regime});
free = ~ismember([S.id], held);
main_nat = {};
for r = ["LEO" "MEO" "GEO"]
    i = find(sreg == r & free);
    for j = i(randperm(rs, numel(i), 50)), a = S(j);  a.family = r;  main_nat{end + 1} = a; end %#ok<AGROW>
end
taken = [held, cellfun(@(a) a.id, main_nat)];
abl_nat = {};
for r = regs
    i = find(sreg == r & ~ismember([S.id], taken));
    for j = i(randperm(rs, numel(i), 20)), a = S(j);  a.family = "natural";  abl_nat{end + 1} = a; end %#ok<AGROW>
end
info = struct('seed', 1217, 'main', '50 each LEO MEO GEO, not in test6 held', ...
    'ablation', '20 per regime, not in held or main_nat', 'made', string(datetime('now')));
save(f2, 'main_nat', 'abl_nat', 'info');
fprintf('arc_suite: %d main + %d ablation natural arcs -> %s\n', numel(main_nat), numel(abl_nat), f2);
end

function a = extend(a, tm, fam, base)
a.tm = tm;  a.nrev = floor(tm / a.T_orb);  a.family = fam;
a.source_id = a.id;  a.id = base + a.id;
end

function [down, hmin] = screen(a, c)
if isfield(a, 'thrust') && ~isempty(a.thrust), f = force_model_thrust(a, c); else, f = force_model(a, c); end
o = odeset('RelTol', 1e-10, 'AbsTol', 1e-10, 'Events', @(t, x) low(x, c.Re + 100));
[~, X, te] = ode78(f, [0, a.tm], [a.r0(:); a.v0(:)], o);
down = ~isempty(te);
hmin = min(vecnorm(X(:, 1:3), 2, 2)) - c.Re;
end

function [v, term, dirn] = low(x, rmin)
v = norm(x(1:3)) - rmin;  term = 1;  dirn = -1;
end
