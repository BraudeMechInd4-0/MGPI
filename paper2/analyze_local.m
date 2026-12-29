function [pass, C, R] = analyze_local(folder)
%ANALYZE_LOCAL  Error vs cost for the runs in the local tolerance mode (run_local;
% decided 2026-12-17, user). No "met". Read-only on the run files.
%
%   [pass, C, R] = analyze_local('local_main')     (any run_local output folder)
%
% Per run (R, runs.csv): method (config without "_loc<RelTol>"), RelTol, delta, family
% (natural, thrust, oneoff; family_src = the file's own), regime, H_s_p90 (arc_Hs), nrev,
% orbits; e_end (km), ev_end (km/s), ea_end = |semi-major axis error| (km) at the arc end;
% max_e; fevals and fevals per orbit; n_below_roundoff; stop / n_nonconv (a run that ended
% on a non-converged solve, march_arc 2026-12-18); d_end, da_end: the reference's
% uncertainty |T/4608 - T/9216| at the arc end (ref_check; runs are scored against T/9216
% from 2026-12-18); at_ref_end (position), at_ref_end_a (semi-major axis): the error is
% below 10x the reference's uncertainty.
% Orbit ends (orbit_ends.csv): e_r, e_v, e_a (method minus reference), d_r, d_v, d_a at
% every orbit end and the arc end; at_ref_r = e_r <= 10 d_r, at_ref_a = e_a <= 10 d_a.
% Summary (summary.csv): per method x RelTol x delta x family x regime x nrev: n,
% median and max e_end, median max_e, median fevals per orbit, % at the reference.
% Checks (checks.csv). All of them only report (user, 2026-12-18); none stops a chain:
%   C1 errors: runs with a caught error (err); runs that ended non-converged are counted
%      on their own line (recorded, not errors)
%   C2 roundoff: steps below roundoff (target raised to the floor), counted
%   C3 growth: (a) per run, as a trend (c3a_trend, user 2026-12-17): runs with at
%      least 8 whole-orbit ends fail if the median error over the last quarter of them
%      is below the median over the first quarter; fewer than 8: "not decided" (counted,
%      not a pass); (b) per group, median e_end at the longest nrev below the shortest;
%      runs at the reference left out
%   C4 reference limit, per arc (ref_limit_by_arc.csv; not a failure of a configuration):
%      orbit ends where a run's error is below the reference's uncertainty (position or
%      semi-major axis), the uncertainty there, the runs affected
%   C5 cost: median fevals per orbit differs by more than 3x between nrev values of
%      a group (one length only: per run, cost per orbit over the first day vs the
%      last day). Ablation folders: arcs under one orbit (nrev 0) left out of C5
%      (user, 2026-12-17)
% H_s_p90 is joined per arc into runs, orbit_ends, ref_check and ref_limit_by_arc.
% -> paper2/results/tables/<folder>/{runs,orbit_ends,summary,checks,ref_limit_by_arc,
%    c3a_by_regime,checks_by_group,ref_check}.csv; refuses to overwrite.
root = paper2_paths();
src = fullfile(root, 'paper2', 'results', folder);
td = fullfile(root, 'paper2', 'results', 'tables', folder);
if isfolder(td), error('analyze_local: %s exists, refusing to overwrite', td); end
fl = dir(fullfile(src, '*_*.mat'));
fl = fl(~strcmp({fl.name}, 'sweep_arcs.mat'));
nm = fullfile({fl.folder}, {fl.name});
burn_ref = fullfile(root, 'paper2', 'results', 'ref_uncertainty_v2_burn');
Rc = cell(numel(nm), 1);  Oc = Rc;  Cc = Rc;
parfor k = 1:numel(nm)
    [Rc{k}, Oc{k}, Cc{k}] = one_file(nm{k}, burn_ref);
end
R = vertcat(Rc{:});  O = vertcat(Oc{:});  Q = vertcat(Cc{:});
fprintf('analyze_local %s: %d runs from %d arcs, %d orbit-end rows\n', folder, height(R), numel(nm), height(O));

% ---- summary
G = groupsummary(R(~R.skipped, :), {'method', 'RelTol', 'delta', 'family', 'regime', 'nrev'}, ...
    {'median', 'max'}, {'e_end', 'max_e', 'fevals_per_orbit'});
[g, H] = findgroups(R(~R.skipped, {'method', 'RelTol', 'delta', 'family', 'regime', 'nrev'}));
H.pct_at_ref = splitapply(@(x) 100 * mean(x), R.at_ref_end(~R.skipped), g);
G = join(G, H);

% ---- checks
ck = {};
Rk = R(~R.skipped, :);
bad = strlength(Rk.err) > 0;
ck(end + 1, :) = {"C1 runs with a caught error", sum(bad), detail(Rk(bad, :))};
nc = Rk.stop == "nonconverged" & ~bad;
ck(end + 1, :) = {"C1n runs ended on a non-converged solve (recorded, not errors)", sum(nc), detail(Rk(nc, :))};
bad = Rk.n_below_roundoff > 0;
ck(end + 1, :) = {"C2 runs with steps below roundoff (target raised to the floor)", sum(bad), ...
    sprintf('%d steps | %s', sum(Rk.n_below_roundoff), detail(Rk(bad, :)))};
% C3a per run, as a trend over the whole-orbit ends (c3a_trend), not at the reference
c3 = Rk(~Rk.at_ref_end, :);
bad3a = c3.c3a == "fail";
[g, C3] = findgroups(c3(:, {'regime', 'family'}));
cnt = @(f) zeros(0, 1);  if ~isempty(c3), cnt = @(f) splitapply(f, c3.c3a, g); end
C3.runs = cnt(@numel);
C3.decided = cnt(@(s) sum(s ~= "not decided"));
C3.passed = cnt(@(s) sum(s == "pass"));
C3.failed = cnt(@(s) sum(s == "fail"));
C3.not_decided = C3.runs - C3.decided;
% C3b across nrev
[g, Gn] = findgroups(Rk(~Rk.at_ref_end, {'method', 'RelTol', 'delta', 'family', 'regime', 'nrev'}));
Gn.med_e = splitapply(@median, Rk.e_end(~Rk.at_ref_end), g);
Gn.med_cpo = splitapply(@median, Rk.fevals_per_orbit(~Rk.at_ref_end), g);
[g2, Gx] = findgroups(Gn(:, {'method', 'RelTol', 'delta', 'family', 'regime'}));
Gx.n_nrev = splitapply(@numel, Gn.nrev, g2);
Gx.e_short = splitapply(@(n, e) e(n == min(n)), Gn.nrev, Gn.med_e, g2);
Gx.e_long = splitapply(@(n, e) e(n == max(n)), Gn.nrev, Gn.med_e, g2);
Gx.cpo_ratio = splitapply(@(c) max(c) / min(c), Gn.med_cpo, g2);
if contains(folder, 'ablation')   % no cost-per-orbit comparison with arcs under one orbit (user, 2026-12-17)
    Gx.cpo_ratio = splitapply(@(n, c) cpo_ratio(n, c), Gn.nrev, Gn.med_cpo, g2);
end
bad3b = Gx.n_nrev >= 2 & Gx.e_long < Gx.e_short;
ck(end + 1, :) = {"C3a error trend falling (last quarter of whole-orbit ends below the first; >= 8 ends)", sum(bad3a), ...
    sprintf('decided %d, passed %d, not decided %d | %s', sum(C3.decided), sum(C3.passed), sum(C3.not_decided), detail(c3(bad3a, :)))};
ck(end + 1, :) = {"C3b median e_end at the longest nrev below the shortest", sum(bad3b), detail_g(Gx(bad3b, :))};
% C4 reference limit, per arc: orbit ends (the arc end included) where a run's error is
% below the reference's uncertainty, in position or in semi-major axis
Lr = ref_limit(O);
ck(end + 1, :) = {"C4 reference limit (per arc, see ref_limit_by_arc.csv)", height(Lr), ...
    sprintf('%d arcs, %d orbit ends (position), %d (semi-major axis)', height(Lr), sum(Lr.n_ends_r), sum(Lr.n_ends_a))};
% C5 cost per orbit
bad5 = Gx.n_nrev >= 2 & Gx.cpo_ratio > 3;
one = startsWith(Rk.family_src, "long") & Rk.n_orbit_ends >= 3 & isfinite(Rk.cost_day_ratio);
bad5r = one & (Rk.cost_day_ratio > 3 | Rk.cost_day_ratio < 1 / 3);
ck(end + 1, :) = {"C5 fevals per orbit differ > 3x between nrev (groups); first vs last day (runs)", ...
    sum(bad5) + sum(bad5r), [detail_g(Gx(bad5, :)) sprintf(' | runs %d of %d', sum(bad5r), sum(one))]};
C = cell2table(ck, 'VariableNames', {'check', 'n_fail', 'detail'});
pass = all(C.n_fail == 0);     % reported only; nothing stops on it (2026-12-18)

mkdir(td);
writetable(R, fullfile(td, 'runs.csv'));
writetable(C3, fullfile(td, 'c3a_by_regime.csv'));
writetable(O, fullfile(td, 'orbit_ends.csv'));
writetable(G, fullfile(td, 'summary.csv'));
writetable(C, fullfile(td, 'checks.csv'));
writetable(Gx, fullfile(td, 'checks_by_group.csv'));
writetable(Lr, fullfile(td, 'ref_limit_by_arc.csv'));
if ~isempty(Q), writetable(Q, fullfile(td, 'ref_check.csv')); end
disp(C(:, {'check', 'n_fail'}));
fprintf('analyze_local %s: checks reported in %s (report only)\n', folder, fullfile(td, 'checks.csv'));
end

function [R, O, Q] = one_file(file, burn_ref)
L = load(file, 'finals', 'arc_info');
F = L.finals;  ai = L.arc_info;
W = whos('-file', file);
S = table();  if any(strcmp({W.name}, 'steps')), M = load(file, 'steps');  S = M.steps; end
hs = arc_Hs(ai);
Q = table();
rc = [];
if any(strcmp({W.name}, 'ref_check'))
    M = load(file, 'ref_check');  rc = M.ref_check;
    if ~ismember('d_a', rc.Properties.VariableNames), rc.d_a = NaN(height(rc), 1); end
    Q = addvars(rc, repmat(ai.id, height(rc), 1), repmat(family3(F.family(1)), height(rc), 1), repmat(hs, height(rc), 1), ...
        'Before', 1, 'NewVariableNames', {'arc_id', 'family', 'H_s_p90'});
end
d_end = NaN;  da_end = NaN;
if ~isempty(rc), d_end = rc.d_r(end);  da_end = rc.d_a(end);
else
    bf = fullfile(burn_ref, sprintf('burn_%05d.mat', ai.id));
    if isfile(bf), B = load(bf, 'd_end');  d_end = B.d_end; end
end
orbits = ai.tm / ai.T_orb;
n = height(F);
R = table();
R.arc_id = F.arc_id;  R.family = family3(F.family);  R.family_src = string(F.family);  R.regime = string(F.regime);
R.H_s_p90 = repmat(hs, n, 1);  R.nrev = F.nrev;
R.orbits = repmat(orbits, n, 1);
R.config = string(F.config);  R.method = regexprep(R.config, '_loc[0-9.eE+-]+', '');
R.cell = string(F.cell);  R.RelTol = F.RelTol;  R.delta = F.delta;
R.skipped = F.skipped;  R.complete = F.complete;  R.err = string(F.err);
R.stop = repmat("", n, 1);  R.n_nonconv = zeros(n, 1);
if ismember('stop', F.Properties.VariableNames), R.stop = string(F.stop);  R.n_nonconv = F.n_nonconv; end
R.e_end = F.e_final;  R.ev_end = F.ev_final;  R.ea_end = NaN(n, 1);  R.fevals = F.fevals;
R.fevals_per_orbit = F.fevals / orbits;  R.n_steps = F.n_steps;  R.n_below_roundoff = F.n_below_roundoff;
R.d_end = repmat(d_end, n, 1);  R.da_end = repmat(da_end, n, 1);
R.at_ref_end = R.e_end <= 10 * R.d_end;
R.max_e = NaN(n, 1);  R.n_orbit_ends = zeros(n, 1);  R.growth = NaN(n, 1);  R.cost_day_ratio = NaN(n, 1);
R.c3a = repmat("not decided", n, 1);
O = cell(n, 1);
tO = [];  if ~isempty(rc), tO = rc.t; end
hasa = ismember('da_chain', S.Properties.VariableNames);
for i = 1:n
    if R.skipped(i) || isempty(S), continue; end
    m = S.config == R.config(i) & S.delta == R.delta(i);
    Si = S(m, :);
    if isempty(Si), continue; end
    R.max_e(i) = max(Si.e_chain);
    if hasa && R.complete(i), R.ea_end(i) = abs(Si.da_chain(end)); end
    if isempty(tO), continue; end
    [ok, loc] = ismembertol(tO, Si.te, 1e-3, 'DataScale', 1);   % orbit ends are step ends
    k = find(ok);
    if isempty(k), continue; end
    er = Si.e_chain(loc(k));  ev = Si.ev_chain(loc(k));
    ea = NaN(numel(k), 1);  if hasa, ea = abs(Si.da_chain(loc(k))); end
    nk = numel(k);
    O{i} = table(repmat(R.arc_id(i), nk, 1), repmat(R.family(i), nk, 1), repmat(R.regime(i), nk, 1), repmat(hs, nk, 1), ...
        repmat(R.method(i), nk, 1), repmat(R.RelTol(i), nk, 1), repmat(R.delta(i), nk, 1), ...
        k(:), tO(k), er, ev, ea, rc.d_r(k), rc.d_v(k), rc.d_a(k), er <= 10 * rc.d_r(k), ea <= 10 * rc.d_a(k), ...
        'VariableNames', {'arc_id', 'family', 'regime', 'H_s_p90', 'method', 'RelTol', 'delta', 'orbit_end', 't', ...
        'e_r', 'e_v', 'e_a', 'd_r', 'd_v', 'd_a', 'at_ref_r', 'at_ref_a'});
    R.n_orbit_ends(i) = nk;
    % C3a on whole-orbit ends only (an arc end in mid-orbit is at another phase), as a
    % trend (c3a_trend; user 2026-12-17)
    nT = tO(k) / ai.T_orb;  whole = abs(nT - round(nT)) < 1e-6 & round(nT) >= 1;
    [R.c3a(i), R.growth(i)] = c3a_trend(er(whole));
    % cost per orbit over the first day vs the last day (runs of more than 3 orbits)
    if numel(k) >= 3
        T = ai.T_orb;  day = min(86400, ai.tm / 3);
        c1 = sum(Si.fevals(Si.te <= day)) / (day / T);
        c2 = sum(Si.fevals(Si.ts >= ai.tm - day)) / (day / T);
        if c1 > 0 && c2 > 0, R.cost_day_ratio(i) = c2 / c1; end
    end
end
R.at_ref_end_a = R.ea_end <= 10 * R.da_end;
O = vertcat(O{:});
if isempty(O)
    O = table('Size', [0 17], 'VariableTypes', {'double', 'string', 'string', 'double', 'string', 'double', 'double', 'double', ...
        'double', 'double', 'double', 'double', 'double', 'double', 'double', 'logical', 'logical'}, 'VariableNames', ...
        {'arc_id', 'family', 'regime', 'H_s_p90', 'method', 'RelTol', 'delta', 'orbit_end', 't', 'e_r', 'e_v', 'e_a', ...
        'd_r', 'd_v', 'd_a', 'at_ref_r', 'at_ref_a'});
end
end

function Lr = ref_limit(O)
% per arc: the orbit ends where some run's error is below the reference's uncertainty
br = O.e_r < O.d_r;  ba = O.e_a < O.d_a;
B = O(br | ba, :);  B.br = br(br | ba);  B.ba = ba(br | ba);
vn = {'arc_id', 'family', 'regime', 'H_s_p90', 'n_ends_r', 'orbit_ends_r', 'd_r_max', 'n_run_ends_r', ...
    'n_ends_a', 'orbit_ends_a', 'd_a_max', 'n_run_ends_a'};
if isempty(B)
    Lr = cell2table(cell(0, numel(vn)), 'VariableNames', vn);  return
end
[g, Lr] = findgroups(B(:, {'arc_id', 'family', 'regime', 'H_s_p90'}));
lst = @(e, b) strjoin(string(unique(e(b)))', ' ');
Lr.n_ends_r = splitapply(@(e, b) numel(unique(e(b))), B.orbit_end, B.br, g);
Lr.orbit_ends_r = splitapply(lst, B.orbit_end, B.br, g);
Lr.d_r_max = splitapply(@(d, b) max([d(b); NaN]), B.d_r, B.br, g);
Lr.n_run_ends_r = splitapply(@sum, B.br, g);
Lr.n_ends_a = splitapply(@(e, b) numel(unique(e(b))), B.orbit_end, B.ba, g);
Lr.orbit_ends_a = splitapply(lst, B.orbit_end, B.ba, g);
Lr.d_a_max = splitapply(@(d, b) max([d(b); NaN]), B.d_a, B.ba, g);
Lr.n_run_ends_a = splitapply(@sum, B.ba, g);
end

function s = detail(T)
if isempty(T), s = ""; return; end
T = T(1:min(5, height(T)), :);
s = strjoin(compose('%s arc %d %s RelTol %.0e d%d', T.family, T.arc_id, T.method, T.RelTol, T.delta), '; ');
end

function s = detail_g(T)
if isempty(T), s = ""; return; end
T = T(1:min(5, height(T)), :);
s = strjoin(compose('%s %s RelTol %.0e d%d', T.family, T.method, T.RelTol, T.delta), '; ');
end

function r = cpo_ratio(n, c)
c = c(n >= 1);
if numel(c) < 2, r = 1; else, r = max(c) / min(c); end
end
