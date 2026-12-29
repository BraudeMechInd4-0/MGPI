function S = check_eps_bounds(step, file, src_name, out_name, floor_km, tname)
%CHECK_EPS_BOUNDS  Tuning-free error bounds from the coefficient sums, checked against
% the true errors (user, 2026-12-07: "no parameters tuned according to force model";
% verification only, nothing here is fitted or used to set a constant).
%
%   check_eps_bounds('run')      per arc file of the Test 6 thrust run (500 arcs, MGPI
%                                0.5 and least-squares MCPI, N = 8, 9, 12, 13, 16, 17, 24,
%                                25, all delta, node data saved) -> paper2/results/
%                                eps_check/arc_<id>.mat (resumes; never overwrites)
%   check_eps_bounds('analyze')  tables/eps_check/*.csv (refuses to overwrite)
%
% Per segment: the total acceleration at the nodes F is fitted with the method's own
% operator, c = A F (raw coefficients of P_k for MGPI 0.5, T_k for MCPI, both bounded
% by 1 on the step), m_k = |c_k| (norm over x, y, z), K = number of coefficients.
% Unseen coefficients (k >= K):
%   "extrap"  geometric continuation of the visible decay: rate from a log-linear fit
%             of the upper envelope over k = K/8..K/2 (coeff_tail's range, below the
%             aliased upper half), anchored at k = K/2; no decay -> Inf (cannot certify)
%   "meas"    the same segment solved at N = 25 (same method): its coefficients up to
%             k = 23 stand in for the unseen ones (checks the decay assumption)
%   "last"    the last 3 visible coefficients summed (no extrapolation)
% Bounds (p = half the step length, s):
%   inside the step, both methods:  2 p^2 sum_{k >= K} m_k      against e_int
%   end point, MGPI (Gauss-Lobatto, exact to degree 2N-3; the integrand (1-s) P_k has
%   degree k+1, so position errors start at k = 2N-3): 2 p^2 sum_{k >= 2N-3} m_k
%   end point, least-squares MCPI (no end-point identity): the inside bound
%                                                                against e_end
% Stage 2 (a_pert): 2 p^2 x (last 3 raw a_pert coefficients) for flag rates per label.
% Stage 3: the largest gap statistic (gap_test) per label (kink "at most 1/2" claim).
% src_name, out_name (optional, 2026-12-13): source run folder (default 'thrust') and
% output folder (default 'eps_check_v2'); 'analyze' writes tables/<out_name>.
%   check_eps_bounds('run', [], 'thrust_refv2', 'eps_check_refv2')
% floor_km, tname (optional, 2026-12-24; 'analyze' only): the floor (default 3e-8 km; the
% first stage-2 tolerance follows it, user 2026-12-24) and the tables folder name in place
% of out_name (or an absolute path), which must not exist yet.
%   check_eps_bounds('analyze', [], 'thrust_refv2', 'eps_check_refv2_500', 1e-8, 'eps_check_refv2_500_floor1e8')
S = [];
if nargin < 3 || isempty(src_name), src_name = 'thrust'; end
if nargin < 4 || isempty(out_name), out_name = 'eps_check_v2'; end   % v2: with the velocity end point
root = paper2_paths();
src = fullfile(root, 'paper2', 'results', src_name);
out = fullfile(root, 'paper2', 'results', out_name);
switch step
    case 'run'
        if ~isfolder(out), mkdir(out); end
        fl = dir(fullfile(src, 'arc_*.mat'));
        todo = fl(~arrayfun(@(f) isfile(fullfile(out, f.name)), fl));
        fprintf('%s  eps check: %d arc files to do (%d done)\n', char(datetime('now')), numel(todo), numel(fl) - numel(todo));
        if isempty(todo), return; end
        if isempty(gcp('nocreate')), parpool('Processes', 4); end
        cells = picard_methods(["MGPI0.5" "least-squares MCPI" "interpolating MCPI"]);
        names = {todo.name};  folder = todo(1).folder;
        q = parallel.pool.DataQueue;  nd = 0;  t0 = tic;
        afterEach(q, @(~) tick());
        nm = names;  od = out;                     % not shared with the nested tick()
        parfor i = 1:numel(nm)
            fo = fullfile(od, nm{i});
            if isfile(fo), send(q, 1); continue; end
            S = one_file(fullfile(folder, nm{i}), cells);
            parsave(fo, S);
            send(q, 1);
        end
        fprintf('%s  eps check done (%.1f min)\n', char(datetime('now')), toc(t0) / 60);
    case 'one'                                  % one arc file, not saved (debugging)
        S = one_file(file, picard_methods(["MGPI0.5" "least-squares MCPI" "interpolating MCPI"]));
    case 'analyze_v1'                           % the stopped position-only run (eps_check/)
        analyze(fullfile(root, 'paper2', 'results', 'eps_check'), ...
            fullfile(root, 'paper2', 'results', 'tables', 'eps_check'));
    case 'analyze'
        if nargin < 5 || isempty(floor_km), floor_km = 3e-8; end
        td = fullfile(root, 'paper2', 'results', 'tables', out_name);
        if nargin >= 6 && ~isempty(tname)
            td = fullfile(root, 'paper2', 'results', 'tables', tname);
            if contains(tname, ':'), td = tname; end
            if isfolder(td), error('check_eps_bounds:exists', 'refusing to overwrite %s', td); end
        end
        analyze(out, td, floor_km);
end

    function tick()
        nd = nd + 1;
        if mod(nd, 25) == 0 || nd == numel(names)
            el = toc(t0);
            fprintf('%s  %d/%d files, %.1f min, about %.0f min left\n', char(datetime('now')), nd, numel(names), ...
                el / 60, el / nd * (numel(names) - nd) / 60);
        end
    end
end

function parsave(f, S)
if isfile(f), return; end
save(f, 'S');
end

function S = one_file(file, cells)
L = load(file, 'nodes', 'rows', 'switches', 'edge_events');
R = L.rows;  nd = L.nodes;
sw = L.switches(:);  ed = [];
if isfield(L, 'edge_events') && ~isempty(L.edge_events), ed = L.edge_events.t(:); end
n = height(R);
[p, ext_int, ext_end, ext_vel, last_int, pert_last, smax, mx] = deal(NaN(n, 1));
mk = cell(n, 1);  lab = strings(n, 1);
stp = containers.Map();
for i = 1:n
    F = nd.F{i};
    if isempty(F) || isempty(nd.Fpert{i}), continue; end
    ci = find([cells.name] == R.cell(i), 1);
    if isempty(ci), continue; end
    Nn = R.N(i);
    key = sprintf('%d_%d', ci, Nn);
    if ~isKey(stp, key)
        mo = cells(ci).mopts;
        if isfield(mo, 'square') && mo.square   % interpolating MCPI: N coefficients on N nodes,
            mo.M = Nn;                          % as run_reference_started's cell_opts (2026-12-23)
            stp(key) = mgpi_setup(Nn + 1, mo.alpha, mo);
        else
            stp(key) = mgpi_setup(Nn, mo.alpha);
        end
    end
    s = stp(key);
    ins = sw(sw > R.ts(i) & sw < R.te(i));
    if ~isempty(ins), lab(i) = "kick";
    elseif any(ed > R.ts(i) & ed < R.te(i)), lab(i) = "kink";
    else, lab(i) = "smooth";
    end
    p(i) = (R.te(i) - R.ts(i)) / 2;
    m = vecnorm(s.A * F(:, 4:6), 2, 2);
    K = numel(m);
    mk{i} = single(m);
    mx(i) = max(m);
    last_int(i) = sum(m(max(1, K - 2):K));
    k0e = K;  k0v = K;                                        % first unseen index (0-based)
    if cells(ci).name == "MGPI0.5", k0e = 2 * Nn - 3;  k0v = 2 * Nn - 2; end
    ev = extrap(m, K, [K k0e k0v]);
    ext_int(i) = ev(1);  ext_end(i) = ev(2);  ext_vel(i) = ev(3);
    mp = vecnorm(s.A * nd.Fpert{i}, 2, 2);
    pert_last(i) = sum(mp(max(1, K - 2):K));
    if iscell(nd.tn), tn = nd.tn{i}(:); else, tn = nd.tn(i, :)'; end
    G = gap_test(tn, nd.Fpert{i});
    smax(i) = max(G.s);
end
keep = lab ~= "";
% measured unseen sums from the N = 25 solve of the same segment and method
meas_int = NaN(n, 1);  meas_end = NaN(n, 1);  meas_vel = NaN(n, 1);
key = string(R.cell) + "|" + string(R.delta) + "|" + string(R.seg);
hi = find(R.N == 25 & keep);
[tf, loc] = ismember(key, key(hi));
for i = find(keep & tf & R.N < 25)'
    mh = double(mk{hi(loc(i))});  Kh = numel(mh);             % k = 0..Kh-1
    K = numel(mk{i});
    meas_int(i) = sum(mh(K + 1:Kh));
    k0e = K;  if R.cell(i) == "MGPI0.5", k0e = 2 * R.N(i) - 3; end
    if k0e <= Kh - 4, meas_end(i) = sum(mh(k0e + 1:Kh)); end   % at least 3 measured terms
    k0v = K;  if R.cell(i) == "MGPI0.5", k0v = 2 * R.N(i) - 2; end
    if k0v <= Kh - 4, meas_vel(i) = sum(mh(k0v + 1:Kh)); end
end
% time left to the arc end after each step, and the mean motion (for the growth of a
% position error: about 3 n (t_end - t_k) per unit radial error)
tleft = NaN(n, 1);
for d = unique(R.delta)'
    md = R.delta == d;  tleft(md) = max(R.te(md)) - R.te(md);
end
aa = 6378.137 + (R.rp_alt + R.ra_alt) / 2;  nmean = sqrt(398600.4418 ./ aa.^3);
S = table(categorical(R.cell), R.N, R.delta, R.seg, categorical(lab), R.converged, R.e_end, R.ev_end, R.e_int, p, mx, ...
    ext_int, ext_end, ext_vel, meas_int, meas_end, meas_vel, last_int, pert_last, smax, tleft, nmean, ...
    'VariableNames', {'cell', 'N', 'delta', 'seg', 'label', 'conv', 'e_end', 'ev_end', 'e_int', 'p', 'max_c', ...
    'eps_ext_int', 'eps_ext_end', 'eps_ext_vel', 'eps_meas_int', 'eps_meas_end', 'eps_meas_vel', 'eps_last_int', ...
    'eps_pert_last', 'gap_max', 't_left', 'n_mean'});
S = S(keep, :);
S.arc_id = repmat(R.arc_id(1), height(S), 1);
end

function e = extrap(m, K, k0)
% geometric continuation of the visible decay beyond k = K-1 (0-based indices):
% sum_{k >= k0(j)} m_k for each first index k0(j) >= K
k = (0:K - 1)';
env = m;
for j = 1:K, env(j) = max(m(j:min(K, j + 2))); end
fl = 100 * eps * max(m);
kmin = max(1, round(K / 8));  kmax = max(kmin + 2, round(K / 2));
use = k >= kmin & k <= kmax & env > fl;
e = Inf(size(k0));
if nnz(use) >= 3
    pg = polyfit(k(use), log(env(use)), 1);
    rho = exp(pg(1));
    if rho < 1
        ka = kmax;  ma = env(ka + 1);
        e = ma * rho.^(k0 - ka) / (1 - rho);
    end
end
if all(env(k >= kmin) <= fl), e(:) = fl; end   % at the roundoff floor already
e = max(e, fl);
end

function analyze(out, td, floor_km)
if nargin < 3, floor_km = 3e-8; end
if ~isfolder(td), mkdir(td); end
fl = dir(fullfile(out, 'arc_*.mat'));
C = cell(numel(fl), 1);
bad = 0;
for k = 1:numel(fl)
    try, L = load(fullfile(fl(k).folder, fl(k).name), 'S');  C{k} = L.S;
    catch, bad = bad + 1; end                  % a file cut off when the run was stopped
end
fprintf('%d files unreadable, skipped\n', bad);
S = vertcat(C{:});
fprintf('%d segments from %d arcs\n', height(S), numel(fl));
S.b2 = 2 * S.p.^2;
% "meas" only where the N = 25 solve sees well beyond the visible coefficients
% (review 2026-12-07: N = 24 against 25 is one coefficient, from the aliased end)
S.eps_meas_int(S.N > 17) = NaN;  S.eps_meas_end(S.N > 17) = NaN;
% steps per arc and delta (same segments at every N and cell): for the per-step tolerance
[gs, ~] = findgroups(S(:, {'arc_id', 'cell', 'N', 'delta'}));
cnt = accumarray(gs, 1);  S.n_steps = cnt(gs);
rows = {};
for c = categories(S.cell)'
    for lb = ["smooth" "kink" "kick"]
        for N = unique(S.N)'
            m = S.cell == c{1} & S.label == lb & S.N == N & S.conv;
            if nnz(m) < 20, continue; end
            T = S(m, :);
            for v = ["ext" "meas" "last"]
                switch v
                    case "ext",  bi = T.b2 .* T.eps_ext_int;  be = T.b2 .* T.eps_ext_end;
                    case "meas", bi = T.b2 .* T.eps_meas_int; be = T.b2 .* T.eps_meas_end;
                    case "last", bi = T.b2 .* T.eps_last_int;
                        be = bi;  if c{1} == "MGPI0.5", be = T.b2 .* T.eps_last_int.^2 ./ T.max_c; end
                end
                rows(end + 1, :) = {string(c{1}), lb, N, v, nnz(m), ...
                    stats(T.e_end, be, floor_km), stats(T.e_int, bi, floor_km)}; %#ok<AGROW>
            end
        end
    end
end
R = cell2table(rows, 'VariableNames', {'cell', 'label', 'N', 'unseen', 'n', 'end', 'int'});
R = [R(:, 1:5), prefix(struct2table(R.end), 'end_'), prefix(struct2table(R.int), 'int_')];
put(R, 'bounds');
% decay assumption: extrapolated against measured unseen sums
m = S.conv & ~isnan(S.eps_meas_int) & isfinite(S.eps_ext_int);
[g, A] = findgroups(S(m, {'cell', 'label', 'N'}));
r = S.eps_meas_int(m) ./ S.eps_ext_int(m);
A.n = splitapply(@numel, r, g);
A.frac_meas_above_ext = splitapply(@(x) mean(x > 1), r, g);
A.median_log10_meas_over_ext = splitapply(@(x) median(log10(x)), r, g);
A.p95_log10_meas_over_ext = splitapply(@(x) prctile(log10(x), 95), r, g);
m2 = S.conv & ~isfinite(S.eps_ext_int);
[g2, B] = findgroups(S(m2, {'cell', 'label', 'N'}));
B.n_no_decay = splitapply(@numel, S.N(m2), g2);
put(A, 'decay_assumption');  put(B, 'no_decay');
% stage 2: flag rate of 2 p^2 eps_pert_last > tol, per label; harm of unflagged steps.
% "step": against the per-step share tol_k = tol_arc / n_steps (what the propagator
% uses; review 2026-12-07); "arc": against the whole-arc tolerance, for comparison.
rows = {};
for tol = [floor_km 1e-6 1e-4]          % first: the floor (3e-8 km before 2026-12-24)
    for basis = ["step" "arc"]
        tk = tol * ones(height(S), 1);
        if basis == "step", tk = tol ./ S.n_steps; end
        fl2 = S.b2 .* S.eps_pert_last > tk;
        [g, G] = findgroups(S(S.conv, {'cell', 'label', 'N'}));
        f = fl2(S.conv);  e = S.e_end(S.conv);  t = tk(S.conv);
        G.tol_arc = repmat(tol, height(G), 1);  G.against = repmat(basis, height(G), 1);
        G.n = splitapply(@numel, f, g);
        G.frac_flagged = splitapply(@mean, f, g);
        G.frac_unflagged_above_tol = splitapply(@(f, e, t) mean(~f & e > t), f, e, t, g);
        rows{end + 1} = G; %#ok<AGROW>
    end
end
put(vertcat(rows{:}), 'stage2_flags');
% stage 3: gap statistic per label
[g, G] = findgroups(S(:, {'cell', 'label', 'N'}));
G.n = splitapply(@numel, S.gap_max, g);
G.p50 = splitapply(@(x) median(x, 'omitnan'), S.gap_max, g);
G.p99 = splitapply(@(x) prctile(x, 99), S.gap_max, g);
G.frac_above_half = splitapply(@(x) mean(x > 0.5), S.gap_max, g);
G.max = splitapply(@(x) max(x), S.gap_max, g);
put(G, 'stage3_gap');

    function put(T, name)
        f = fullfile(td, [name '.csv']);
        if isfile(f), fprintf('  %s exists, not overwritten\n', f); disp(T); return; end
        writetable(T, f);  fprintf('  wrote %s (%d rows)\n', name, height(T));
    end
end

function s = stats(e, b, floor_km)
% under-prediction share (true error above the bound), among segments with the true
% error above the floor; and how far above the truth the bound sits (median, log10)
a = e > floor_km & isfinite(b) & ~isnan(b);
s = struct('n_above_floor', nnz(a), 'frac_under', mean(e(a) > b(a)), ...
    'p99_log10_true_over_bound', prctile(log10(e(a) ./ b(a)), 99), ...
    'median_log10_bound_over_true', median(log10(b(a) ./ e(a))), ...
    'frac_inf', mean(~isfinite(b)));
end

function T = prefix(T, pre)
T.Properties.VariableNames = strcat(pre, T.Properties.VariableNames);
end
