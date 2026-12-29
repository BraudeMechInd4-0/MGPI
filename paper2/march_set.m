function march_set(arcs, cfgs, cals, out, family, gate, refcheck)
%MARCH_SET  Run march_arc for every arc x configuration x delta (Test 7 drivers,
% 2026-12-07; same file layout as run_test6).
%
%   march_set(arcs, cfgs, cals, out, family)
%   march_set(arcs, cfgs, cals, out, family, gate)
%   march_set(arcs, cfgs, cals, out, family, gate, true)   also the reference check
%
% arcs    struct array or cell array of arc structs
% cfgs    configurations (amgpi_configs), each with its own .deltas
% cals    calibration for march_arc: one struct for all, or a containers.Map from the
%         cell name (cfg.cell) to its calibration struct; a config with a non-empty
%         .cal_key uses that key instead (several calibrations of one cell)
% out     output folder (absolute); one file <family>_<id>.mat per arc with tables
%         steps, events, finals, the event list and arc_info. Arcs with a file are
%         skipped (resume); an existing file is never overwritten.
% family  label for the file names and rows ("thrust", ...); if an arc has .family,
%         that is used. A run that errors is recorded in finals (complete = false,
%         err = the message) and the set goes on
% gate    optional @(cfg, arc, delta) -> true to skip that run (e.g. a tolerance that
%         is unreachable for the arc length); skipped runs get a finals row with
%         skipped = true and no steps
% refcheck  optional: true also builds the reference at MaxStep T/4608 and saves
%         ref_check, the reference's uncertainty |T/4608 - T/9216| at every orbit end and
%         the arc end: position d_r (km), velocity d_v (km/s), semi-major axis d_a (km).
%         Every run is scored against the T/9216 reference (2026-12-18, user; before:
%         T/4608, with T/9216 as the check). Default false.
% Nothing stops the set (2026-12-18, user): a failed reference, a run that throws or ends
% early is recorded in finals (err; stop = "nonconverged" is recorded, not an error) and
% printed under the arc's progress line.
if nargin < 6, gate = []; end
if nargin < 7 || isempty(refcheck), refcheck = false; end
if ~iscell(arcs), arcs = num2cell(arcs); end
if ~isfolder(out), mkdir(out); end
fname = @(a) fullfile(out, sprintf('%s_%04d.mat', famof(a, family), a.id));
todo = arcs(~cellfun(@(a) isfile(fname(a)), arcs));
fprintf('%s  march_set: %d arcs to run (%d done) x %d configurations -> %s\n', stamp(), numel(todo), ...
    numel(arcs) - numel(todo), numel(cfgs), out);
if isempty(todo), return; end
if isempty(gcp('nocreate')), parpool('Processes', 4); end
w = cellfun(@(a) a.nrev + 0.5, todo);
q = parallel.pool.DataQueue;
afterEach(q, @(m) progress(m));
progress(struct('reset', true, 'n', numel(todo), 'w', sum(w)));
parfor i = 1:numel(todo)
    a = todo{i};
    msg = one_arc(a, cfgs, cals, fname(a), famof(a, family), gate, refcheck);
    send(q, msg);
end
fprintf('%s  march_set finished -> %s\n', stamp(), out);
end

function f = famof(a, family)
if isfield(a, 'family') && strlength(string(a.family)), f = char(string(a.family)); else, f = char(string(family)); end
end

function msg = one_arc(a, cfgs, cals, file, family, gate, refcheck)
% One arc, every configuration x delta. Nothing here may stop the set (user, 2026-12-18):
% a reference that fails, a run that throws, or a run that ends early is recorded in
% finals (err, stop) and logged in the progress line; the file is saved and the set goes on.
% Reference (2026-12-18): refv2 at MaxStep T/9216, the one every run is scored against;
% with refcheck, T/4608 as its uncertainty (ref_check: d_r, d_v, d_a = |T/4608 - T/9216|).
t0 = tic;
c = earthConstants();  mu = c.mu;
sma = @(X) 1 ./ (2 ./ vecnorm(X(1:3, :), 2, 1) - sum(X(4:6, :).^2, 1) / mu);
notes = strings(0, 1);
fail = struct('e_final', NaN, 'ev_final', NaN, 'complete', false, 'fevals', 0, 'n_solves', 0, 'wall_s', 0, ...
    't_solve', 0, 't_detect', 0, 'n_steps', NaN, 'n_below_roundoff', 0, 'x_end', NaN(1, 6), ...
    'stop', "", 'stop_t', NaN, 'n_nonconv', 0, 'skipped', true, 'err', "");
info = struct('id', a.id, 'regime', string(a.regime), 'nrev', a.nrev, 'tm', a.tm, 'T_orb', a.T_orb, ...
    'hard_id', hard_id(a));
try
    [sol, f] = reference_arc_encke(a, c, 1e-13, [], a.T_orb / 9216, drag_band_edges());   % refv2, T/9216 (2026-12-18)
catch me
    Fs = {};
    for j = 1:numel(cfgs)
        for d = cfgs(j).deltas
            fin = fail;  fin.skipped = false;  fin.err = "reference: " + string(me.message);
            Fs{end + 1} = struct2table(label(fin, a, family, cfgs(j), d)); %#ok<AGROW>
        end
    end
    R = struct('finals', vertcat(Fs{:}), 'arc_info', info, 'timing', struct('ref_s', toc(t0), 'total_s', toc(t0)));
    save_file(file, R);
    msg = struct('line', sprintf('%-6s arc %4d %-4s nrev=%2d  ERROR reference: %s', family, a.id, a.regime, a.nrev, me.message), ...
        'work', a.nrev + 0.5);
    return
end
t_ref = toc(t0);
sw = [];
if isfield(sol, 's') && ~all(isnan(sol.s)), sw = sol.t1(find(diff(sol.s) ~= 0)); end
ev = table([sw(:); sol.edge_events.t(:)], [repmat("kick", numel(sw), 1); repmat("kink", height(sol.edge_events), 1)], ...
    'VariableNames', {'t', 'kind'});
setups = containers.Map();
Ss = {};  Es = {};  Fs = {};  Ks = {};  Gs = {};
tper = [];
if isfield(a, 'e') && a.e >= 0.1                    % for the ledger (2026-12-17)
    try, tper = perigee_times(sol, a); catch me, notes(end + 1) = "perigee times: " + string(me.message); end
end
for j = 1:numel(cfgs)
    cfg = cfgs(j);
    for d = cfg.deltas
        lab = @(T) addvars(T, repmat(a.id, height(T), 1), repmat(string(family), height(T), 1), ...
            repmat(string(a.regime), height(T), 1), repmat(cfg.name, height(T), 1), repmat(d, height(T), 1), ...
            'Before', 1, 'NewVariableNames', {'arc_id', 'family', 'regime', 'config', 'delta'});
        if ~isempty(gate) && gate(cfg, a, d)
            fin = fail;
        else
            try
                if isa(cals, 'containers.Map')
                    ck = char(cfg.cell);
                    if isfield(cfg, 'cal_key') && strlength(cfg.cal_key), ck = char(cfg.cal_key); end   % kink-split test
                    cal = cals(ck);
                else
                    cal = cals;
                end
                [S, E, fin, Lv, K] = march_arc(a, f, sol, ev, cfg, cal, setups, d);
                fin.skipped = false;  fin.err = "";
                Ss{end+1} = lab(S);  Es{end+1} = lab(E);  Ks{end+1} = lab(K); %#ok<AGROW>
                try                         % per-segment ledger data (logging only, 2026-12-17)
                    G = segment_table(Lv, ev, sol, tper);
                    if height(G) > 0, Gs{end+1} = lab(G); end %#ok<AGROW>
                catch me
                    notes(end + 1) = sprintf("segments %s d%d: %s", cfg.name, d, me.message); %#ok<AGROW>
                end
                % a run that ended early (2026-12-18): non-converged is recorded, not an error
                if ~fin.complete && fin.stop == "nonconverged"
                    notes(end + 1) = sprintf("NONCONVERGED %s d%d at t = %.3f s (run ended)", cfg.name, d, fin.stop_t); %#ok<AGROW>
                elseif ~fin.complete
                    why = fin.stop;  if why == "", why = "nonfinite"; end
                    fin.err = sprintf("run ended: %s at t = %.3f s", why, fin.stop_t);
                elseif ~isfinite(fin.e_final) || ~isfinite(fin.ev_final)
                    fin.err = "non-finite end error";
                end
            catch me                    % one failed run must not stop the set (2026-12-08)
                fin = fail;  fin.skipped = false;
                fin.err = string(me.message);
                if strlength(me.identifier), fin.err = string(me.identifier) + ": " + fin.err; end
            end
            if strlength(fin.err), notes(end + 1) = sprintf("ERROR %s d%d: %s", cfg.name, d, fin.err); end %#ok<AGROW>
        end
        Fs{end+1} = struct2table(label(fin, a, family, cfg, d)); %#ok<AGROW>
    end
end
R = struct('steps', vertcat(Ss{:}), 'events', vertcat(Es{:}), 'finals', vertcat(Fs{:}), 'kink_cuts', vertcat(Ks{:}), ...
    'segments', vertcat(Gs{:}), 'event_list', ev, 'arc_info', info, 'timing', struct('ref_s', t_ref, 'total_s', toc(t0)));
if refcheck
    try
        t1 = tic;
        s2 = reference_arc_encke(a, c, 1e-13, [], a.T_orb / 4608, drag_band_edges());   % the check (2026-12-18)
        to = unique([(1:floor(a.tm / a.T_orb)) * a.T_orb, a.tm])';
        X1 = ref_deval(sol, to');  X2 = ref_deval(s2, to');
        R.ref_check = table(to, vecnorm(X1(1:3, :) - X2(1:3, :), 2, 1)', vecnorm(X1(4:6, :) - X2(4:6, :), 2, 1)', ...
            abs(sma(X1) - sma(X2))', 'VariableNames', {'t', 'd_r', 'd_v', 'd_a'});
        R.timing.refcheck_s = toc(t1);
    catch me
        notes(end + 1) = "reference check: " + string(me.message);
    end
end
save_file(file, R);
line = string(sprintf('%-6s arc %4d %-4s nrev=%2d  ref %.0fs  total %.0fs', family, a.id, a.regime, a.nrev, t_ref, toc(t0)));
if ~isempty(notes), line = line + newline + strjoin("        arc " + a.id + ": " + notes, newline); end
msg = struct('line', char(line), 'work', a.nrev + 0.5);
end

function fin = label(fin, a, family, cfg, d)
fin.arc_id = a.id;  fin.family = string(family);  fin.regime = string(a.regime);  fin.nrev = a.nrev;
fin.config = cfg.name;  fin.cell = string(cfg.cell);  fin.delta = d;
fin.Nmin = min(cfg.Nset);  fin.tol_arc = NaN;  fin.reference = "v2 T/9216";   % refv2, T/9216 (2026-12-18)
if isfield(cfg, 'tol_rule') && ~isempty(cfg.tol_rule), fin.tol_arc = cfg.tol_rule.tol_arc; end
% local tolerance mode (cfg.tolmode "local", 2026-12-17): its RelTol, AbsTol_r (km), AbsTol_v (km/s)
fin.tolmode = "arc";  fin.RelTol = NaN;  fin.AbsTol_r = NaN;  fin.AbsTol_v = NaN;
if isfield(cfg, 'tolmode') && string(cfg.tolmode) == "local"
    fin.tolmode = "local";  fin.RelTol = cfg.local_tol.RelTol;
    fin.AbsTol_r = cfg.local_tol.AbsTol_r;  fin.AbsTol_v = cfg.local_tol.AbsTol_v;
end
end

function h = hard_id(a)
% the arc whose hardness (arc_hardness.csv) this arc carries: the source natural arc of a
% 14-day arc, the base arc of a burn arc, else its own id (thrust and one-off arcs keep
% the id of the natural arc they were built from)
h = a.id;
if isfield(a, 'source_id') && ~isempty(a.source_id), h = a.source_id;
elseif isfield(a, 'base_id') && ~isempty(a.base_id), h = a.base_id; end
end

function save_file(file, R)
if isfile(file), error('march_set: %s exists, refusing to overwrite', file); end
save(file, '-struct', 'R');
end

function progress(m)
persistent nd wd t0 N W
if isfield(m, 'reset'), nd = 0;  wd = 0;  t0 = tic;  N = m.n;  W = m.w;  return; end
nd = nd + 1;  wd = wd + m.work;
eta = '';
if wd < W
    eta = sprintf(', finish about %s', char(datetime(datetime('now') + seconds(toc(t0) * (W / wd - 1)), 'Format', 'eee HH:mm')));
end
fprintf('%s  %3d/%d arcs (%4.1f%% of the work)  %s%s\n', stamp(), nd, N, 100 * wd / W, m.line, eta);
end

function s = stamp()
s = char(datetime('now', 'Format', 'eee HH:mm'));
end

function tp = perigee_times(sol, a)
% perigee times of the reference: local minima of |r| on a T/2000 grid, refined (fminbnd)
h = a.T_orb / 2000;  tg = 0:h:a.tm;
X = ref_deval(sol, tg);  r = vecnorm(X(1:3, :), 2, 1);
i = find(r(2:end - 1) < r(1:end - 2) & r(2:end - 1) <= r(3:end)) + 1;
tp = zeros(numel(i), 1);
o = optimset('TolX', 1e-6);
for k = 1:numel(i)
    tp(k) = fminbnd(@(t) norm(ref_deval(sol, t, 1:3)), tg(i(k)) - h, tg(i(k)) + h, o);
end
end
