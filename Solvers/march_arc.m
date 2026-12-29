function [S, E, fin, Lv, Kcut] = march_arc(arc, f, sol, ev, cfg, cal, setups, delta)
%MARCH_ARC  Test 6 integrator (plan v3, section 4, "Test 6", decided 2026-12-06):
% chained marching over the fixed grid t_k = k T/delta, with per-step detection,
% recursive splitting, carry-forward, double-N, and N control (arms D and E).
%
%   [S, E, fin] = march_arc(arc, f, sol, ev, cfg, cal, setups, delta)
%
% arc     arc struct (T_orb, tm; x0 when sol is empty); f force model the integrator sees
% sol     reference (scoring and diagnostics only; the solver never uses it). Empty: the
%         run starts at arc.x0 and every error column is NaN (amgpi.m)
% ev      table of known events: t (absolute), kind ("kick" = switch / burn start or
%         end, "kink" = band-edge crossing); used only for logging, never by the solver
% cfg     configuration (test6_configs): name, alpha, N0, detect, pieces, maxdepth,
%         first ("split" | "doubleN"), carry, timing ("conv" | "settled"),
%         snap_level, nctl ("fixed" | "fit_km" | "fit_apc" | "end" | "E"), Nset,
%         tol (3e-8 km), eps_apc
% cal     calibration (test6_calibrate): N, thr, K_r, K_a, scale
% setups  containers.Map 'alpha_N' -> mgpi_setup
%
% S    one row per step: N at start and end, flags, solves, force evaluations (all
%      solves, discarded ones included), iterations, depth, leaves, carry use, chained
%      position error at the step end, local errors (flagged or event steps; every
%      step in D and E: e_local_whole at the starting N, e_local_split = the accepted
%      leaves replayed from the reference), criterion
%      values, wall times of solves and detector
% E    one row per accepted interval (step or piece) that holds a known event: N,
%      depth, length, event kind, flag, local error (re-solved from the reference)
% fin  final position error, totals
%
% Kick handling (Test 6 follow-up, decided 2026-12-07; cfg.kick, default "halve"):
% on a flagged step (or piece) below the maximum depth, gap_test looks for node gaps
% where a_pert jumps (statistic above cal.gap_thr of this N; local maxima only, so
% one or more jumps). If none is found, the step is halved as before. If some are:
%   "section"  cut the step at the gap middles and solve the pieces (one level);
%   "subtract" re-solve the whole step (one level) with odeMPGI's jump option,
%              t* = gap middle, J = the one-sided jump estimate, held fixed
%              ("carried") for this step and every piece of it;
%   "bisect"   as "subtract", with t* found first by bisection inside the gap (10
%              force evaluations per jump, counted; states from the node values by
%              Lagrange interpolation, which is the step's own polynomial).
%   "bisect_cut" (added 2026-12-07 after a diagnostic on 40 kick steps: a cut exactly
%              at t* leaves the end node of one piece on the wrong side of the
%              switch, error ~ J x end weight; subtraction, even with the exact t*
%              and J, stalls at 1e-7..3e-4 km; a short bridge piece gave 1e-11..3e-9)
%              bisect until the bracket is cfg.bis_width wide (default 1e-3 s, at
%              most 40 halvings, counted), then solve [ta, t*-m] and [t*+m, tb] as
%              ordinary pieces (detected, so a badly placed t* is caught there) and
%              the bridge [t*-m, t*+m] at N = cfg.bridge_N (default 8) accepted as
%              is; m = cfg.bridge (default 1e-2 s). J is not used.
% A kick-handled step stores no carry-forward pattern. Gap test and bisection use
% the settled-iterate values with timing "settled".
%
% Cost accounting: every odeMPGI solve counts iters x N force evaluations, including
% solves later discarded (a flagged whole step, a rejected N). With timing
% "settled" a flagged solve that is split counts only the iterations up to the
% settled-iterate snapshot (emulated: the solve itself runs to convergence).
% Local errors are diagnostics: their solves are not counted.

[ts, te] = segments(arc.T_orb, delta, arc.tm, 0);
ns = numel(ts);
if isempty(sol)                             % no reference (amgpi.m): start at arc.x0, errors NaN
    xr_b = NaN(ns + 1, 6);
    x = arc.x0(:)';
else
    xr_b = ref_deval(sol, [0; te]')';       % reference at 0 and at every step end
    x = xr_b(1, :);
end
Nstate = cfg.N0;
store = cell(ns, 1);
Sc = cell(ns, 1);
Lv = cell(ns, 1);      % optional 4th output: accepted pieces per step (leafI, leafN, leafJ)
Ec = {};
evt = ev.t(:);  evk = string(ev.kind(:));
kick = "halve";  if isfield(cfg, 'kick') && strlength(cfg.kick), kick = string(cfg.kick); end
nojump = struct('t', zeros(0, 1), 'J', zeros(0, 3));
bridge_m = 1e-2;  bridge_N = 8;  bis_width = 1e-3;        % "bisect_cut" settings
if isfield(cfg, 'bridge'), bridge_m = cfg.bridge; end
if isfield(cfg, 'bridge_N'), bridge_N = cfg.bridge_N; end
if isfield(cfg, 'bis_width'), bis_width = cfg.bis_width; end
refine = isfield(cfg, 'refine') && cfg.refine;              % Test 7: switch located again
refine_width = 1e-9;  if isfield(cfg, 'refine_width'), refine_width = cfg.refine_width; end
% Tuning-free method (cfg.tf; plan v3, Test 7, "Tuning-free detection and N control",
% decided 2026-12-07; test as decided 2026-12-08): no calibrated constant is used (cal
% may be empty). Header rewritten 2026-12-14 to describe the code (interval_tf,
% criterion_tf); the earlier text described the extrapolated stage-1 bound, replaced
% on 2026-12-08.
%   test (criterion_tf): eps = sum of the LAST 3 visible coefficients of the fit
%            (k = K-3..K-1), each counted above its roundoff floor 100 eps max|c|, no
%            extrapolation; for the total acceleration (eps_tot), gravity (eps_grav,
%            c = A (F - F_pert)) and a_pert (eps_pert, c = A F_pert).
%            B(eps) = (wr 2 p^2 + wv 2 p) eps / (1 - rho), wr, wv the weights to the
%            arc end (weights: position 1, velocity t_left, vis-viva drift).
%            Resolved: B(eps_tot) <= tol_k. N/2 next if the coefficients
%            k = N/2-3..N/2-1 pass the same test.
%   cause of a failure: gravity if B(eps_grav) >= B(eps_pert) -> raise N (top N:
%            halve); else a_pert -> gap test
%   gap test (find_jumps): statistic against the fixed cut-off cfg.gap_cut (1), only at
%            N >= cfg.gap_Nmin (12); a step failing below it is solved again at 2N
%            first. s > 1: kick -> bisect, cut and bridge (cut_refined, switch
%            re-located to dt <= tol_k / (2 p J), window doubled up to 6 times; bridge
%            pieces accepted untested). Otherwise: kink -> cut at t* (kink_cut).
%   Not used by this test: geo_tail (unused) and pert_tail (only the logged detector
%            score in E, via detect from accept).
%   cfg.defect: 3 extra force evaluations per accepted step check the decay assumption
tf = isfield(cfg, 'tf') && cfg.tf;
gap_cut = 1;  if isfield(cfg, 'gap_cut'), gap_cut = cfg.gap_cut; end
gap_Nmin = 12;  if isfield(cfg, 'gap_Nmin'), gap_Nmin = cfg.gap_Nmin; end
use_defect = isfield(cfg, 'defect') && cfg.defect;
use_vel = ~isfield(cfg, 'vel') || cfg.vel;          % stage 1 velocity term (tf only)
% along-track drift (tf only, 2026-12-08): the step's end-point bounds dr, dv give a
% semi-major-axis error by vis-viva, |da| <= 2 a^2 (dr / r^2 + v dv / mu), and a drift
% 1.5 n da t_left over the rest of the arc (first order, Kepler, any eccentricity)
use_growth = tf && (~isfield(cfg, 'growth') || cfg.growth);
% weighted Picard stop (tf only, cfg.wstop, 2026-12-08): see solve
use_wstop = tf && (~isfield(cfg, 'wstop') || cfg.wstop);
% Ablation switches (tf only; built 2026-12-08, user; plan v4 section 6, ablation
% parts). All default on (the method):
%   raiseN  R: a gravity failure raises N (off: halve at once)
%   lowerN  L: a step whose N/2 fit also passes gives N/2 to the next (off: never)
%   cause   C: gravity vs a_pert decides the path (off: every failure raises N; at
%              the top N, the gap test; user, 2026-12-08)
%   gaptest K: the gap test, kick cut and kink cut (off: an a_pert failure is halved)
%   rhofb      the 1/(1 - rho) factor in the test (off: 1)
use_raise = ~isfield(cfg, 'raiseN') || cfg.raiseN;
use_lower = ~isfield(cfg, 'lowerN') || cfg.lowerN;
use_cause = ~isfield(cfg, 'cause') || cfg.cause;
use_gap = ~isfield(cfg, 'gaptest') || cfg.gaptest;
use_rho = ~isfield(cfg, 'rhofb') || cfg.rhofb;
% cfg.causemode (2026-12-28, user; local tolerance only; default "" = as before): each
% part tested against the tolerance on its own (Bg, Bp = the floored last-3 estimates of
% the gravity and a_pert fits, criterion_local). A failing step goes to a_pert handling
% (gap test, cut) if Bp > 1, else to gravity handling (raise N / halve) if Bg > 1.
%   "P1g", "P1p": pass = total crit <= 1 (as before); total fails with Bg, Bp <= 1:
%                 gravity ("P1g") or a_pert ("P1p") handling
%   "P2":         pass = Bg <= 1 and Bp <= 1
cmode = "";  if isfield(cfg, 'causemode'), cmode = string(cfg.causemode); end
mu_e = 0;  if use_growth, ec_ = earthConstants();  mu_e = ec_.mu; end
warned_roff = false;                                % "tolerance below roundoff": once per run
% cfg.tolmode = "local" (tf only; decided 2026-12-17, user): a standard local
% tolerance, independent of the arc length, as ode89. cfg.local_tol = struct with
% RelTol, AbsTol_r (km), AbsTol_v (km/s). A step or piece passes if its error at its
% own end, e_r = 2 p^2 g eps_tot and e_v = 2 p g eps_tot (no arc-end weights, no
% division by the number of steps), meets e_r <= AbsTol_r + RelTol |r_end| and
% e_v <= AbsTol_v + RelTol |v_end|. Picard stop: 0.1 x the same tolerance, per
% component, relative floor 100 eps. A tolerance below the step's roundoff floor is
% raised to the floor (counted, warned once per run). Everything else unchanged; any
% other use of the bound drops the weights (kink window, bridge width, logged scores).
% Internally tol_step = 1 and crit is the largest of e_r / tol_r, e_v / tol_v.
% Default (field absent or "arc"): the arc-end rule as before.
use_local = tf && isfield(cfg, 'tolmode') && string(cfg.tolmode) == "local";
if use_local, Ltol = cfg.local_tol; end
warned_solve = false;                               % "solve failed": once per run
% A solve that fails where halving is unavailable (depth limit, or a kink window at its
% limit) ends the run there, without an error (user, 2026-12-18): stop_why = "nonconverged"
% (Picard did not converge), "nonfinite" (converged to a non-finite state) or
% "solve_error" (the solve threw); stop_t = its start time. Every later piece returns NaN at
% once, the step loop ends on the non-finite state, fin.complete = false, errors NaN.
stop_why = "";  stop_t = NaN;
mu_a = earthConstants().mu;                         % semi-major axis error per step (2026-12-18)
sma_ = @(xx) 1 / (2 / norm(xx(1:3)) - dot(xx(4:6), xx(4:6)) / mu_a);
% cfg.carryN (2026-12-08, user): the N a step ends with is carried to step k + delta
% (the same section one orbit later), as the split patterns are; a step with nothing
% carried (the first orbit) starts at cfg.N0. Off: N passes to step k + 1 as before.
carry_N = isfield(cfg, 'carryN') && cfg.carryN;
% cfg.track (tf only; decided 2026-12-08, user; plan v3, section 4, AMGPI, "Kink-window
% tracking"): instead of the halving tree (cfg.carry), step k carries to step k + delta
% a pattern built by kw_build: kink windows (up to 3: tracked, smooth pieces re-united,
% gravity cuts kept, position + drift from orbit 3) or, above 3 windows, the whole
% segmentation as it is. A step with a pattern skips the whole-step solve and solves
% the pattern's pieces; a piece next to a window that fails for a kink moves the window
% one width toward it (once per window) and the step goes on from there; other failing
% pieces are halved down to depth cfg.maxdepth counted from the whole step. A kick
% anywhere in the step: the step is done again from scratch and nothing is carried.
track = tf && isfield(cfg, 'track') && cfg.track;
w_kink = (arc.T_orb / delta) / 2^cfg.maxdepth;      % window width: one depth-maxdepth piece
ctl_stop = false;  ctl_status = "ok";  acc_pert = false;
% acc_half (2026-12-17, user): the segment just accepted also passed its N/2 test; with
% carryN, accept() records N/2 as the N this segment starts with next orbit (leafC)
acc_half = false;
% Per-segment log (2026-12-17, user; logging only, decides nothing): crit_log = the
% last test (criterion_tf / criterion_local), piece_N0 = the N the piece started at;
% accept() writes both, with the Picard stop tolerance of the accepted solve, to
% ac.leafLog -> Lv{k}.leafT (columns: leaf_cols)
crit_log = [];  piece_N0 = NaN;
leaf_cols = {'N0', 'pass', 'half', 'crit', 'e_r', 'e_v', 'tol_r0', 'tol_v0', 'tol_r', 'tol_v', ...
    'floor_r', 'floor_v', 'raised', 'pic_r1', 'pic_r2', 'pic_r3', 'pic_v1', 'pic_v2', 'pic_v3', 'pic_rel'};
% cfg.kinkcut (tf only; decided 2026-12-08, user; MGPI_kink_recursive_cut_note.md): a
% piece that fails for a kink (cause a_pert, no jump in the gap test) is cut at t*
% (kink_cut_point, gap choice "A" or "B") into two pieces, no bridge; each piece goes
% back to the test, so a piece still holding the kink is cut again on its own, denser,
% nodes. If no gap can be used, the piece is halved. Same depth limit as halving, one
% level per cut. "" : halve (as before). Every cut is logged in K.
kcut = "";  if tf && isfield(cfg, 'kinkcut') && strlength(cfg.kinkcut), kcut = string(cfg.kinkcut); end
% cfg.kinklimit (decided 2026-12-08, user): "depth" (default) counts one level per kink
% cut; "length": the limit is the smallest piece of depth-maxdepth halving, w8 = step /
% 2^maxdepth. A kink cut's pieces get their depth from their length (a piece of length
% in [w8, 2 w8) is at the limit, as with halving); a t* closer than w8 to a piece end is
% moved to w8 from that end (clamped); a kink piece shorter than 2 w8 is at the limit.
% Only kink cuts: gravity halving and kick cuts count levels as before.
klen = kcut ~= "" && isfield(cfg, 'kinklimit') && string(cfg.kinklimit) == "length";
% cfg.kinkwin (decided 2026-12-08, user): instead of one cut at t*, a window around it:
% [t_a, t* - m], [t* - m, t* + m], [t* + m, t_b], m = sqrt(tol_k / (|dg| w_v)) (|dg| the
% slope change of the chosen gap, km/s^3; w_v the step's velocity weight), so a kink
% inside the window costs about tol_k at the arc end. The window may be shorter than
% w8; it is clipped to the piece; an outer piece shorter than w8 is joined to the
% window. If the window covers the whole piece: the plain cut (clamped). The outer
% pieces go back to the test (a kink there: again). A window that fails its test is
% halved, up to cfg.maxdepth levels counted from the window; then accepted, warned,
% counted. Needs kinkcut and kinklimit "length".
kwin = klen && isfield(cfg, 'kinkwin') && cfg.kinkwin;
kcut_log = {};
% a step still failing at the depth limit warns (once per run) and is counted
% (decided 2026-12-08, user)
warned_limit = false;
% Method (Test 7, 2026-12-07): cfg.cell names a study cell ("MGPI0.5", "least-squares
% MCPI", "interpolating MCPI"); without it, cfg.alpha as before. Setups are keyed by
% the cell: '<alpha>_<N>' as before for the least-squares cells, 'sq<alpha>_<N>' for
% the square (interpolating) fit, so two cells with the same alpha never share one.
cell_alpha = cfg.alpha;  cell_square = false;
if isfield(cfg, 'cell') && strlength(cfg.cell)
    cm = picard_methods(cfg.cell).mopts;  cell_alpha = cm.alpha;
    cell_square = isfield(cm, 'square') && cm.square;
end
cell_tag = sprintf('%g', cell_alpha);  if cell_square, cell_tag = ['sq' cell_tag]; end
q_exp = 2;  if isfield(cal, 'q') && ~isempty(cal.q), q_exp = cal.q; end
% Per-step tolerance (Test 7): with cfg.tol_rule (amgpi_step_tol), the endpoint
% criterion of step k uses tol_k and the Picard stopping tolerance is tol_k times
% cfg.abstol_frac; without it, cfg.tol and cfg.AbsTol as before.
use_rule = isfield(cfg, 'tol_rule') && ~isempty(cfg.tol_rule);
tol_step = cfg.tol;  abstol_step = cfg.AbsTol;
do_diag = (~isfield(cfg, 'diag') || cfg.diag) && ~isempty(sol);   % local-error diagnostics (not counted; need the reference)
% per-step accumulators (reset each step)
ac = struct();
t_all = tic;
Ncar = NaN(ns + delta, 1);                          % N carried to step k + delta
for k = 1:ns
    if use_local
        tol_step = 1;                               % crit is already normalized
        [tol_log, ~] = loc_tol(x);                  % logged: position tolerance at the step start
    elseif use_rule
        tol_step = amgpi_step_tol(cfg.tol_rule, ns, (arc.tm - te(k)) / arc.T_orb);
        abstol_step = tol_step * cfg.abstol_frac;
    end
    if ~use_local, tol_log = tol_step; end
    ac = struct('nsolve', 0, 'fevals', 0, 'fev_disc', 0, 'iters', 0, 'depth', 0, 'leaves', 0, ...
        'hitmax', false, 'tsolve', 0, 'tdet', 0, 'leafN', zeros(0, 1), 'leafI', zeros(0, 2), ...
        'flag0', false, 'score0', NaN, 'score0_set', NaN, 'crit0', NaN, 'nfail', 0, ...
        'njump', 0, 'fev_bis', 0, 'leafJ', {{}}, 'rho0', NaN, 'critv0', NaN, 'refmiss', 0, 'defect_fail', 0, 'belowroff', 0, 'pic_dr', 0, 'pic_dv', 0, 'pic_end', 0, ...
        'leafP', false(0, 1), 'kinkI', zeros(0, 2), 'gravC', zeros(0, 1), 'nshift', 0, 'redo', false, 'nonconv', 0, ...
        'nkcut', 0, 'kcdepth', 0, 'nlimit', 0, 'limratio', NaN, 'leafC', zeros(0, 1), 'leafLog', zeros(0, numel(leaf_cols)), ...
        'pieceLog', zeros(0, 3), 'splitLog', zeros(0, 3), 'ngrav', 0, 'leafX', zeros(0, 12));   % logging only: [ta tb N] of carried pieces / halved segments
    if carry_N
        Nstate = cfg.N0;
        if ~isnan(Ncar(k)), Nstate = Ncar(k); end
    end
    Nstart = Nstate;
    hint = [];
    carry_used = false;
    pmode = "";  nwin = 0;
    if track
        used = [];
        if isstruct(store{k})
            used = store{k};  carry_used = true;  pmode = used.mode;
            cp0 = checkpoint(x);
            [xe, top_conv, okp] = run_pattern(x, ts(k), te(k), used);
            if ~okp                                 % a kick: the whole step again, from scratch
                restore(cp0);  ac.redo = true;  used = [];
                [xe, ~, top_conv] = interval(x, ts(k), te(k), 0, [], true, nojump);
            end
        else
            [xe, ~, top_conv] = interval(x, ts(k), te(k), 0, [], true, nojump);
        end
        if k + delta <= ns && stop_why == ""
            Pn = kw_build(struct('leaves', ac.leafI - ts(k), 'leafP', ac.leafP, 'kinkI', ac.kinkI, ...
                'gravC', ac.gravC, 'kick', ac.njump > 0, 'used', used, ...
                'Lnext', te(k + delta) - ts(k + delta), 'maxwin', 3));
            if isstruct(Pn)                         % each segment's N for next orbit (2026-12-17)
                Pn.segI = ac.leafI - ts(k);  Pn.segC = ac.leafC;
            end
            store{k + delta} = Pn;
            if isstruct(Pn), nwin = size(Pn.win, 1); end
        end
        pat = [];
    else
        if cfg.carry && ~isempty(store{k}), hint = store{k}; end
        [xe, pat, top_conv] = interval(x, ts(k), te(k), 0, hint, true, nojump);
    end
    if ~track && cfg.carry && iscell(pat) && k + delta <= ns
        store{k + delta} = pat;
    end
    if iscell(hint) && ac.flag0, carry_used = true; end
    e_chain = norm(xe(1:3) - xr_b(k + 1, 1:3));
    ev_chain = norm(xe(4:6) - xr_b(k + 1, 4:6));     % velocity error at the step end (2026-12-17)
    da_chain = sma_(xe) - sma_(xr_b(k + 1, :));      % semi-major axis error at the step end, signed (2026-12-18)
    % local errors: flagged steps (whole step vs its accepted leaves) and event steps
    hasev = any(evt > ts(k) & evt < te(k));
    e_whole = NaN;  e_split = NaN;  ev_split = NaN;
    if do_diag && stop_why == "" && (ac.flag0 || hasev || cfg.nctl ~= "fixed")     % D and E: every step (criterion check); none once the run has ended
        x0r = ref_deval(sol, ts(k))';
        rw = solve(x0r, ts(k), te(k), Nstart, false, nojump);
        e_whole = norm(rw.xe(1:3) - xr_b(k + 1, 1:3));
        if ac.leaves > 1 || ac.leafN(1) ~= Nstart || any(cellfun(@(j) ~isempty(j.t), ac.leafJ))
            xc = x0r;
            for q = 1:size(ac.leafI, 1)
                rq = solve(xc, ac.leafI(q, 1), ac.leafI(q, 2), ac.leafN(q), false, ac.leafJ{q});
                xc = rq.xe;
            end
            e_split = norm(xc(1:3) - xr_b(k + 1, 1:3));
            ev_split = norm(xc(4:6) - xr_b(k + 1, 4:6));
        else
            e_split = e_whole;  ev_split = norm(rw.xe(4:6) - xr_b(k + 1, 4:6));
        end
    end
    [wr_k, wv_k] = weights(xe, arc.tm - te(k));        % for the growth factor (logged)
    kinds = unique(evk(evt > ts(k) & evt < te(k)))';
    Lv{k} = struct('leafI', ac.leafI, 'leafN', ac.leafN, 'leafJ', {ac.leafJ}, 'leafC', ac.leafC, ...
        'leafT', array2table(ac.leafLog, 'VariableNames', leaf_cols), 'pieceLog', ac.pieceLog, 'splitLog', ac.splitLog, 'leafX', ac.leafX);
    Sc{k} = {k, ts(k), te(k), Nstart, Nstate, ac.flag0, ac.score0, ac.score0_set, ac.nsolve, ac.fevals, ac.fev_disc, ...
        ac.iters, ac.depth, ac.leaves, ac.hitmax, carry_used, top_conv, e_chain, e_whole, e_split, hasev, ...
        strjoin(kinds, "+"), ac.crit0, ac.nfail, ac.tsolve, ac.tdet, ac.njump, ac.fev_bis, ...
        ev_split, ac.rho0, ac.critv0, ac.refmiss, ac.defect_fail, tol_log, ac.belowroff, ac.pic_dr, ac.pic_dv, ac.pic_end, ac.nshift, ac.redo, pmode, nwin, ac.nonconv, ac.nkcut, ac.kcdepth, ac.nlimit, ac.limratio, wr_k, wv_k, ev_chain, ac.ngrav, da_chain};
    % carried to the same section next orbit (2026-12-17, user): the N for next orbit
    % (N/2 where the N/2 test passed) of its longest segment (a tie: the larger); a
    % pattern gives each segment its own (run_pattern, seg_N: longest overlap)
    if carry_N
        if isempty(ac.leafC)
            Ncar(k + delta) = Nstate;
        else
            len_ = ac.leafI(:, 2) - ac.leafI(:, 1);
            Ncar(k + delta) = max(ac.leafC(len_ == max(len_)));
        end
    end
    x = xe;
    if any(~isfinite(x))        % chain broken (non-finite state): stop this run
        Sc = Sc(1:k);
        break
    end
end
S = cell2table(vertcat(Sc{:}), 'VariableNames', {'step', 'ts', 'te', 'N_start', 'N_next', 'flag0', 'score0', ...
    'score0_settled', 'n_solves', 'fevals', 'fevals_discarded', 'iters', 'depth', 'leaves', 'hit_maxdepth', ...
    'carry_used', 'converged', 'e_chain', 'e_local_whole', 'e_local_split', 'has_event', 'event_kinds', ...
    'crit0', 'n_crit_fail', 't_solve', 't_detect', 'n_jumps', 'fevals_bisect', ...
    'ev_local_split', 'rho0', 'crit_v0', 'refine_miss', 'defect_fail', 'tol_step', 'below_roundoff', ...
    'picard_dr', 'picard_dv', 'picard_end', 'n_shift', 'pattern_redo', 'pattern_mode', 'n_windows_next', 'n_nonconverged', ...
    'n_kink_cuts', 'kink_cut_depth', 'n_depth_limit', 'depth_limit_crit_over_tol', 'w_r', 'w_v', 'ev_chain', 'n_grav_halvings', 'da_chain'});
kn = {'step', 'ta', 'tb', 'depth', 'N', 'gap', 'gap_a', 'gap_b', 't_cut', 'inside', 'n_kinks', ...
    'gap_holds_kink', 'err_s', 'step_len', 'clamped', 'win_a', 'win_b', 'm', 'dg', 'wv', 'win_kinks', ...
    'win_crit', 'win_levels'};
if isempty(kcut_log)
    Kcut = array2table(zeros(0, numel(kn)), 'VariableNames', kn);
else
    Kcut = cell2table(vertcat(kcut_log{:}), 'VariableNames', kn);
end
if isempty(Ec)
    E = table('Size', [0 9], 'VariableTypes', {'double', 'double', 'double', 'double', 'double', 'string', 'logical', 'double', 'double'}, ...
        'VariableNames', {'step', 'ta', 'tb', 'N', 'depth', 'kind', 'flag', 'score', 'e_local'});
else
    E = cell2table(vertcat(Ec{:}), 'VariableNames', {'step', 'ta', 'tb', 'N', 'depth', 'kind', 'flag', 'score', 'e_local'});
end
done = height(S) == ns;
e_fin = NaN;
ev_fin = NaN;
if done, e_fin = norm(x(1:3) - xr_b(end, 1:3));  ev_fin = norm(x(4:6) - xr_b(end, 4:6)); end
fin = struct('e_final', e_fin, 'ev_final', ev_fin, 'complete', done, 'fevals', sum(S.fevals), 'n_solves', sum(S.n_solves), ...
    'wall_s', toc(t_all), 't_solve', sum(S.t_solve), 't_detect', sum(S.t_detect), 'n_steps', ns, ...
    'n_below_roundoff', sum(S.below_roundoff), 'x_end', x(:)', ...   % end state, for rescoring (2026-12-09)
    'stop', stop_why, 'stop_t', stop_t, 'n_nonconv', sum(S.n_nonconverged));   % why the run ended early (2026-12-18)

% ======================================================================
    function [xe, pat, conv] = interval(x0, ta, tb, depth, hint, top, jumps)
        % One step or piece: solve, detect, kick handling or split, or accept (with N
        % control). jumps: known jumps carried into this interval (absolute t, J).
        if stop_why ~= "", xe = NaN(1, 6);  pat = [];  conv = false;  return; end   % the run has ended (2026-12-18)
        ac.depth = max(ac.depth, depth);
        if depth > 0 && iscell(hint) && depth < cfg.maxdepth
            [xe, pat] = split(x0, ta, tb, depth, hint, jumps);  conv = true;  return    % stored pattern
        end
        if tf
            [xe, pat, conv] = interval_tf(x0, ta, tb, depth, hint, top, jumps);  return
        end
        Nn = Nstate;
        r = solve(x0, ta, tb, Nn, true, jumps);
        [fl, sc, scs] = detect(r, Nn);
        if top, ac.flag0 = fl;  ac.score0 = sc;  ac.score0_set = scs; end
        if fl && depth == 0 && cfg.first == "doubleN"
            discard(r, Nn, false);
            r2 = solve(x0, ta, tb, 2 * Nn, true, jumps);
            [fl2, ~] = detect(r2, 2 * Nn);
            if ~fl2
                [xe, conv] = accept(r2, 2 * Nn, ta, tb, depth, false, x0, jumps);  pat = [];  return
            end
            discard(r2, 2 * Nn, false);
            [xe, pat] = split(x0, ta, tb, depth, [], jumps);  conv = true;  return
        end
        if tf && fl && Nn < gap_Nmin && depth < cfg.maxdepth
            % the gap test separates kicks from kinks only from N = gap_Nmin: solve again at 2N
            discard(r, Nn, true);
            Nn = 2 * Nn;
            r = solve(x0, ta, tb, Nn, true, jumps);
            [fl, ~] = detect(r, Nn);
            if ~fl, Nstate = Nn; end
        end
        if fl && depth < cfg.maxdepth && kick ~= "halve"
            found = find_jumps(r, Nn, ta, tb);
            if ~isempty(found.t)
                discard(r, Nn, true);
                ac.njump = ac.njump + numel(found.t);
                pat = [];  conv = true;
                if kick == "section"
                    ecut = [ta; sort(found.t(:)); tb];  xs = x0;
                    for jc = 1:numel(ecut) - 1
                        xs = interval(xs, ecut(jc), ecut(jc + 1), depth + 1, [], false, jumps);
                    end
                    xe = xs;
                elseif kick == "bisect_cut"
                    found = bisect_jumps(found, r, ta, tb, jumps);
                    [tjs, ord] = sort(found.t(:));
                    [xe, conv] = cut_bridges(x0, ta, tb, depth, tjs, jumps, vecnorm(found.J(ord, :), 2, 2));
                else
                    if kick == "bisect", found = bisect_jumps(found, r, ta, tb, jumps); end
                    jall = struct('t', [jumps.t; found.t(:)], 'J', [jumps.J; found.J]);
                    [xe, ~, conv] = interval(x0, ta, tb, depth + 1, [], false, jall);
                end
                return
            end
        end
        if fl && depth < cfg.maxdepth
            discard(r, Nn, true);
            h = [];  if iscell(hint), h = hint; end
            [xe, pat] = split(x0, ta, tb, depth, h, jumps);  conv = true;  return
        end
        if fl, ac.hitmax = true; end
        % N control on unflagged intervals (D and E); criteria assume a smooth force
        if ~fl && cfg.nctl ~= "fixed"
            [pass, pass_half, crit] = criterion(r, Nn, ta, tb);
            if top, ac.crit0 = crit; end
            if cfg.nctl == "E"
                if ~pass
                    ac.nfail = ac.nfail + 1;
                    if Nn < 16
                        discard(r, Nn, false);
                        Nn = 16;  Nstate = 16;
                        r = solve(x0, ta, tb, Nn, true, jumps);
                        [fl, ~] = detect(r, Nn);
                        [pass, pass_half] = criterion(r, Nn, ta, tb);
                    end
                    if (~pass || fl) && depth < cfg.maxdepth
                        discard(r, Nn, false);
                        [xe, pat] = split(x0, ta, tb, depth, [], jumps);  conv = true;  return
                    end
                end
                if pass && pass_half && Nn > 8, Nstate = 8; end
            else                                   % D: double on failure, halve on margin
                while ~pass && Nn < max(cfg.Nset)
                    ac.nfail = ac.nfail + 1;
                    discard(r, Nn, false);
                    Nn = 2 * Nn;
                    r = solve(x0, ta, tb, Nn, true, jumps);
                    [fl, ~] = detect(r, Nn);
                    if fl && depth < cfg.maxdepth  % doubling revealed a flag: split
                        discard(r, Nn, false);
                        Nstate = Nn;
                        [xe, pat] = split(x0, ta, tb, depth, [], jumps);  conv = true;  return
                    end
                    [pass, pass_half] = criterion(r, Nn, ta, tb);
                end
                if tf && ~pass && depth < cfg.maxdepth   % not certified at the top N: split
                    discard(r, Nn, false);
                    Nstate = Nn;
                    [xe, pat] = split(x0, ta, tb, depth, [], jumps);  conv = true;  return
                end
                Nstate = Nn;
                if pass && pass_half && Nn > min(cfg.Nset), Nstate = Nn / 2; end
            end
        end
        [xe, conv] = accept(r, Nn, ta, tb, depth, fl, x0, jumps);
        pat = [];
    end

    function [xe, pat, conv] = interval_tf(x0, ta, tb, depth, hint, top, jumps)
        % Tuning-free AMGPI (decided 2026-12-08, user): one test, one threshold.
        %   resolved:     the end-point bound from the TOTAL coefficients (the last 3
        %                 visible ones, no extrapolation; position 2 p^2, velocity 2 p,
        %                 carried to the arc end by the velocity and drift weights),
        %                 above the roundoff floor, <= tol_k (criterion_tf).
        %                 N/2 passes too -> N/2 on the next step.
        %   problematic:  the larger of the two tails (same bound, c_grav = A (F - F_pert)
        %                 against c_pert = A F_pert; threshold 1) is the cause:
        %     gravity ->  raise N (top N: halve the step)
        %     a_pert  ->  gap test (cut-off 1; from N = gap_Nmin, below it solve again at
        %                 2N first): s > 1 kick -> bisect, cut at the switch;
        %                 s <= 1 kink -> halve the step
        % A kick's tail does not decay: its bound is Inf, so the step is problematic.
        % cfg.track: the pieces are logged for kw_build (kink-failed pieces, gravity
        % cuts, the perturbation signal of accepted pieces); with ctl_stop (set by
        % run_pattern for this call only) a kink or a kick returns ctl_status
        % instead of halving or cutting.
        stop_here = ctl_stop;  ctl_stop = false;
        t0k = ts(k);
        Nn = Nstate;
        n0 = Nn;                                    % logged: the N this piece started at
        r = solve(x0, ta, tb, Nn, true, jumps);
        first = true;
        while true
            if isempty(r.F) || ~r.conv || ~all(isfinite(r.xe))
                % no usable solve (decided 2026-12-08, user; it was accepted as is, which
                % put NaN into the state on HEO 1715): halve the step like a failed test,
                % the cut carried like a gravity cut; at the depth limit, stop the arc
                ac.nonconv = ac.nonconv + 1;
                if depth < cfg.maxdepth
                    discard(r, Nn, false);
                    Nstate = Nn;
                    eg = linspace(ta, tb, cfg.pieces + 1);
                    ac.gravC = [ac.gravC; eg(2:end - 1)' - t0k];
                    [xe, pat] = split(x0, ta, tb, depth, [], jumps);  conv = true;  return
                end
                end_run(r, ta);                     % no halving left: the run ends here (2026-12-18)
                xe = NaN(1, 6);  pat = [];  conv = false;  return
            end
            [pass, pass_half, crit, flb, Bg, Bp] = criterion_tf(r, Nn, ta, tb, skey(Nn));
            if top && first
                ac.flag0 = ~pass;  ac.crit0 = crit;
                ac.score0 = log10(max(crit, 1e-300) / tol_step);         % > 0: problematic
                ac.score0_set = log10(max(Bp, 1e-300) / max(Bg, 1e-300));  % > 0: a_pert is the cause
                first = false;
            end
            if pass
                Nstate = Nn;
                % N/2 next (2026-12-17, user): with carryN only the same segment next orbit
                % gets N/2 (accept -> leafC); the next segment keeps its own N. Without
                % carryN (_noCarryN) the old rule: N/2 to the next segment.
                acc_half = use_lower && pass_half && Nn / 2 >= min(cfg.Nset);
                if ~carry_N && acc_half, Nstate = Nn / 2; end
                acc_pert = Bp > Bg;
                break
            end
            ispert = Bp > Bg;
            if cmode ~= ""                          % cfg.causemode (2026-12-28)
                if Bp > 1, ispert = true; elseif Bg > 1, ispert = false; else, ispert = cmode == "P1p"; end
            end
            if ~use_cause, ispert = Nn >= max(cfg.Nset); end   % C off: raise N first
            % the depth limit stops halving only: a gravity failure below the top N
            % still raises N first (section 4; fixed 2026-12-08)
            if depth >= cfg.maxdepth && (ispert || ~use_raise || Nn >= max(cfg.Nset))   % cannot split further: accept
                Nstate = Nn;
                note_limit(ta, tb, crit);
                acc_pert = Bp > Bg;
                if Bp > Bg, ac.kinkI(end + 1, :) = [ta tb] - t0k; end
                break
            end
            ac.nfail = ac.nfail + 1;
            if ispert                               % a_pert: not smooth
                if ~use_gap                         % K off: halve, no gap test
                    discard(r, Nn, false);  Nstate = Nn;
                    if stop_here
                        ctl_status = "kink";  xe = NaN(1, 6);  pat = [];  conv = false;  return
                    end
                    ac.kinkI(end + 1, :) = [ta tb] - t0k;
                    h = [];  if iscell(hint), h = hint; end
                    [xe, pat] = split(x0, ta, tb, depth, h, jumps);  conv = true;  return
                end
                if Nn < gap_Nmin                    % gap test only from gap_Nmin
                    discard(r, Nn, false);
                    Nn = 2 * Nn;
                    r = solve(x0, ta, tb, Nn, true, jumps);
                    continue
                end
                found = find_jumps(r, Nn, ta, tb);
                discard(r, Nn, false);
                Nstate = Nn;
                if ~isempty(found.t) && stop_here   % kick inside a carried pattern: report it
                    ac.njump = ac.njump + numel(found.t);
                    ctl_status = "kick";  xe = NaN(1, 6);  pat = [];  conv = false;  return
                end
                if ~isempty(found.t)                % kick: cut at the switch
                    ac.njump = ac.njump + numel(found.t);
                    found = bisect_jumps(found, r, ta, tb, jumps);
                    [tjs, ord] = sort(found.t(:));
                    [xe, conv] = cut_bridges(x0, ta, tb, depth, tjs, jumps, vecnorm(found.J(ord, :), 2, 2));
                    pat = [];  return
                end
                if stop_here                        % kink next to a window: the caller moves it
                    ctl_status = "kink";  xe = NaN(1, 6);  pat = [];  conv = false;  return
                end
                ac.kinkI(end + 1, :) = [ta tb] - t0k;
                if klen && (tb - ta) < 2 * w8() * (1 - 1e-9)     % length limit: accept as at the limit
                    ac.fev_disc = ac.fev_disc - r.iters * Nn;     % (the solve is used after all)
                    note_limit(ta, tb, crit);
                    acc_pert = true;
                    break
                end
                if kcut ~= ""                       % kink: cut at t*, each piece tested again
                    [tc, li, dgk] = kink_cut(r, Nn, ta, tb, depth, ~kwin);
                    if isfinite(tc) && kwin
                        if use_local                                % local: dv = |dg| m^2 <= tol_v
                            [~, tv_] = loc_tol(r.xe);  wv_ = NaN;
                            mw = sqrt(tv_ / dgk);
                        else
                            [~, wv_] = weights(r, arc.tm - tb);
                            mw = sqrt(tol_step / (dgk * wv_));      % Inf if dgk or wv_ is 0
                        end
                        wa = max(ta, tc - mw);  wb = min(tb, tc + mw);
                        if wa - ta < w8(), wa = ta; end
                        if tb - wb < w8(), wb = tb; end
                        kt = evt(evk == "kink");
                        kcut_log{li}(16:21) = {wa, wb, mw, dgk, wv_, sum(kt > wa & kt < wb)};
                        if wa > ta || wb < tb
                            ac.nkcut = ac.nkcut + 1;  ac.kcdepth = max(ac.kcdepth, depth + 1);
                            xs = x0;  cv = true;
                            if wa > ta
                                [xs, ~, c0] = interval(xs, ta, wa, len_depth(wa - ta), [], false, jumps);  cv = cv && c0;
                            end
                            [xs, c0] = window_piece(xs, wa, wb, 0, jumps, li);  cv = cv && c0;
                            if wb < tb
                                [xs, ~, c0] = interval(xs, wb, tb, len_depth(tb - wb), [], false, jumps);  cv = cv && c0;
                            end
                            xe = xs;  conv = cv;  pat = [];  return
                        end
                        tq = min(max(tc, ta + w8()), tb - w8());     % window covers the piece: plain cut
                        kcut_log{li}{15} = double(tq ~= tc);  kcut_log{li}{9} = tq;  tc = tq;
                    end
                    if isfinite(tc)
                        ac.nkcut = ac.nkcut + 1;
                        d1 = depth + 1;  d2 = depth + 1;
                        if klen, d1 = len_depth(tc - ta);  d2 = len_depth(tb - tc); end
                        ac.kcdepth = max([ac.kcdepth, d1, d2]);
                        [xa, ~, c1] = interval(x0, ta, tc, d1, [], false, jumps);
                        [xe, ~, c2] = interval(xa, tc, tb, d2, [], false, jumps);
                        conv = c1 && c2;  pat = [];  return
                    end
                end
                h = [];  if iscell(hint), h = hint; end                 % kink: halve
                [xe, pat] = split(x0, ta, tb, depth, h, jumps);  conv = true;  return
            end
            % gravity: raise N; at the top N, halve the step
            discard(r, Nn, false);
            if use_raise && Nn < max(cfg.Nset)
                Nn = 2 * Nn;
                r = solve(x0, ta, tb, Nn, true, jumps);
                continue
            end
            Nstate = Nn;
            eg = linspace(ta, tb, cfg.pieces + 1);
            ac.gravC = [ac.gravC; eg(2:end - 1)' - t0k];
            ac.ngrav = ac.ngrav + 1;                % logging only: a gravity halving (2026-12-17)
            [xe, pat] = split(x0, ta, tb, depth, [], jumps);  conv = true;  return
        end
        piece_N0 = n0;
        [xe, conv] = accept(r, Nn, ta, tb, depth, false, x0, jumps);
        pat = [];
    end

    function [xe, pat] = split(x0, ta, tb, depth, hint, jumps)
        P = cfg.pieces;  if iscell(hint), P = numel(hint); end
        e = linspace(ta, tb, P + 1);
        xc = x0;  pat = cell(1, P);
        Np = Nstate;                                % the N of the segment being split
        ac.splitLog(end + 1, :) = [ta tb Np];       % logging only
        for j = 1:P
            hj = [];  if iscell(hint), hj = hint{j}; end
            if tf && carry_N, Nstate = Np; end      % each piece starts at it, not at its sibling's (2026-12-17)
            [xc, pat{j}] = interval(xc, e(j), e(j + 1), depth + 1, hj, false, jumps);
        end
        xe = xc;
    end

    function [xe, conv, ok] = run_pattern(x0, ta, tb, P)
        % cfg.track: solve the carried pattern's pieces in order (no whole-step solve).
        % ok = false: a kick was found (the caller does the step again from scratch).
        ok = true;  conv = true;  xe = NaN(1, 6);
        win = P.win;  shifted = false(size(win, 1), 1);
        Pc = P;
        [pc, pw] = kw_layout(Pc, tb - ta);
        cps = {};
        xs = x0;  i = 1;
        while i <= size(pc, 1)
            cps{i} = checkpoint(xs); %#ok<AGROW>
            a = ta + pc(i, 1);  b = ta + pc(i, 2);
            dep = eff_depth(b - a);
            % a smooth piece next to a window not moved yet (track only): on a kink,
            % the window moves one width toward it; with two such windows, the one
            % whose drift points into this piece (else the next one)
            j = 0;  dir = 0;
            if P.mode == "track" && pw(i) == 0 && (b - a) > w_kink * (1 + 1e-9)
                jn = 0;  jp = 0;
                if i < size(pc, 1) && pw(i + 1) > 0 && ~shifted(pw(i + 1)), jn = pw(i + 1); end
                if i > 1 && pw(i - 1) > 0 && ~shifted(pw(i - 1)), jp = pw(i - 1); end
                if jp > 0 && (jn == 0 || Pc.drift(jp) > 0), j = jp;  dir = 1;
                elseif jn > 0, j = jn;  dir = -1; end
            end
            nj = ac.njump;
            if j > 0, ctl_stop = true;  ctl_status = "ok"; end
            if carry_N && isfield(P, 'segC')        % its own N (2026-12-17)
                Nstate = seg_N(P, pc(i, :));
                ac.pieceLog(end + 1, :) = [a b Nstate];   % logging only
            end
            [xn, ~, cp_] = interval(xs, a, b, dep, [], false, nojump);
            ctl_stop = false;
            if ac.njump > nj, ok = false;  return; end
            if j > 0 && ctl_status == "kink"
                shifted(j) = true;  ac.nshift = ac.nshift + 1;
                win(j, :) = win(j, :) + dir * w_kink;
                Pc.win = win;
                [pc, pw] = kw_layout(Pc, tb - ta);
                if dir < 0
                    rs = i;                         % this piece, now shorter
                else
                    rs = max(1, find(pw == j, 1) - 1);   % the piece before the window, now longer
                end
                restore(cps{rs});  xs = cps{rs}.x;  i = rs;
                continue
            end
            conv = conv && cp_;  xs = xn;  i = i + 1;
        end
        xe = xs;
    end

    function [tc, li, dgk] = kink_cut(r, Nn, ta, tb, depth, doclamp)
        % t* for the kink cut (kink_cut_point) on this piece's nodes, logged with the
        % reference's band-edge crossings in the piece (all cuts tried are logged);
        % li: the log row; dgk: the slope change (km/s^3)
        tc = NaN;  li = 0;  dgk = NaN;
        if isempty(r.Fpert), return; end
        [tn, Fp] = node_values(r, Nn, ta, tb);
        G = gap_test(tn, Fp);
        [tc, jg, ins, dgk] = kink_cut_point(G, kcut, gap_cut);
        if ~isfinite(tc) || tc <= ta || tc >= tb, tc = NaN;  return; end
        clamped = 0;
        if klen && doclamp                          % no piece shorter than w8
            tq = min(max(tc, ta + w8()), tb - w8());
            clamped = double(tq ~= tc);  tc = tq;
        end
        kt = evt(evk == "kink");  kin = kt(kt > ta & kt < tb);
        hit = any(kin >= G.ta(jg) & kin <= G.tb(jg));
        e = NaN;  if ~isempty(kin), e = min(abs(kin - tc)); end
        kcut_log{end + 1} = {k, ta, tb, depth, Nn, jg, G.ta(jg), G.tb(jg), tc, double(ins), numel(kin), double(hit), e, te(k) - ts(k), clamped, ...
            NaN, NaN, NaN, dgk, NaN, NaN, NaN, NaN};
        li = numel(kcut_log);
    end

    function [xe, conv] = window_piece(x0, wa, wb, lvl, jumps, li)
        % cfg.kinkwin: the window around t* (or a half of a failed one): solve, test;
        % failing: halve, up to cfg.maxdepth levels counted from the window; at the
        % limit: accept, warn, count. Logs the first test value and the levels used.
        Nn = Nstate;
        r = solve(x0, wa, wb, Nn, true, jumps);
        okr = ~(isempty(r.F) || ~r.conv || ~all(isfinite(r.xe)));
        pass = false;  crit = Inf;  Bg = 0;  Bp = 1;
        if okr, [pass, ~, crit, ~, Bg, Bp] = criterion_tf(r, Nn, wa, wb, skey(Nn)); end
        if lvl == 0, kcut_log{li}{22} = crit / tol_step; end
        kcut_log{li}{23} = max(kcut_log{li}{23}, lvl);
        if ~pass && lvl < cfg.maxdepth
            discard(r, Nn, false);
            if ~okr, ac.nonconv = ac.nonconv + 1; end
            ac.kinkI(end + 1, :) = [wa wb] - ts(k);
            wm = (wa + wb) / 2;
            [xm, c1] = window_piece(x0, wa, wm, lvl + 1, jumps, li);
            [xe, c2] = window_piece(xm, wm, wb, lvl + 1, jumps, li);
            conv = c1 && c2;  return
        end
        if ~okr                                     % no halving left: the run ends here (2026-12-18)
            end_run(r, wa);  xe = NaN(1, 6);  conv = false;  return
        end
        if ~pass
            note_limit(wa, wb, crit);
            if Bp > Bg, ac.kinkI(end + 1, :) = [wa wb] - ts(k); end
        end
        acc_pert = Bp > Bg;
        piece_N0 = Nn;
        [xe, conv] = accept(r, Nn, wa, wb, lvl, false, x0, jumps);
    end

    function Nv = seg_N(P, piece)
        % N for a pattern piece next orbit (2026-12-17, user): the carried N (leafC) of
        % last orbit's segment that overlaps it the longest (relative times; a tie: the
        % larger N); none: the section's carried N
        ol = min(P.segI(:, 2), piece(2)) - max(P.segI(:, 1), piece(1));
        Nv = cfg.N0;
        if ~isnan(Ncar(k)), Nv = Ncar(k); end
        if any(ol > 0)
            j = find(ol == max(ol));
            Nv = max(P.segC(j));
        end
    end

    function w = w8()
        % the smallest piece of depth-maxdepth halving of this step (cfg.kinklimit "length")
        w = (te(k) - ts(k)) / 2^cfg.maxdepth;
    end

    function d = len_depth(len)
        % depth of a kink-cut piece from its length: [w8, 2 w8) -> maxdepth (at the
        % limit), [2 w8, 4 w8) -> maxdepth - 1, ..., the whole step -> 0 (as halving)
        d = cfg.maxdepth - floor(log2(len / w8()) + 1e-9);
        d = min(cfg.maxdepth, max(0, d));
    end

    function end_run(r, ta)
        % a failed solve with no halving left: end the run here (2026-12-18, user)
        if isempty(r.F), stop_why = "solve_error";
        elseif ~r.conv, stop_why = "nonconverged";
        else, stop_why = "nonfinite"; end
        stop_t = ta;
    end

    function note_limit(ta, tb, crit)
        % a piece accepted at the limit while still failing: warn once per run, count
        ac.hitmax = true;
        ac.nlimit = ac.nlimit + 1;  ac.limratio = max(ac.limratio, crit / tol_step);
        if ~warned_limit
            warning('march_arc:depthLimit', ['a piece still fails at the depth limit %d: arc %d, %s, ' ...
                'delta %d, [%.3f %.3f] s, test / tol_k = %.3g (warned once per run, counted per step)'], ...
                cfg.maxdepth, arc.id, cfg.name, delta, ta, tb, crit / tol_step);
            warned_limit = true;
        end
    end

    function d = eff_depth(len)
        % depth of a piece of this length, counted from the whole step: it may be
        % halved until it is one depth-maxdepth piece (w_kink) long
        allowed = max(0, ceil(log2(len / w_kink) - 1e-9));
        d = max(0, cfg.maxdepth - allowed);
    end

    function cp = checkpoint(xs)
        cp = struct('ac', ac, 'nEc', numel(Ec), 'Nstate', Nstate, 'x', xs);
    end

    function restore(cp)
        % back to a checkpoint: what was accepted since is undone; what it cost stays
        % counted, as discarded
        cur = ac;
        ac = cp.ac;
        for fn_ = ["nsolve" "fevals" "iters" "tsolve" "tdet" "fev_bis" "nfail" "belowroff" "nshift" "nonconv"]
            ac.(fn_) = cur.(fn_);
        end
        ac.fev_disc = cp.ac.fev_disc + (cur.fevals - cp.ac.fevals);
        ac.depth = max(ac.depth, cur.depth);  ac.kcdepth = max(ac.kcdepth, cur.kcdepth);
        ac.nkcut = cur.nkcut;
        Ec = Ec(1:cp.nEc);
        Nstate = cp.Nstate;
    end

    function [xe, conv] = accept(r, Nn, ta, tb, depth, fl, x0, jumps)
        xe = r.xe;  conv = r.conv;
        ac.leaves = ac.leaves + 1;
        if tf && all(isfinite(r.dlast))             % last Picard correction, carried to the arc end
            ac.pic_dr = max(ac.pic_dr, r.dlast(1));  ac.pic_dv = max(ac.pic_dv, r.dlast(2));
            if use_local                            % local: largest correction / its tolerance
                [tr_, tv_] = loc_tol(r.xe);
                ac.pic_end = max(ac.pic_end, max(r.dlast(1) / tr_, r.dlast(2) / tv_));
            else
                [wr_, wv_] = weights(r, arc.tm - tb);
                ac.pic_end = ac.pic_end + wr_ * r.dlast(1) + wv_ * r.dlast(2);
            end
        end
        ac.leafN(end + 1, 1) = Nn;  ac.leafI(end + 1, :) = [ta tb];
        ac.leafX(end + 1, :) = [x0(:)' xe(:)'];       % logging only: start and end state (2026-12-17)
        ac.leafP(end + 1, 1) = acc_pert;  acc_pert = false;
        ac.leafC(end + 1, 1) = Nn;  if acc_half, ac.leafC(end) = Nn / 2; end
        acc_half = false;
        % per-segment log (logging only): the test of this solve, if it was the last one
        lgr = NaN(1, numel(leaf_cols));
        lgr(1) = piece_N0;  piece_N0 = NaN;
        c_ = crit_log;
        if isstruct(c_) && c_.ta == ta && c_.tb == tb && c_.Nn == Nn
            lgr(2:13) = [c_.pass c_.half c_.crit c_.er c_.ev c_.tr0 c_.tv0 c_.tr c_.tv c_.fr c_.fv c_.raised];
        end
        if isfield(r, 'pictol'), lgr(14:20) = [r.pictol r.picrel]; end
        ac.leafLog(end + 1, :) = lgr;
        ac.leafJ{end + 1} = jumps_in(jumps, ta, tb);
        m = evt > ta & evt < tb;
        if any(m)                                   % event interval: local error
            el = NaN;
            if do_diag
                x0r = ref_deval(sol, ta)';
                rl = solve(x0r, ta, tb, Nn, false, jumps);
                el = norm(rl.xe(1:3) - ref_deval(sol, tb, 1:3)');
            end
            tsave = ac.tdet;  [~, sc] = detect(r, Nn);  ac.tdet = tsave;   % logging only
            Ec{end + 1} = {k, ta, tb, Nn, depth, strjoin(unique(evk(m))', "+"), fl, sc, el};
        end
    end

    function discard(r, Nn, may_settle)
        % a solve whose result is not used: already counted; with settled timing a
        % flagged solve stops at the snapshot, so give back the iterations after it
        ac.fev_disc = ac.fev_disc + r.iters * Nn;
        if may_settle && cfg.timing == "settled" && ~isnan(r.snap_iter)
            back = (r.iters - r.snap_iter) * Nn;
            ac.fevals = ac.fevals - back;  ac.iters = ac.iters - (r.iters - r.snap_iter);
            ac.fev_disc = ac.fev_disc - back;
        end
    end

    function key = skey(Nn)
        % setup of this cell at Nn nodes (built once, shared through the map)
        key = sprintf('%s_%d', cell_tag, Nn);
        if ~isKey(setups, key)
            if cell_square, setups(key) = mgpi_setup(Nn + 1, cell_alpha, struct('M', Nn));
            else, setups(key) = mgpi_setup(Nn, cell_alpha); end
        end
    end

    function r = solve(x0, ta, tb, Nn, counted, jumps)
        key = skey(Nn);
        h = tb - ta;
        mo = struct('alpha', cell_alpha, 'N', Nn, 'mgpi', setups(key), 'AbsTol', abstol_step, 'RelTol', 0, ...
            'maxIter', cfg.maxIter, 'Sec', h, 'trace', true, 'save_pert', true, 'snap_levels', cfg.snap_levels);
        if cell_square, mo.N = Nn + 1;  mo.M = Nn; end     % square fit: Nn nodes, Nn coefficients
        abst_c = abstol_step;                       % corrections below it: left out of rho
        if use_local
            % local Picard stop (2026-12-17): 0.1 x the local tolerance at the start
            % state, per component; relative floor 100 eps
            [tr_, tv_] = loc_tol(x0);
            mo.AbsTol = 0.1 * [tr_ tr_ tr_ tv_ tv_ tv_];  mo.RelTol = 100 * eps;
            abst_c = 0.1 * min(tr_, tv_);
        elseif use_wstop
            % Picard stop on the corrections carried to the arc end (2026-12-08, user):
            % wr |dr| + wv |dv| <= abstol_step, with the weights of the bound at the
            % start state; per component (odeMPGI's test is componentwise), |dr_i| <=
            % abstol_step / (2 sqrt(3) wr), |dv_i| <= abstol_step / (2 sqrt(3) wv) imply it.
            % Floor: roundoff, RelTol = 100 eps (a stop below it never converges).
            [wr_, wv_] = weights(x0, arc.tm - tb);
            sa_ = abstol_step / (2 * sqrt(3) * wr_);
            sv_ = abstol_step;  if wv_ > 0, sv_ = abstol_step / (2 * sqrt(3) * wv_); end
            mo.AbsTol = [sa_ sa_ sa_ sv_ sv_ sv_];  mo.RelTol = 100 * eps;
        end
        jin = jumps_in(jumps, ta, tb);
        if ~isempty(jin.t), mo.jumps = struct('t', jin.t - ta, 'J', jin.J); end
        fs = @(t, xx) f(t + ta, xx);
        t0 = tic;
        ws = warning('off', 'all');
        try
            [~, xo, ec, model] = odeMPGI(fs, [0 h], x0(:)', mo);
            xe_ = xo(end, :);
        catch me_
            ec = -3;  xe_ = NaN(1, 6);  model = struct('iters', 0);
            if ~warned_solve                     % a solve that throws: say why, once per run
                warning(ws);
                warning('march_arc:solveFailed', 'solve failed: arc %d, %s, delta %d, [%.3f %.3f] s, N %d: %s', ...
                    arc.id, cfg.name, delta, ta, tb, Nn, me_.message);
                warning('off', 'all');  warned_solve = true;
            end
        end
        warning(ws);
        el = toc(t0);
        r = struct('xe', xe_, 'conv', ec == 0, 'iters', model.iters(1), 'F', [], 'Fpert', [], 'X', [], ...
            'snap_iter', NaN, 'snap_Fpert', [], 'snap_X', [], 'snaps', [], 'h', h, 'tb', tb, 'rho', NaN, 'Nn', Nn, ...
            'dlast', [NaN NaN]);
        r.pictol = mo.AbsTol .* ones(1, 6);  r.picrel = mo.RelTol;     % logged: the Picard stop used
        if isfield(model, 'err_hist') && ~isempty(model.err_hist)
            r.rho = contraction_rate(model.err_hist{1}, abst_c);
        end
        if isfield(model, 'F') && ~isempty(model.F), r.F = model.F{1};  r.X = model.Xprev{1}; end
        if isfield(model, 'X') && ~isempty(model.X) && isequal(size(model.X{1}), size(model.Xprev{1}))
            dX = model.X{1} - model.Xprev{1};       % last Picard correction at the nodes (logged)
            r.dlast = [max(vecnorm(dX(:, 1:3), 2, 2)), max(vecnorm(dX(:, 4:6), 2, 2))];
        end
        if isfield(model, 'Fpert') && ~isempty(model.Fpert), r.Fpert = model.Fpert{1}; end
        if isfield(model, 'snaps') && ~isempty(model.snaps)
            sn = model.snaps{1};  r.snaps = sn;
            j = find([sn.level] == cfg.snap_level & ~isnan([sn.iter]), 1);
            if ~isempty(j), r.snap_iter = sn(j).iter;  r.snap_Fpert = sn(j).Fpert;  r.snap_X = sn(j).Xeval; end
        end
        if counted
            ac.nsolve = ac.nsolve + 1;  ac.fevals = ac.fevals + r.iters * Nn;
            ac.iters = ac.iters + r.iters;  ac.tsolve = ac.tsolve + el;
        end
    end

    function jin = jumps_in(jumps, ta, tb)
        m = jumps.t > ta & jumps.t < tb;
        jin = struct('t', jumps.t(m), 'J', jumps.J(m, :));
    end

    function [tn, Fp, X] = node_values(r, Nn, ta, tb)
        % node times (absolute) and a_pert / states at the nodes: at the settled
        % iterate with timing "settled" (as the detector), else at convergence
        key = skey(Nn);
        tau = setups(key).tau;
        tn = ta + (tau(:) + 1) / 2 * (tb - ta);
        Fp = r.Fpert;  X = r.X;
        if cfg.timing == "settled" && ~isempty(r.snap_Fpert), Fp = r.snap_Fpert;  X = r.snap_X; end
    end

    function found = find_jumps(r, Nn, ta, tb)
        % gaps where a_pert jumps: gap statistic above the cut-off of this N, local maxima
        found = struct('t', zeros(0, 1), 'J', zeros(0, 3), 'ga', zeros(0, 1), 'gb', zeros(0, 1), ...
            'left', {{}}, 'right', {{}});
        if isempty(r.Fpert) || ~r.conv, return; end
        if tf
            if Nn < gap_Nmin, return; end
            gthr = gap_cut;
        else
            if ~isfield(cal, 'gap_thr'), return; end
            gthr = cal.gap_thr(cal.gap_N == Nn);
            if isempty(gthr) || ~isfinite(gthr), return; end
        end
        [tn, Fp] = node_values(r, Nn, ta, tb);
        G = gap_test(tn, Fp);
        s = G.s;  n = numel(s);
        for j = 1:n
            if ~(s(j) > gthr), continue; end
            if j > 1 && s(j - 1) > s(j), continue; end
            if j < n && s(j + 1) >= s(j) && s(j + 1) > gthr, continue; end
            found.t(end + 1, 1) = G.tmid(j);  found.J(end + 1, :) = G.J(j, :);
            found.ga(end + 1, 1) = G.ta(j);  found.gb(end + 1, 1) = G.tb(j);
            found.left{end + 1} = G.left{j};  found.right{end + 1} = G.right{j};
        end
    end

    function found = bisect_jumps(found, r, ta, tb, jumps)
        % t* by bisection inside each gap: state from the node values (Lagrange =
        % the step's polynomial), one force evaluation per halving, a_pert compared
        % with the left and right side fits; J is kept (carried)
        nb = 10;  wid = 0;
        if kick == "bisect_cut", nb = 40;  wid = bis_width; end
        Nn = size(r.X, 1);
        [tn, ~, X] = node_values(r, Nn, ta, tb);
        jin = jumps_in(jumps, ta, tb);
        w = bary_weights(tn);
        for m = 1:numel(found.t)
            lo = found.ga(m);  hi = found.gb(m);  tm0 = (lo + hi) / 2;  hg = hi - lo;
            used = 0;
            for it = 1:nb
                if hi - lo <= wid, break; end
                used = used + 1;
                tq = (lo + hi) / 2;
                xq = bary_eval(tn, w, X, tq);
                [~, ap] = f(tq, xq);
                ap = ap(:)';
                for qj = 1:numel(jin.t)                    % remove carried jumps, as in Fpert
                    if tq > jin.t(qj), ap = ap - jin.J(qj, :); end
                end
                u = (tq - tm0) / hg;
                al = poly_side(found.left{m}, u);  ar = poly_side(found.right{m}, u);
                if norm(ap - al) <= norm(ap - ar), lo = tq; else, hi = tq; end
            end
            found.t(m) = (lo + hi) / 2;
            ac.fevals = ac.fevals + used;  ac.fev_bis = ac.fev_bis + used;
        end
    end

    function [xe, conv] = cut_bridges(x0, ta, tb, depth, tj, jumps, Jn)
        % "bisect_cut": ordinary pieces up to t* - m and from t* + m, a bridge piece
        % [t* - m, t* + m] at N = bridge_N between them, accepted without detection
        % (it holds the switch by design). Overlapping bridges merge; a piece
        % shorter than m next to a bridge is absorbed into the bridge.
        if refine
            [xe, conv] = cut_refined(x0, ta, tb, depth, tj, jumps, Jn);  return
        end
        B = [max(tj - bridge_m, ta), min(tj + bridge_m, tb)];
        b = 1;
        while b < size(B, 1)
            if B(b + 1, 1) <= B(b, 2), B(b, 2) = max(B(b, 2), B(b + 1, 2));  B(b + 1, :) = [];
            else, b = b + 1; end
        end
        xs = x0;  tc = ta;  conv = true;
        for b = 1:size(B, 1)
            if B(b, 1) - tc < bridge_m, B(b, 1) = tc; end
            if b == size(B, 1) && tb - B(b, 2) < bridge_m, B(b, 2) = tb; end
            if B(b, 1) > tc
                [xs, ~, cp] = interval(xs, tc, B(b, 1), depth + 1, [], false, jumps);  conv = conv && cp;
            end
            rb = solve(xs, B(b, 1), B(b, 2), bridge_N, true, jumps);
            [xs, cb] = accept(rb, bridge_N, B(b, 1), B(b, 2), depth + 1, false, xs, jumps);
            conv = conv && cb;  tc = B(b, 2);
        end
        if tb > tc
            [xs, ~, cp] = interval(xs, tc, tb, depth + 1, [], false, jumps);  conv = conv && cp;
        end
        xe = xs;
    end

    function [xe, conv] = cut_refined(x0, ta, tb, depth, tj, jumps, Jn)
        % "bisect_cut" with cfg.refine (added 2026-12-07 for Test 7). A bridge across
        % the switch integrates the jump as if it sat at the bridge centre, leaving a
        % velocity error J x (offset of the switch from the centre); with t* from the
        % step polynomial (offset up to about 5e-4 s) that is 5e-11 km/s on a thrust
        % switch, 1e-7 km after 1,500 s. So, per jump:
        %   1. ordinary piece [tc, t* - m] (detected, as any piece);
        %   2. the switch located again from that piece's end state x1 (clean): states
        %      by a second-order Taylor step from x1 (|t - t1| <= 2m), one force
        %      evaluation per halving, "switched" when |a_pert - a_pert(x1)| > |J|/2;
        %      halved to refine_width (1e-9 s), force evaluations counted;
        %   3. a short piece [t* - m, lo] (left of the switch) and a piece [lo, hi]
        %      across it (width 1e-9 s), both at N = bridge_N, accepted as is;
        %   4. go on from hi. If no switch is found in the window, nothing is cut and
        %      the rest of the step is an ordinary piece (detected again).
        xs = x0;  tc = ta;  conv = true;
        for jj = 1:numel(tj)
            w0 = max(tj(jj) - bridge_m, tc);  w1 = min(tj(jj) + bridge_m, tb);
            if w0 - tc < bridge_m, w0 = tc; end
            if w1 <= w0, continue; end
            if w0 > tc
                [xs, ~, cp] = interval(xs, tc, w0, depth + 1, [], false, jumps);  conv = conv && cp;
                tc = w0;
            end
            wid = refine_width;
            if tf && use_local                      % local: dr = 2 p J w <= tol_r, dv = J w <= tol_v
                [tr_, tv_] = loc_tol(xs);
                wid = max(min(tr_ / (2 * ((tb - ta) / 2) * Jn(jj)), tv_ / Jn(jj)), 8 * eps * max(abs(w0), 1));
            elseif tf
                wid = max(tol_step / (2 * ((tb - ta) / 2) * Jn(jj)), 8 * eps * max(abs(w0), 1));
            end
            [lo, hi, ok] = refine_switch(xs, w0, w1, Jn(jj), wid);
            if ~ok && tf                    % not in the window: widen it to the right
                for dbl = 1:6
                    if w1 >= tb, break; end
                    w1 = min(w0 + 2 * (w1 - w0), tb);
                    [lo, hi, ok] = refine_switch(xs, w0, w1, Jn(jj), wid);
                    if ok, break; end
                end
            end
            if ~ok, ac.refmiss = ac.refmiss + 1;  continue; end
            if lo > w0
                rl = solve(xs, w0, lo, bridge_N, true, jumps);
                [xs, c1] = accept(rl, bridge_N, w0, lo, depth + 1, false, xs, jumps);  conv = conv && c1;
            end
            rs = solve(xs, lo, hi, bridge_N, true, jumps);
            [xs, c2] = accept(rs, bridge_N, lo, hi, depth + 1, false, xs, jumps);  conv = conv && c2;
            tc = hi;
        end
        if tb > tc
            [xs, ~, cp] = interval(xs, tc, tb, depth + 1, [], false, jumps);  conv = conv && cp;
        end
        xe = xs;
    end

    function [lo, hi, ok] = refine_switch(x1, t1, t2, Jn, wid)
        % bracket [lo, hi] of the switch in [t1, t2] from the clean state x1 at t1
        x1 = x1(:)';
        if ~all(isfinite(x1))       % an earlier piece diverged: nothing to locate from
            warning('march_arc:refineNaN', 'refine_switch: non-finite state at t = %.3f s (arc %d, delta %d)', ...
                t1, arc.id, delta);
            lo = t1;  hi = t2;  ok = false;  return
        end
        [d1, ap1] = f(t1, x1);  a1 = d1(4:6);  a1 = a1(:)';  ap1 = ap1(:)';
        nf = 1;
        lo = t1;  hi = t2;  ok = probe(t2);
        if ok
            for it = 1:80
                if hi - lo <= wid, break; end
                tq = (lo + hi) / 2;
                if probe(tq), hi = tq; else, lo = tq; end
            end
        end
        ac.fevals = ac.fevals + nf;  ac.fev_bis = ac.fev_bis + nf;
        function s = probe(tq)
            tau = tq - t1;
            xq = [x1(1:3) + x1(4:6) * tau + 0.5 * a1 * tau^2, x1(4:6) + a1 * tau];
            [~, ap] = f(tq, xq);  nf = nf + 1;
            s = norm(ap(:)' - ap1) > Jn / 2;
        end
    end

    function [fl, sc, scs] = detect(r, Nn)
        % a_pert tail against the 1% threshold of this N; at convergence, or at the
        % settled iterate (cfg.timing). scs: the settled-iterate score, logged always.
        t0 = tic;
        key = skey(Nn);
        sc = NaN;  scs = NaN;  fl = false;
        if tf
            % score = log10(bound / tol_k): algebraic tail (used) and last-3 sum (logged)
            Fp = r.Fpert;
            if cfg.timing == "settled" && ~isempty(r.snap_Fpert), Fp = r.snap_Fpert; end
            if ~isempty(Fp)
                m = vecnorm(setups(key).A * Fp, 2, 2);
                [ea, el3] = pert_tail(m);
                if use_local
                    [tr_, tv_] = loc_tol(r.xe);
                    g = max(2 * (r.h / 2)^2 / tr_, 2 * (r.h / 2) / tv_) * feedback(r.rho);
                else
                    [wr, wv] = weights(r, arc.tm - r.tb);
                    g = (wr * 2 * (r.h / 2)^2 + wv * 2 * (r.h / 2)) * feedback(r.rho);
                end
                sc = log10(max(g * ea, 1e-300) / tol_step);  scs = log10(max(g * el3, 1e-300) / tol_step);
                fl = cfg.detect && sc > 0;
            end
            ac.tdet = ac.tdet + toc(t0);
            return
        end
        if ~isempty(r.Fpert)
            sc = log10(max(coeff_tail(r.Fpert, setups(key)).tail, 1e-17));
        end
        if ~isempty(r.snap_Fpert)
            scs = log10(max(coeff_tail(r.snap_Fpert, setups(key)).tail, 1e-17));
        end
        if cfg.detect
            thr = cal.thr(cal.N == Nn);
            use = sc;
            if cfg.timing == "settled" && ~isnan(scs), use = scs; end
            fl = ~isempty(thr) && use > thr;
        end
        ac.tdet = ac.tdet + toc(t0);
    end

    function [pass, pass_half, crit] = criterion(r, Nn, ta, tb)
        % D and E criteria (plan v3, section 4, equations of 2026-12-06)
        if isempty(r.F) || ~r.conv              % no usable solve: keep N, never lower it
            crit = NaN;  pass = true;  pass_half = false;  return
        end
        key = skey(Nn);
        if tf
            [pass, pass_half, crit] = criterion_tf(r, Nn, ta, tb, key);
            return
        end
        d = coeff_tail(r.F(:, 4:6), setups(key));
        Kc = numel(d.env);
        Tn = d.tail;
        hK = floor(Kc / 2);
        Th = mean(d.env(max(1, hK - 1):hK + 1));      % 0-based K/2-2..K/2 -> 1-based
        p = (tb - ta) / 2;
        amax = max(vecnorm(r.F(:, 4:6), 2, 2));
        if cal.scale == "r", Sx = max(vecnorm(r.X(:, 1:3), 2, 2)); else, Sx = p^2 * amax; end
        switch cfg.nctl
            case {"end", "E"}
                % e_hat = K_N T_N^q S (q = 2 for MGPI; fitted per cell for MCPI, Test 7)
                crit = Kof(Nn) * Tn^q_exp * Sx;
                half = Kof(Nn / 2) * Th^q_exp * Sx;
                pass = crit <= tol_step;  pass_half = Nn / 2 >= min(cfg.Nset) && half <= tol_step;
            case "fit_km"
                crit = p^2 * amax * Tn;  half = p^2 * amax * Th;
                pass = crit <= tol_step;  pass_half = half <= tol_step;
            case "fit_apc"
                crit = Tn;  half = Th;
                pass = crit <= cfg.eps_apc;  pass_half = half <= cfg.eps_apc;
        end
    end

    function [pass, pass_half, crit, flb, Bg, Bp] = criterion_tf(r, Nn, ta, tb, key)
        % Last-coefficient estimates, no extrapolation (decided 2026-12-08, user):
        %   eps_tot  = sum of the last 3 coefficients of c = A F
        %   eps_grav = sum of the last 3 coefficients of c_grav = A (F - F_pert)
        %   eps_pert = sum of the last 3 coefficients of c_pert = A F_pert
        % each counting only the part of a coefficient above its roundoff floor
        % (100 eps max|c|). Error at the arc end: B = (wr 2 p^2 + wv 2 p) eps / (1 - rho)
        % (position and velocity over the step, carried by the velocity and vis-viva
        % drift weights). Resolved: B(eps_tot) <= tol_k. N/2 next: the same with the
        % last 3 coefficients an N/2 fit would have (k = N/2 - 3 .. N/2 - 1). Cause of a
        % problematic step: the larger of B(eps_grav), B(eps_pert).
        p = (tb - ta) / 2;
        A_ = setups(key).A;
        Fp = zeros(size(r.F, 1), 3);  if ~isempty(r.Fpert), Fp = r.Fpert; end
        mgr = vecnorm(A_ * (r.F(:, 4:6) - Fp), 2, 2);
        mp = vecnorm(A_ * Fp, 2, 2);
        K = numel(mgr);
        flg = 100 * eps * max(mgr);  flp = 100 * eps * max(mp);
        last = max(1, K - 2):K;
        Eg = sum(max(mgr(last) - flg, 0));  Ep = sum(max(mp(last) - flp, 0));
        g = 1;  if use_rho, g = feedback(r.rho); end
        if use_local
            [pass, pass_half, crit, flb, Bg, Bp] = criterion_local(r, Nn, ta, tb, key, p, A_, mgr, mp, flg, flp, last, K, g);
            return
        end
        tleft = arc.tm - tb;
        [wr, wv] = weights(r, tleft);
        sc_ = (wr * 2 * p^2 + wv * 2 * p) * g;            % acceleration -> error at the arc end
        % resolved test from the total, eps_tot (decided 2026-12-08, user); Bg, Bp
        % (eps_grav, eps_pert) only give the cause of a problematic step
        mt = vecnorm(A_ * r.F(:, 4:6), 2, 2);
        flt = 100 * eps * max(mt);
        Et = sum(max(mt(last) - flt, 0));
        Bg = sc_ * Eg;  Bp = sc_ * Ep;
        crit = sc_ * Et;
        if top_step(ta), ac.critv0 = wv * 2 * p * g * Et;  ac.rho0 = r.rho; end
        % roundoff: the floor of the 3 coefficients alone above tol_k -> the tolerance
        % is below roundoff for this arc (counted, warned once per run, the step goes on)
        flb = sc_ * 3 * flt;
        if flb > tol_step
            ac.belowroff = ac.belowroff + 1;
            if ~warned_roff
                warning('march_arc:belowRoundoff', ['tolerance below roundoff for this arc: arc %d, %s, ' ...
                    'delta %d, t = %.0f s: roundoff part %.2g km > tol_k %.2g km'], ...
                    arc.id, cfg.name, delta, ta, flb, tol_step);
                warned_roff = true;
            end
        end
        pass = crit <= tol_step;
        half = Inf;
        if Nn / 2 >= min(cfg.Nset)
            lh = half_idx(Nn, K);                          % last 3 of the N/2 fit (2026-12-17)
            half = sc_ * sum(max(mt(lh) - flt, 0));
        end
        pass_half = half <= tol_step;
        if use_defect && pass                 % measured defect above the last-3 estimate
            dd = defect(r, Nn, ta, tb, key);
            if dd > Eg + Ep
                pass = false;  pass_half = false;  ac.defect_fail = ac.defect_fail + 1;
            end
        end
        crit_log = struct('ta', ta, 'tb', tb, 'Nn', Nn, 'pass', pass, 'half', half / tol_step, ...
            'crit', crit / tol_step, 'er', NaN, 'ev', NaN, 'tr0', tol_step, 'tv0', NaN, ...
            'tr', tol_step, 'tv', NaN, 'fr', flb, 'fv', NaN, 'raised', flb > tol_step);   % logging only
    end

    function [pass, pass_half, crit, flb, Bg, Bp] = criterion_local(r, Nn, ta, tb, key, p, A_, mgr, mp, flg, flp, last, K, g)
        % cfg.tolmode "local" (2026-12-17): the same last-3 estimates as criterion_tf,
        % scaled to the end of this piece only: e_r = 2 p^2 g eps, e_v = 2 p g eps,
        % against tol_r = AbsTol_r + RelTol |r_end|, tol_v = AbsTol_v + RelTol |v_end|.
        % A tolerance below the roundoff floor of the 3 coefficients (100 eps max|c|
        % each, scaled the same way) is raised to it (counted, warned once per run).
        % Returned crit, Bg, Bp, half: the largest of e_r / tol_r and e_v / tol_v
        % (pass: <= 1); flb: the floor over the unraised tolerance.
        sr = 2 * p^2 * g;  sv = 2 * p * g;
        xe_ = r.xe;  if ~all(isfinite(xe_)), xe_ = r.X(end, :); end
        [tr, tv] = loc_tol(xe_);
        tr0 = tr;  tv0 = tv;                        % logged: before the floor
        mt = vecnorm(A_ * r.F(:, 4:6), 2, 2);
        flt = 100 * eps * max(mt);
        fr = sr * 3 * flt;  fv = sv * 3 * flt;
        flb = max(fr / tr, fv / tv);
        if flb > 1
            ac.belowroff = ac.belowroff + 1;
            if ~warned_roff
                warning('march_arc:belowRoundoff', ['local tolerance below roundoff: arc %d, %s, ' ...
                    'delta %d, t = %.0f s: roundoff %.2g km, %.2g km/s > tol %.2g km, %.2g km/s; floor used'], ...
                    arc.id, cfg.name, delta, ta, fr, fv, tr, tv);
                warned_roff = true;
            end
            tr = max(tr, fr);  tv = max(tv, fv);
        end
        nrm = @(E) max(sr * E / tr, sv * E / tv);
        Eg = sum(max(mgr(last) - flg, 0));  Ep = sum(max(mp(last) - flp, 0));
        Et = sum(max(mt(last) - flt, 0));
        Bg = nrm(Eg);  Bp = nrm(Ep);  crit = nrm(Et);
        if top_step(ta), ac.critv0 = sv * Et / tv;  ac.rho0 = r.rho; end
        pass = crit <= 1;
        if cmode == "P2", pass = Bg <= 1 && Bp <= 1; end   % cfg.causemode (2026-12-28)
        half = Inf;
        if Nn / 2 >= min(cfg.Nset)
            lh = half_idx(Nn, K);                          % last 3 of the N/2 fit (2026-12-17)
            half = nrm(sum(max(mt(lh) - flt, 0)));
        end
        pass_half = half <= 1;
        if use_defect && pass
            dd = defect(r, Nn, ta, tb, key);
            if dd > Eg + Ep
                pass = false;  pass_half = false;  ac.defect_fail = ac.defect_fail + 1;
            end
        end
        crit_log = struct('ta', ta, 'tb', tb, 'Nn', Nn, 'pass', pass, 'half', half, 'crit', crit, ...
            'er', sr * Et, 'ev', sv * Et, 'tr0', tr0, 'tv0', tv0, 'tr', tr, 'tv', tv, ...
            'fr', fr, 'fv', fv, 'raised', flb > 1);   % logging only
    end

    function lh = half_idx(Nn, K)
        % N/2 test (2026-12-17, user): the indices (1-based, in the N fit's coefficients)
        % of the last 3 coefficients an N/2 fit of this cell has, K_h = its fit size
        % (MGPI: N/2 - 1 coefficients, so 0-based k = N/2-4 .. N/2-2; MCPI cells by their
        % own K). Was N/2-3 .. N/2-1 (0-based), one above the N/2 fit's last: about 30x
        % too optimistic on hard arc 2101 (MGPI_amgpi_local_changes_1217.md).
        Kh = size(setups(skey(Nn / 2)).A, 1);
        lh = max(1, Kh - 2):min(K, Kh);
    end

    function [tr, tv] = loc_tol(xs)
        % local tolerance at state xs (cfg.tolmode "local"): position km, velocity km/s
        xs = xs(:)';
        tr = Ltol.AbsTol_r + Ltol.RelTol * norm(xs(1:3));
        tv = Ltol.AbsTol_v + Ltol.RelTol * norm(xs(4:6));
    end

    function [wr, wv] = weights(r, tleft)
        % error at the arc end from end-point errors dr (km) and dv (km/s) of a step:
        % wr dr + wv dv. Position as is (1); velocity t_left (cfg.vel); along-track
        % drift (cfg.growth): 1.5 n t_left |da|, |da| <= 2 a^2 (dr / r^2 + v dv / mu)
        % (vis-viva) at the step's end state. Not an ellipse, or no end state: no drift.
        % r: a solve (its end state r.xe is used) or a state vector
        wr = 1;  wv = 0;
        if use_vel, wv = tleft; end
        if ~use_growth || tleft <= 0, return; end
        if isstruct(r), xe_ = r.xe(:)'; else, xe_ = r(:)'; end
        if numel(xe_) < 6 || ~all(isfinite(xe_)), return; end
        rr = norm(xe_(1:3));  vv = norm(xe_(4:6));
        ia = 2 / rr - vv^2 / mu_e;                      % 1 / a
        if ~(ia > 0), return; end
        sa = 1 / ia;  nn = sqrt(mu_e * ia^3);
        c3 = 3 * nn * tleft * sa^2;                     % 1.5 n t_left x 2 a^2
        wr = wr + c3 / rr^2;
        wv = wv + c3 * vv / mu_e;
    end

    function tf_ = top_step(ta)
        tf_ = ta == ts(k);
    end

    function dmax = defect(r, Nn, ta, tb, key)
        % largest |f(t, x(t)) - interpolated F(t)| at the midpoints of the node
        % intervals around tau = -1/2, 0, 1/2 (3 force evaluations, counted)
        tau = setups(key).tau(:);
        tn = ta + (tau + 1) / 2 * (tb - ta);
        w = bary_weights(tn);
        dmax = 0;
        for tq0 = [-0.5 0 0.5]
            j = find(tau <= tq0, 1, 'last');  j = min(max(j, 1), numel(tau) - 1);
            tq = ta + ((tau(j) + tau(j + 1)) / 2 + 1) / 2 * (tb - ta);
            xq = bary_eval(tn, w, r.X, tq);
            dq = f(tq, xq);  dq = dq(:)';
            Fi = bary_eval(tn, w, r.F, tq);
            dmax = max(dmax, norm(dq(4:6) - Fi(4:6)));
        end
        ac.fevals = ac.fevals + 3;
    end

    function Kv = Kof(Nn)
        if cal.scale == "r", Kv = cal.K_r(cal.N == Nn); else, Kv = cal.K_a(cal.N == Nn); end
        if isempty(Kv), Kv = Inf; end
    end
end

function rho = contraction_rate(hist, abstol)
% Picard contraction rate per iteration from corrections two iterations apart,
% sqrt(h(i) / h(i-2)) (the corrections alternate in pairs, so consecutive ratios can
% exceed 1 while the iteration contracts; seen 2026-12-08), median over the last
% three; corrections at or below the stopping tolerance are left out; NaN if none
hist = hist(:);
hist = hist(hist > abstol);
rho = NaN;
if numel(hist) < 3, return; end
r = sqrt(hist(3:end) ./ hist(1:end - 2));
rho = median(r(max(1, end - 2):end));
end

function g = feedback(rho)
% fixed-point error <= perturbation / (1 - rho); unknown rho: no correction
g = 1;
if isfinite(rho) && rho > 0, g = 1 / (1 - min(rho, 0.999)); end
end

function e = geo_tail(m, k0)
% sum_{k >= k0(j)} |c_k| for each first index k0(j) (0-based), coefficients beyond
% the fit (k >= K) by geometric continuation of the visible decay: rate from the
% upper envelope over k = K/8..K/2 (below the aliased upper half), anchored at K/2;
% no decay -> Inf; roundoff floor 100 eps max|c|. Visible terms (k0 < K) are summed.
m = m(:);  K = numel(m);  k = (0:K - 1)';
env = m;
for j = 1:K, env(j) = max(m(j:min(K, j + 2))); end
fl = 100 * eps * max(m);
kmin = max(1, round(K / 8));  kmax = max(kmin + 2, round(K / 2));
use = k >= kmin & k <= kmax & env > fl;
unseen = @(k1) Inf;
if all(env(k >= kmin) <= fl)
    unseen = @(k1) fl;
elseif nnz(use) >= 3
    pg = polyfit(k(use), log(env(use)), 1);
    rho = exp(pg(1));
    if rho < 1
        ma = env(kmax + 1);
        unseen = @(k1) max(ma * rho^(k1 - kmax) / (1 - rho), fl);
    end
end
% decayed to the floor inside the fit window (too few points above it to fit, or a
% flat fit on floor noise): the upper half is all at the floor -> the floor
% (2026-12-08: read as Inf, which failed smooth MEO steps at every N)
if isinf(unseen(K)) && all(env(k > kmax) <= fl), unseen = @(k1) fl; end
e = zeros(size(k0));
for j = 1:numel(k0)
    if k0(j) >= K, e(j) = unseen(k0(j));
    else, e(j) = sum(m(k0(j) + 1:K)) + unseen(K); end
end
end

function [ea, el3] = pert_tail(m)
% a_pert: unseen tail (k >= K) summed as an algebraic tail m_k ~ k^-q, q from the
% upper envelope over k = K/8..K-1 (a kink decays like 1/k^2, a jump like 1/k); q <= 1:
% no algebraic decay (q <= 1, a jump or a noise plateau): m_K K, the size of the jump
% that coefficients ~ J / k would come from (2026-12-08: a plateau at 1e-12 relative
% read as Inf). el3: the last 3 visible coefficients summed (logged only).
% Roundoff floor 100 eps max|c|.
m = m(:);  K = numel(m);  k = (0:K - 1)';
el3 = sum(m(max(1, K - 2):K));
env = m;
for j = 1:K, env(j) = max(m(j:min(K, j + 2))); end
fl = 100 * eps * max(m);
kmin = max(1, round(K / 8));
use = k >= kmin & env > fl;
if all(env(k >= kmin) <= fl), ea = 0;  return; end
if nnz(use) < 3, ea = el3;  return; end          % almost all at the roundoff floor
pq = polyfit(log(k(use)), log(env(use)), 1);
q = -pq(1);
ka = K - 1;  ma = env(K);                       % anchor at the last coefficient
if q <= 1, ea = max(ma * K, el3);  return; end
ea = ma * ka^q * K^(1 - q) / (q - 1);          % integral of m_a (k/k_a)^-q from K to Inf
ea = max(ea, el3);                             % never below what is seen
end

function v = poly_side(c, u)
d = size(c, 1) - 1;
v = (u .^ (d:-1:0)) * c;
end

function w = bary_weights(t)
t = t(:);  n = numel(t);  w = ones(n, 1);
for j = 1:n
    d = t(j) - t([1:j-1, j+1:n]);
    w(j) = 1 / prod(d);
end
end

function x = bary_eval(t, w, X, tq)
t = t(:);  d = tq - t;
j = find(d == 0, 1);
if ~isempty(j), x = X(j, :); return; end
c = w ./ d;
x = (c' * X) / sum(c);
end
