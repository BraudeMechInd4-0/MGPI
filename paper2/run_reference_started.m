function run_reference_started(out_dir, arc_idx, cells, deltas, Ns, opts)
%RUN_REFERENCE_STARTED  Per-segment study run: every segment of every arc starts
% from the ode89 reference state (reference_arc), for every (delta, N) and every cell (arm).
%
%   run_reference_started(out_dir, arc_idx, cells)
%   run_reference_started(out_dir, arc_idx, cells, deltas, Ns, opts)
%
% out_dir  folder for per-arc result files arc_NNNN.mat (relative names go under
%          <root>/paper2/results/). Existing arc files are skipped, so an
%          interrupted run resumes.
% arc_idx  indices into arcs.mat (default: all)
% cells    struct array, one per arm: .name (label used in the tables) and .mopts
%          (odeMPGI options except N/Sec, e.g. struct('alpha', 0); mopts.square =
%          true gives the square fit, one coefficient per node, see cell_opts). Setup fields
%          for the tables (.nodes, .weights, .basis) are copied into the rows.
% deltas   segments per orbit (default [4 8 16 32])
% Ns       nodes per segment (default [8 12 16 24])
% opts     .parallel (default true if a pool can be used), .arcs_file,
%          .AbsTol (1e-9), .RelTol (0), .maxIter (2000), .ref_tol (1e-13), .phi (0),
%          .floor_km (1e-8, reference floor recorded in every row),
%          .save_nodes (false): also save per row the node data (table `nodes`),
%          .edge_events (false): record drag band-edge crossings in the reference
%          (non-terminal ode events, drag_band_edges) and save them (`edge_events`),
%          .onestep (false): also one Picard step started from the reference at the
%          nodes (picard_one_step), per row: e_end_1 (position error at te) and
%          e_nodes_1 (max over the nodes); NaN when off (plan v3, section 3.4)
%
% Each arc file holds a table `rows` (long format: one row per arc x delta x N x
% segment x cell), the reference boundary states per delta (`bounds`) and timing.
% With opts.save_nodes, a table `nodes` with one row per row of `rows` (same order,
% keys arc_id, delta, N, seg, cell): node times tn, node states of the last two
% iterates X and Xprev, force at the nodes F (from Xprev), its non-gravitational part
% Fpert (drag + SRP + thrust, same evaluation), and err_hist.
% collect_results assembles the arc files into one table.

root = paper2_paths();
if nargin < 4 || isempty(deltas), deltas = [4 8 16 32];  end
if nargin < 5 || isempty(Ns),     Ns     = [8 12 16 24]; end
if nargin < 6, opts = struct(); end
opts = fill(opts, 'parallel', license('test', 'Distrib_Computing_Toolbox'));
opts = fill(opts, 'arcs_file', fullfile(root, 'paper2', 'results', 'arcs.mat'));
opts = fill(opts, 'AbsTol', 1e-9);
opts = fill(opts, 'RelTol', 0);
opts = fill(opts, 'maxIter', 2000);
opts = fill(opts, 'ref_tol', 1e-13);
opts = fill(opts, 'phi', 0);
opts = fill(opts, 'floor_km', 1e-8);   % reference floor: errors below are not resolved
opts = fill(opts, 'save_nodes', false);
opts = fill(opts, 'edge_events', false);
opts = fill(opts, 'onestep', false);
% opts.deadline (datetime, default none; 2026-12-09): no arc is started after it, so a
% night's run ends cleanly (arcs already running finish and are saved); the next call
% resumes with the arcs not yet done
opts = fill(opts, 'deadline', NaT);

if ~(numel(out_dir) > 1 && (out_dir(2) == ':' || out_dir(1) == filesep))
    out_dir = fullfile(root, 'paper2', 'results', out_dir);
end
if ~isfolder(out_dir), mkdir(out_dir); end
S = load(opts.arcs_file, 'arcs');
arcs = S.arcs;
if nargin < 2 || isempty(arc_idx), arc_idx = 1:numel(arcs); end

% Precompute every (cell, N) operator once; workers reuse them via options.mgpi.
setups = cell(numel(cells), numel(Ns));
for ci = 1:numel(cells)
    for ni = 1:numel(Ns)
        mo = cell_opts(cells(ci).mopts, Ns(ni));
        setups{ci, ni} = mgpi_setup(mo.N, mo.alpha, mo);
    end
end

todo = arc_idx(~arrayfun(@(i) isfile(arc_file(out_dir, arcs(i).id)), arc_idx));
fprintf('%d arcs to run (%d already done) -> %s\n', numel(todo), numel(arc_idx) - numel(todo), out_dir);
sub = arcs(todo);
% Live progress in the command window: one line per finished arc, with the work done
% so far (arcs weighted by length, nrev + 0.5 orbits) and an estimated finish time.
progress_report(struct('reset', true, 'n', numel(sub), 'work', sum([sub.nrev] + 0.5)));
if opts.parallel
    q = parallel.pool.DataQueue;
    afterEach(q, @progress_report);
    dl = opts.deadline;
    parfor k = 1:numel(sub)
        if ~isnat(dl) && datetime('now') > dl
            msg = struct('line', sprintf('arc %4d  not started (deadline %s)', sub(k).id, char(dl)), 'work', 0);
        else
            msg = run_one_arc(sub(k), cells, setups, deltas, Ns, opts, out_dir);
        end
        send(q, msg);
    end
else   % debugging only
    for k = 1:numel(sub)
        progress_report(run_one_arc(sub(k), cells, setups, deltas, Ns, opts, out_dir));
    end
end
end

function progress_report(m)
% Client-side progress line (called through a DataQueue from the workers).
persistent n_tot w_tot n_done w_done t0
if isfield(m, 'reset')
    n_tot = m.n;  w_tot = m.work;  n_done = 0;  w_done = 0;  t0 = tic;
    return
end
n_done = n_done + 1;  w_done = w_done + m.work;
el = toc(t0);
eta = '';
if w_done > 0 && w_done < w_tot
    fin = datetime('now') + seconds(el * (w_tot / w_done - 1));
    eta = sprintf(', finish about %s', char(datetime(fin, 'Format', 'eee HH:mm')));
end
fprintf('%s  %4d/%d arcs (%4.1f%% of the work)  %s%s\n', char(datetime('now', 'Format', 'eee HH:mm')), ...
    n_done, n_tot, 100 * w_done / max(w_tot, eps), m.line, eta);
end

% -------------------------------------------------------------------------
function msg = run_one_arc(arc, cells, setups, deltas, Ns, opts, out_dir)
t_arc = tic;
c = earthConstants();
edges = [];
if opts.edge_events, edges = drag_band_edges(); end
[sol, f, ref_info] = reference_study(arc, c, opts.ref_tol, [], [], edges);   % v2 by default (2026-12-09)
extra = struct();
if opts.edge_events, extra.edge_events = sol.edge_events; end
t_ref = toc(t_arc);
fm_str = "J2-J6+drag+SRP+Moon (earthConstants)";
switches = [];                         % thrust on/off times (thrust arcs only)
if isfield(sol, 's') && ~all(isnan(sol.s))
    switches = sol.t1(find(diff(sol.s) ~= 0));
    fm_str = fm_str + sprintf(" + apogee thrust %.0e m/s^2 +-%g deg", arc.thrust.acc_ms2, arc.thrust.half_deg);
end

cols = {};
ncols = {};
bounds = struct('delta', {}, 'ts', {}, 'te', {}, 'x_ts', {});
for di = 1:numel(deltas)
    [ts, te] = segments(arc.T_orb, deltas(di), arc.tm, opts.phi);
    bounds(end+1) = struct('delta', deltas(di), 'ts', ts, 'te', te, 'x_ts', ref_deval(sol, ts')'); %#ok<AGROW>
    for s = 1:numel(ts)
        g = segment_geometry(sol, ts(s), te(s), c.mu);
        H = hardness(f, sol, ts(s), te(s), Ns);
        ref = segment_reference(sol, ts(s), te(s));
        for ni = 1:numel(Ns)
            for ci = 1:numel(cells)
                mo = cell_opts(cells(ci).mopts, Ns(ni));
                mo.mgpi = setups{ci, ni};
                mo.save_pert = opts.save_nodes;   % keep a_pert at the nodes with the node data
                mo.AbsTol = opts.AbsTol;  mo.RelTol = opts.RelTol;  mo.maxIter = opts.maxIter;
                r = run_segment(f, sol, ts(s), te(s), mo, [], ref);
                e1 = NaN;  en1 = NaN;
                if opts.onestep        % one Picard step from the reference at the nodes
                    ex = @(t) ref_deval(sol, t(:)')';
                    [X1, tn1] = picard_one_step(f, setups{ci, ni}, ts(s), te(s), ex, ref.x0);
                    Xe = ex(tn1);
                    dn = vecnorm(X1(:, 1:3) - Xe(:, 1:3), 2, 2);
                    e1 = norm(X1(end, 1:3) - ref.xref(end, 1:3));  en1 = max(dn);
                end
                cols(end+1, :) = {arc.id, string(arc.regime), arc.nrev, arc.e, arc.rp_alt, arc.ra_alt, ...
                    deltas(di), Ns(ni), s, numel(ts), ts(s), te(s), string(cells(ci).name), ...
                    field_or(cells(ci), 'nodes', ""), field_or(cells(ci), 'weights', ""), field_or(cells(ci), 'basis', ""), ...
                    H(ni), g.e_osc, g.M_mid, g.r_over_rp, g.tau_p, g.has_perigee, g.r_min, ...
                    r.e_end, r.ev_end, r.x_end, r.e_int, r.ev_int, e1, en1, r.iters, r.fevals, r.converged, r.err_code, r.rho_hat, ...
                    opts.AbsTol, opts.RelTol, opts.maxIter, opts.phi, "reference-started", opts.ref_tol, string(ref_info), opts.floor_km, ...
                    fm_str}; %#ok<AGROW>
                if opts.save_nodes
                    ncols(end+1, :) = {arc.id, deltas(di), Ns(ni), s, string(cells(ci).name), ...
                        r.tn, r.X, r.Xprev, r.F, r.Fpert, r.err_hist}; %#ok<AGROW>
                end
            end
        end
    end
end
names = {'arc_id', 'regime', 'nrev', 'e_arc', 'rp_alt', 'ra_alt', 'delta', 'N', 'seg', 'n_seg', ...
         'ts', 'te', 'cell', 'nodes', 'weights', 'basis', 'H_s', 'e_osc', 'M_mid', 'r_over_rp', ...
         'tau_p', 'has_perigee', 'r_min', 'e_end', 'ev_end', 'x_end', 'e_int', 'ev_int', 'e_end_1', 'e_nodes_1', 'iters', 'fevals', ...
         'converged', 'err_code', 'rho_hat', 'AbsTol', 'RelTol', 'maxIter', 'phi', 'mode', 'ref_tol', 'reference', 'floor_km', ...
         'force_model'};
rows = cell2table(cols, 'VariableNames', names);
timing = struct('ref_s', t_ref, 'total_s', toc(t_arc));
if opts.save_nodes
    extra.nodes = cell2table(ncols, 'VariableNames', {'arc_id', 'delta', 'N', 'seg', 'cell', 'tn', 'X', 'Xprev', 'F', 'Fpert', 'err_hist'});
end
parsave(arc_file(out_dir, arc.id), rows, bounds, timing, switches, extra);
% Progress line (progress.log, and returned for the command window)
line = sprintf('arc %4d  %-4s nrev=%2d  rows=%6d  ref %.1fs  total %.1fs', ...
    arc.id, arc.regime, arc.nrev, height(rows), timing.ref_s, timing.total_s);
fid = fopen(fullfile(out_dir, 'progress.log'), 'a');
if fid > 0
    fprintf(fid, '%s  %s\n', char(datetime('now', 'Format', 'HH:mm:ss')), line);
    fclose(fid);
end
msg = struct('line', line, 'work', arc.nrev + 0.5);
end

function parsave(file, rows, bounds, timing, switches, extra)
% extra: optional variables (nodes, edge_events), saved under their field names.
if isfile(file)   % hard guard (2026-12-05): never overwrite a finished arc
    error('run_reference_started: %s exists; refusing to overwrite', file);
end
S = extra;
S.rows = rows;  S.bounds = bounds;  S.timing = timing;  S.switches = switches;
save(file, '-struct', 'S');
end

function mo = cell_opts(mo, n_nodes)
% odeMPGI options of a cell at n_nodes nodes. A cell with mopts.square = true is the
% square fit (one coefficient per node, i.e. interpolation; on CGL nodes Bai &
% Junkins's MCPI): options.N = n_nodes + 1 and options.M = n_nodes.
mo.N = n_nodes;
if isfield(mo, 'square') && mo.square
    mo.N = n_nodes + 1;  mo.M = n_nodes;
end
end

function p = arc_file(out_dir, id)
p = fullfile(out_dir, sprintf('arc_%04d.mat', id));
end

function v = field_or(s, name, default)
if isfield(s, name), v = string(s.(name)); else, v = default; end
end

function s = fill(s, name, value)
if ~isfield(s, name) || isempty(s.(name)), s.(name) = value; end
end
