function res = run_segment(f, sol, ts, te, mopts, n_pts, ref)
%RUN_SEGMENT  One reference-started segment: odeMPGI over [ts, te] starting from
% the reference state at ts, compared with the reference.
%
%   res = run_segment(f, sol, ts, te, mopts)
%   res = run_segment(f, sol, ts, te, mopts, n_pts)
%
% f      force model (absolute time), e.g. from reference_arc
% sol    reference solution structure (deval)
% mopts  odeMPGI options for the arm: alpha, N, and any of the mgpi_setup options;
%        a precomputed mopts.mgpi is reused. AbsTol/RelTol/maxIter default to the
%        study's strict rule (1e-9, 0, 2000); Sec and trace are set here.
% n_pts  number of equidistant comparison points including both ends (200)
% ref    optional, from segment_reference(sol, ts, te, n_pts): the reference start
%        state and comparison states, computed once per segment and shared by all
%        arms and N (saves a deval per call)
%
% Time is shifted so that odeMPGI integrates over [0, te-ts] with
% f_s(t, x) = f(t + ts, x). The guess is odeMPGI's own (start state repeated).
%
% res fields: e_end, ev_end (position/velocity error at te), e_int, ev_int (max
% over the n_pts points), iters, fevals, converged, err_code, rho_hat, err_hist,
% and the node data from the trace: tn (absolute node times), X (node states of the
% last iterate), Xprev (the iterate F was evaluated at), F (force at the nodes), and
% Fpert (non-gravitational acceleration at the nodes, same evaluation as F; only with
% mopts.save_pert, which needs a force function with a second output).

if nargin < 6 || isempty(n_pts), n_pts = 200; end
if ~isfield(mopts, 'AbsTol'),  mopts.AbsTol  = 1e-9; end
if ~isfield(mopts, 'RelTol'),  mopts.RelTol  = 0;    end
if ~isfield(mopts, 'maxIter'), mopts.maxIter = 2000; end
h = te - ts;
mopts.Sec   = h;
mopts.trace = true;

f_s = @(t, x) f(t + ts, x);
if nargin < 7 || isempty(ref)
    ref = segment_reference(sol, ts, te, n_pts);
end
x0 = ref.x0;  tq = ref.tq;  xref = ref.xref;

if isfield(mopts, 'M') && ~isempty(mopts.M)
    n_nodes = mopts.M;
else
    n_nodes = mopts.N;
end

ws = warning('off', 'all');
try
    [~, xout, ec, model] = odeMPGI(f_s, tq, x0, mopts);
catch
    ec = -3; xout = NaN(1, 6); model = struct('iters', 0, 'err_hist', {{[]}});
end
warning(ws);

res.err_code  = ec;
res.converged = (ec == 0);
res.iters     = model.iters(1);
res.fevals    = res.iters * n_nodes;
res.err_hist  = [];
if isfield(model, 'err_hist') && ~isempty(model.err_hist)
    res.err_hist = model.err_hist{1};
end
res.rho_hat = contraction(res.err_hist);
res.tn = [];  res.X = [];  res.Xprev = [];  res.F = [];  res.Fpert = [];
if isfield(model, 'X') && ~isempty(model.X)
    res.tn = model.tn{1} + ts;  res.X = model.X{1};  res.Xprev = model.Xprev{1};  res.F = model.F{1};
end
if isfield(model, 'Fpert') && ~isempty(model.Fpert)
    res.Fpert = model.Fpert{1};   % non-gravitational acceleration at the nodes (mopts.save_pert)
end
res.x_end = NaN(1, 6);              % end state at te, stored so a new reference needs no rerun (2026-12-09)
if res.converged
    res.x_end = xout(end, 1:6);
    dr = vecnorm(xout(:, 1:3) - xref(:, 1:3), 2, 2);
    dv = vecnorm(xout(:, 4:6) - xref(:, 4:6), 2, 2);
    res.e_end  = dr(end);   res.ev_end = dv(end);
    res.e_int  = max(dr);   res.ev_int = max(dv);
else
    res.e_end = NaN; res.ev_end = NaN; res.e_int = NaN; res.ev_int = NaN;
end
end

function rho = contraction(hist)
% Median ratio of consecutive correction norms over the last three steps.
hist = hist(:);
hist = hist(hist > 0);
if numel(hist) < 2
    rho = NaN;
    return
end
r = hist(2:end) ./ hist(1:end-1);
rho = median(r(max(1, end-2):end));
end
