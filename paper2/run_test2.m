function T = run_test2(grid, out_name)
%RUN_TEST2  Test 2 (synthetic): nodes x weights, identity check, node continuum.
%
%   T = run_test2(grid)              grid: struct of parameter lists (see below)
%   T = run_test2(grid, out_name)    also write tables/test2/<out_name>.csv
%
% grid fields (all required; nothing is defaulted, values are set by the user):
%   Ns          node counts, e.g. 6:2:32
%   runge       struct array of (a, t0)
%   lin         struct array of (a, t0, k0)
%   osc         struct array of (a, t0, w0, b)
%   continuum   alpha_n values for 2d, e.g. [-0.25 0 0.25 0.5 0.75 1]
%
% Cells, one segment t in [-1, 1] (Sec = 2), strict stopping (AbsTol 1e-14,
% RelTol 0, maxIter 500), guess = start state repeated (odeMPGI's own):
%   2a/2b  CGL/Cheb (= MCPI), CGL/CC (measure 1), LGL/Cheb (Chebyshev-measure
%          interpolatory weights on LGL nodes), LGL/Leg (= MGPI 0.5)
%   2d     GGL(alpha_n) nodes with their own weights, and with measure-1 weights
%          (Legendre basis throughout: the basis does not change the result, 2c)
% Per (problem, parameters, cell, N): e_end, e_int (max over 200 points), iters,
% converged, w_min, and the identity residual
%   id_res = | integral of the fit of f over [-1,1]  -  (2/sum(w)) * sum_j w_j f(tau_j) |
% with f = the force at the converged state (exact identity expected in
% measure-1 cells; not in Chebyshev-measure cells).

cells = struct('name', {}, 'alpha', {}, 'opts', {}, 'family', {});
cells(end+1) = struct('name', "least-squares MCPI", 'alpha', 0,   'opts', struct(), 'family', "2x2");
cells(end+1) = struct('name', "CGL/CC",   'alpha', 0,   'opts', struct('weights', 'cc'), 'family', "2x2");
cells(end+1) = struct('name', "LGL/Cheb", 'alpha', 0.5, 'opts', struct('weights', 'interp', 'beta', 0), 'family', "2x2");
cells(end+1) = struct('name', "MGPI0.5",  'alpha', 0.5, 'opts', struct(), 'family', "2x2");
% reference cell: interpolating MCPI (exact interpolation on CGL nodes, one
% coefficient per node) = Clenshaw-Curtis collocation; not part of the 2x2. Labels as
% in picard_methods (MGPI_mcpi_variants_for_code.md, 2026-12-03)
cells(end+1) = struct('name', "interpolating MCPI", 'alpha', 0, 'opts', struct('square', true), 'family', "reference");
for an = grid.continuum
    cells(end+1) = struct('name', sprintf("GGL(%g)/own", an), 'alpha', 0.5, ...
        'opts', struct('alpha_nodes', an), 'family', "continuum"); %#ok<AGROW>
    cells(end+1) = struct('name', sprintf("GGL(%g)/meas1", an), 'alpha', 0.5, ...
        'opts', struct('alpha_nodes', an, 'weights', 'interp', 'beta', 0.5), 'family', "continuum"); %#ok<AGROW>
end

probs = {};
for k = 1:numel(grid.runge), probs{end+1} = {'runge', grid.runge(k)}; end %#ok<AGROW>
for k = 1:numel(grid.lin),   probs{end+1} = {'peaked_linear', grid.lin(k)}; end %#ok<AGROW>
for k = 1:numel(grid.osc),   probs{end+1} = {'peaked_oscillator', grid.osc(k)}; end %#ok<AGROW>
Ns = grid.Ns;
parts = cell(numel(probs), 1);
parfor ip = 1:numel(probs)
    pb = synth_problem(probs{ip}{1}, probs{ip}{2});
    tq = linspace(-1, 1, 200)';
    xe = pb.exact(tq);
    rows = {};
    for ic = 1:numel(cells)
        for N = Ns
            o = cells(ic).opts;
            o.alpha = cells(ic).alpha;  o.N = N;  o.Sec = 2;
            o.AbsTol = 1e-14;  o.RelTol = 0;  o.maxIter = 500;  o.trace = true;
            if isfield(o, 'square') && o.square, o.N = N + 1;  o.M = N; end   % N nodes, N coefficients
            stp = mgpi_setup(o.N, o.alpha, o);
            o.mgpi = stp;
            ws = warning('off', 'all');
            try
                [~, xo, ec, model] = odeMPGI(@(t, x) pb.f(t - 1, x), tq' + 1, pb.x0, o);   % odeMPGI time starts at 0
            catch
                ec = -3;  xo = NaN(numel(tq), pb.dim);  model = struct('iters', NaN, 'F', {{NaN}});
            end
            warning(ws);
            err = vecnorm(xo - xe, 2, 2);
            F = model.F{1};
            idr = NaN;
            if ec == 0
                fit_int = stp.C(end, :) * stp.P_fwd * stp.A * F;     % integral of the fit, tau in [-1, 1]
                quad = (2 / sum(stp.w)) * (stp.w' * F);
                idr = max(abs(fit_int - quad));
            end
            p = probs{ip}{2};
            rows(end+1, :) = {string(probs{ip}{1}), fieldval(p, 'a'), fieldval(p, 't0'), fieldval(p, 'k0'), ...
                fieldval(p, 'w0'), fieldval(p, 'b'), cells(ic).name, cells(ic).family, N, ...
                err(end), max(err), model.iters(1), ec == 0, stp.w_min, idr}; %#ok<AGROW>
        end
    end
    parts{ip} = rows;
end
T = cell2table(vertcat(parts{:}), 'VariableNames', {'problem', 'a', 't0', 'k0', 'w0', 'b', 'cell', 'family', 'N', ...
    'e_end', 'e_int', 'iters', 'converged', 'w_min', 'id_res'});
T.AbsTol = repmat(1e-14, height(T), 1);  T.RelTol = zeros(height(T), 1);  T.maxIter = repmat(500, height(T), 1);
T.mode = repmat("single segment, t in [-1,1]", height(T), 1);
if nargin > 1 && ~isempty(out_name)
    d = fullfile(paper2_paths(), 'paper2', 'results', 'tables', 'test2');
    if ~isfolder(d), mkdir(d); end
    writetable(T, fullfile(d, [out_name '.csv']));
end
end

function v = fieldval(p, name)
if isfield(p, name), v = p.(name); else, v = NaN; end
end
