function T = run_test2_onestep(grid, out_name)
%RUN_TEST2_ONESTEP  Test 2, one Picard step from the exact solution (plan v3,
% section 3.4), on the synthetic problems, in the nodes x weights 2x2.
%
%   T = run_test2_onestep(test2_grid('full'), 'test2_onestep')
%
% Per (problem, parameters, cell, N): the state after one Picard step started from
% the exact solution at the nodes (picard_one_step), against the exact solution:
% e_end_1 (at the segment end) and e_nodes_1 (max over the nodes). Same problems,
% segment (t in [-1, 1]) and cells as run_test2; no iteration, so it always exists.
% At even N the endpoint of this step is the measure-1 interpolatory rule whatever
% the weights (section 3.3 B), so a weights effect in the converged iteration at even
% N that is absent here comes through the interior (the Picard coupling).
% Writes tables/test2/<out_name>.csv.

cells = struct('name', {}, 'alpha', {}, 'opts', {});
cells(end+1) = struct('name', "least-squares MCPI", 'alpha', 0,   'opts', struct());
cells(end+1) = struct('name', "CGL/CC",   'alpha', 0,   'opts', struct('weights', 'cc'));
cells(end+1) = struct('name', "LGL/Cheb", 'alpha', 0.5, 'opts', struct('weights', 'interp', 'beta', 0));
cells(end+1) = struct('name', "MGPI0.5",  'alpha', 0.5, 'opts', struct());
cells(end+1) = struct('name', "interpolating MCPI", 'alpha', 0, 'opts', struct('square', true));   % reference (Clenshaw-Curtis collocation)
probs = {};
for k = 1:numel(grid.runge), probs{end+1} = {'runge', grid.runge(k)}; end %#ok<AGROW>
for k = 1:numel(grid.lin),   probs{end+1} = {'peaked_linear', grid.lin(k)}; end %#ok<AGROW>
for k = 1:numel(grid.osc),   probs{end+1} = {'peaked_oscillator', grid.osc(k)}; end %#ok<AGROW>
Ns = grid.Ns;
parts = cell(numel(probs), 1);
parfor ip = 1:numel(probs)
    pb = synth_problem(probs{ip}{1}, probs{ip}{2});
    p = probs{ip}{2};
    rows = {};
    for ic = 1:numel(cells)
        for N = Ns
            o = cells(ic).opts;  Nc = N;
            if isfield(o, 'square') && o.square, Nc = N + 1;  o.M = N; end   % N nodes, N coefficients
            stp = mgpi_setup(Nc, cells(ic).alpha, o);
            X1 = picard_one_step(pb.f, stp, -1, 1, pb.exact, pb.x0);
            Xe = pb.exact(stp.tau(:));
            en = vecnorm(X1 - Xe, 2, 2);
            rows(end+1, :) = {string(probs{ip}{1}), fv(p, 'a'), fv(p, 't0'), fv(p, 'k0'), fv(p, 'w0'), fv(p, 'b'), ...
                cells(ic).name, N, en(end), max(en)}; %#ok<AGROW>
        end
    end
    parts{ip} = rows;
end
T = cell2table(vertcat(parts{:}), 'VariableNames', {'problem', 'a', 't0', 'k0', 'w0', 'b', 'cell', 'N', 'e_end_1', 'e_nodes_1'});
T.mode = repmat("one Picard step from the exact solution, t in [-1,1]", height(T), 1);
if nargin > 1 && ~isempty(out_name)
    d = fullfile(paper2_paths(), 'paper2', 'results', 'tables', 'test2');
    if ~isfolder(d), mkdir(d); end
    writetable(T, fullfile(d, [out_name '.csv']));
end
end

function v = fv(p, name)
if isfield(p, name), v = p.(name); else, v = NaN; end
end
