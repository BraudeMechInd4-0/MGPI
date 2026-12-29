function run_thrust(arc_idx, out, methods)
%RUN_THRUST  Thrust family: reference-started segments of the 500 thrust arcs,
% least-squares MCPI vs MGPI 0.5 (picard_methods), over delta {4,8,16,32} x N
% {8,9,12,13,16,17,24,25} (odd counts added 2026-12-03), strict rule as Test 0; the
% arcs come from arcs_thrust.mat. The node data include the non-gravitational
% acceleration at the nodes (Fpert: drag + SRP + thrust), from the integrator's own
% force evaluations (odeMPGI save_pert). About 8.5 h on 4 workers.
%
%   run_thrust()                 all 500 arcs -> paper2/results/thrust/
%   run_thrust(idx, out)         a subset, to another folder (tests, pilots)
%   run_thrust(idx, out, methods) other methods (picard_methods names); added 2026-12-23 for
%                                the interpolating MCPI thrust run (default unchanged)
%
% Saves the node data for the detector ablation (opts.save_nodes): per segment
% and cell, the node times, the node states of the last two Picard iterates, the
% force at the nodes from the last iteration, and the correction history.
% The reference is split at the thrust switches; the switch times are saved per
% arc (`switches`). Drag band-edge crossings are recorded with non-terminal ode
% events (same step sequence as without them) and saved per arc (`edge_events`:
% t, edge, adrag). Floor recorded in the rows: 3e-8 km (plan v2, 2026-12-01).

root = paper2_paths();
arcs_file = fullfile(root, 'paper2', 'results', 'arcs_thrust.mat');
S = load(arcs_file, 'arcs');
if nargin < 1 || isempty(arc_idx), arc_idx = 1:numel(S.arcs); end
if nargin < 2 || isempty(out),     out = 'thrust';            end

if nargin < 3 || isempty(methods), methods = ["least-squares MCPI" "MGPI0.5"]; end
cells = picard_methods(methods);   % labels as everywhere (2026-12-03)
opts = struct('arcs_file', arcs_file, 'save_nodes', true, 'edge_events', true, 'floor_km', 3e-8);
t = tic;
% Node counts: even and odd (decided 2026-12-03, for the detector tests)
run_reference_started(out, arc_idx, cells, [4 8 16 32], [8 9 12 13 16 17 24 25], opts);
fprintf('run_thrust: %d arcs in %.0f s\n', numel(arc_idx), toc(t));
end
