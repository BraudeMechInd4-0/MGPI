function [P, timing, setup] = collect_pairs(out_dir, cellA, cellB)
%COLLECT_PAIRS  Pair two cells of a run_reference_started run, arc by arc.
%
%   [P, timing, setup] = collect_pairs(out_dir, "MCPI", "MGPI0.5")
%
% Memory-lean alternative to collect_results for full runs: each arc file is
% paired (cellA row joined with the cellB row of the same delta, N, seg) and
% reduced to numeric columns before concatenation. cellB columns get prefix g_.
% regime is categorical. setup is a one-row table of the run's constant setup
% columns (AbsTol, RelTol, maxIter, mode, ref_tol, reference, floor_km,
% force_model), taken from the first arc file.

root = paper2_paths();
if ~(numel(out_dir) > 1 && (out_dir(2) == ':' || out_dir(1) == filesep))
    out_dir = fullfile(root, 'paper2', 'results', out_dir);
end
files = dir(fullfile(out_dir, 'arc_*.mat'));
names = fullfile({files.folder}, {files.name});
parts = cell(numel(names), 1);
tim = zeros(numel(names), 3);
keepA = {'arc_id', 'nrev', 'e_arc', 'rp_alt', 'ra_alt', 'delta', 'N', 'seg', 'n_seg', 'ts', 'te', ...
         'H_s', 'e_osc', 'M_mid', 'r_over_rp', 'tau_p', 'has_perigee', 'r_min', ...
         'e_end', 'e_int', 'iters', 'fevals', 'converged', 'rho_hat', 'floor_km'};
keepB = {'e_end', 'e_int', 'iters', 'fevals', 'converged', 'rho_hat'};
key = {'delta', 'N', 'seg'};
parfor k = 1:numel(names)
    S = load(names{k}, 'rows', 'timing');
    R = S.rows;
    A = R(R.cell == cellA, [keepA, {'regime'}]);
    B = R(R.cell == cellB, [key, keepB]);
    B.Properties.VariableNames(numel(key)+1:end) = strcat('g_', keepB);
    Pk = innerjoin(A, B, 'Keys', key);
    Pk.regime = categorical(Pk.regime);
    parts{k} = Pk;
    tim(k, :) = [R.arc_id(1), S.timing.ref_s, S.timing.total_s];
end
P = vertcat(parts{:});
timing = array2table(tim, 'VariableNames', {'arc_id', 'ref_s', 'total_s'});
S = load(names{1}, 'rows');
setup = S.rows(1, {'AbsTol', 'RelTol', 'maxIter', 'mode', 'ref_tol', 'reference', 'floor_km', 'force_model'});
end
