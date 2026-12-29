function [G, H] = rho_check_test0(run_dir, rho_cut, floor_km, tname)
%RHO_CHECK_TEST0  Slow Picard contraction in the Test 0 rows (read-only).
%
%   [G, H] = rho_check_test0()     run_dir 'test0v3_refv2', rho_cut 0.97, floor 3e-8 km
%
% G, per regime x delta x method (cell): rows, converged, non-converged %, converged
% rows with rho_hat > rho_cut (count and % of converged), and of those the % with
% e_end above the floor; for comparison the % above the floor of all converged rows
% and of converged rows with rho_hat <= rho_cut. rho_hat = NaN rows counted apart.
% H, per regime x method: non-converged %.
% -> paper2/results/tables/rho_check/<run_dir>/{by_regime_delta_method,
%    nonconv_by_regime_method}.csv; refuses to overwrite.
% tname (optional, 2026-12-24): folder name under tables/rho_check/ in place of run_dir
% (or an absolute path), for the floor 1e-8 re-analysis.
if nargin < 1 || isempty(run_dir),  run_dir = 'test0v3_refv2'; end
if nargin < 2 || isempty(rho_cut),  rho_cut = 0.97; end
if nargin < 3 || isempty(floor_km), floor_km = 3e-8; end
base = fullfile(paper2_paths(), 'paper2', 'results');
td = fullfile(base, 'tables', 'rho_check', run_dir);
if nargin >= 4 && ~isempty(tname)
    td = fullfile(base, 'tables', 'rho_check', tname);
    if contains(tname, ':'), td = tname; end
end
if isfolder(td), error('rho_check_test0: %s exists, refusing to overwrite', td); end
fl = dir(fullfile(base, run_dir, 'arc_*.mat'));
nm = fullfile({fl.folder}, {fl.name});
if isempty(gcp('nocreate')), parpool('Processes', 4); end
t0 = tic;
parts = cell(numel(nm), 1);
parfor k = 1:numel(nm)
    L = load(nm{k}, 'rows');
    R = L.rows(:, {'regime', 'delta', 'cell', 'e_end', 'rho_hat', 'converged'});
    R.regime = string(R.regime);  R.cell = string(R.cell);
    parts{k} = R;
end
R = vertcat(parts{:});
fprintf('rho_check_test0 %s: %d rows from %d arcs (%.0f s)\n', run_dir, height(R), numel(nm), toc(t0));
cv = R.converged == 1;
slow = cv & R.rho_hat > rho_cut;
fast = cv & R.rho_hat <= rho_cut;
above = R.e_end > floor_km;
[g, G] = findgroups(R(:, {'regime', 'delta', 'cell'}));
G.rows = splitapply(@numel, cv, g);
G.converged = splitapply(@sum, cv, g);
G.nonconv_pct = 100 * (1 - G.converged ./ G.rows);
G.rho_nan_conv = splitapply(@(c, r) sum(c & isnan(r)), cv, R.rho_hat, g);
G.n_rho_above = splitapply(@sum, slow, g);
G.pct_rho_above = 100 * G.n_rho_above ./ G.converged;
G.n_rho_above_e_above_floor = splitapply(@(s, a) sum(s & a), slow, above, g);
G.pct_of_slow_e_above_floor = 100 * G.n_rho_above_e_above_floor ./ G.n_rho_above;
G.pct_of_fast_e_above_floor = 100 * splitapply(@(s, a) sum(s & a), fast, above, g) ./ splitapply(@sum, fast, g);
G.pct_of_conv_e_above_floor = 100 * splitapply(@(s, a) sum(s & a), cv, above, g) ./ G.converged;
[h, H] = findgroups(R(:, {'regime', 'cell'}));
H.rows = splitapply(@numel, cv, h);
H.nonconv = splitapply(@(c) sum(~c), cv, h);
H.nonconv_pct = 100 * H.nonconv ./ H.rows;
H.n_rho_above = splitapply(@sum, slow, h);
H.pct_rho_above = 100 * H.n_rho_above ./ (H.rows - H.nonconv);
H.pct_of_slow_e_above_floor = 100 * splitapply(@(s, a) sum(s & a), slow, above, h) ./ H.n_rho_above;
mkdir(td);
writetable(G, fullfile(td, 'by_regime_delta_method.csv'));
writetable(H, fullfile(td, 'nonconv_by_regime_method.csv'));
disp(H);
fprintf('rho_check_test0: rho_cut %.2f, floor %.0e km, %.0f s\n', rho_cut, floor_km, toc(t0));
end
