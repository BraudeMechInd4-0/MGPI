function T = test1_values(run_dirs, cellname)
%TEST1_VALUES  Step B of the plan of 2026-12-12: the Test 1 numbers of planv4 3.1 from
% the least-squares MCPI rows of Test 0, on refv1 and refv2 side by side.
%
%   T = test1_values()      run_dirs {'test0v3', 'test0v3_refv2'}, "least-squares MCPI"
%
% Per run and regime (converged rows unless stated): p50 and p90 of H_s; p10 and p50 of
% e_end (the low end is the "plateau"); median rho_hat; median iterations;
% non-converged %. HEO at N = 16, perigee segments vs the rest: median H_s, median
% e_end (planv4: 6.3e-5 vs 6.8e-15; 1.2e-2 vs 3.1e-10 km). HEO perigee, delta 4:
% median rho_hat (planv4: 0.37 to 0.45). Only e_end can depend on the reference.
% Writes tables/test1/<last run_dir>/test1_by_regime.csv and test1_heo_perigee.csv.
% Other methods (cellname not "least-squares MCPI") write to tables/test1/<last run_dir>/<cellname>/.

if nargin < 1 || isempty(run_dirs), run_dirs = {'test0v3', 'test0v3_refv2'}; end
if nargin < 2 || isempty(cellname), cellname = "least-squares MCPI"; end
base = fullfile(paper2_paths(), 'paper2', 'results');
A = table();  P = table();
for r = 1:numel(run_dirs)
    rd = run_dirs{r};
    fl = dir(fullfile(base, rd, 'arc_*.mat'));
    nm = fullfile({fl.folder}, {fl.name});
    parts = cell(numel(nm), 1);
    parfor k = 1:numel(nm)
        L = load(nm{k}, 'rows');
        R = L.rows(string(L.rows.cell) == cellname, {'regime', 'delta', 'N', 'H_s', 'has_perigee', 'e_end', 'rho_hat', 'iters', 'converged'});
        R.regime = string(R.regime);
        parts{k} = R;
    end
    R = vertcat(parts{:});
    fprintf('%s  test1 %s: %d %s rows from %d arcs\n', stamp(), rd, height(R), cellname, numel(nm));
    cv = R.converged;
    [g, G] = findgroups(R(:, {'regime'}));
    G.run = repmat(string(rd), height(G), 1);
    G.n = splitapply(@numel, R.N, g);
    G.nonconv_pct = splitapply(@(c) 100 * mean(~c), cv, g);
    G.H_s_p50 = splitapply(@(x, c) median(x(c)), R.H_s, cv, g);
    G.H_s_p90 = splitapply(@(x, c) prctile(x(c), 90), R.H_s, cv, g);
    G.e_end_p10 = splitapply(@(x, c) prctile(x(c), 10), R.e_end, cv, g);
    G.e_end_p50 = splitapply(@(x, c) median(x(c)), R.e_end, cv, g);
    G.rho_p50 = splitapply(@(x, c) median(x(c), 'omitnan'), R.rho_hat, cv, g);
    G.iters_p50 = splitapply(@(x, c) median(x(c)), R.iters, cv, g);
    A = [A; G]; %#ok<AGROW>
    h = R.regime == "HEO" & cv;
    for pg = [true false]
        m = h & R.N == 16 & R.has_perigee == pg;
        m4 = h & R.delta == 4 & R.has_perigee == pg;
        P = [P; table(string(rd), pg, sum(m), median(R.H_s(m)), median(R.e_end(m)), median(R.rho_hat(m4), 'omitnan'), ...
            'VariableNames', {'run', 'has_perigee', 'n_N16', 'H_s_p50_N16', 'e_end_p50_N16', 'rho_p50_delta4'})]; %#ok<AGROW>
    end
end
td = fullfile(base, 'tables', 'test1', run_dirs{end});
if cellname ~= "least-squares MCPI", td = fullfile(td, matlab.lang.makeValidName(cellname)); end   % never overwrite the l.s. MCPI tables
if ~isfolder(td), mkdir(td); end
writetable(A, fullfile(td, 'test1_by_regime.csv'));
writetable(P, fullfile(td, 'test1_heo_perigee.csv'));
fprintf('\nTest 1 by regime (%s):\n', cellname);  disp(A);
fprintf('HEO perigee vs rest (N = 16), and rho at delta 4:\n');  disp(P);
T.by_regime = A;  T.heo = P;
end

function s = stamp(), s = char(datetime('now', 'Format', 'eee HH:mm')); end
