function out = run_test2_bai(out_name, mode)
%RUN_TEST2_BAI  Test 2 synthetic grid with Bai's literal MCPI as an extra cell
% (2026-12-25, user). New file; run_test2, mgpi_setup and odeMPGI are unchanged.
%
%   out = run_test2_bai()             -> paper2/results/tables/test2_bai/
%   out = run_test2_bai(out_name)     -> paper2/results/tables/<out_name>/
%   out = run_test2_bai(out_name, 'smoke')  test2_grid('smoke'), checked against
%                                     tables/test2/test2_synth_smoke.csv
%
% Cells: the four cells of the 2x2 and interpolating MCPI, exactly as run_test2.m
% lines 27-34 and 55-60 (rerun to check they reproduce tables/test2/test2_synth.csv),
% plus "Bai MCPI": Bai 2010 eqs. 2.6, 2.7, 2.10-2.12, 2.22 (as bai_operator in
% tests/test_phase5.m:142-166, transcription checked by the user): N CGL nodes, N force
% coefficients from the node sum with both end nodes halved, series with only the first
% coefficient halved (mgpi_setup top_scale = 2 on the square fit), integral with the
% T_(n+1) term dropped (beta_n = F_(n-1)/(2n)). The drop is done here on the setup:
% last row of P_fwd zeroed and the boundary row rebuilt so x(-1) = x0; odeMPGI reuses
% the setup through options.mgpi (mgpi_setup_matches: same N, alphas, M, weights,
% top_scale). Max |integral matrix - bai_operator| <= 4.3e-16 for N 6-32 (scratchpad
% check, 2026-12-24).
% Grid, segment, stopping rule and error measures as run_test2 (test2_grid('full'):
% 200 problems x N 6:32; AbsTol 1e-14, RelTol 0, maxIter 500; e_end at t = 1, e_int max
% over 200 points). Refuses to overwrite its output folder.
if nargin < 1 || isempty(out_name), out_name = 'test2_bai'; end
root = paper2_paths();
td = fullfile(root, 'paper2', 'results', 'tables', out_name);
if contains(out_name, ':'), td = out_name; end   % absolute path (e.g. a smoke run elsewhere)
if isfolder(td), error('run_test2_bai: %s exists, refusing to overwrite', td); end
if nargin < 2 || isempty(mode), mode = 'full'; end
grid = test2_grid(mode);
ref_csv = 'test2_synth.csv';  if strcmp(mode, 'smoke'), ref_csv = 'test2_synth_smoke.csv'; end

cells = struct('name', {}, 'alpha', {}, 'opts', {}, 'family', {});
cells(end+1) = struct('name', "least-squares MCPI", 'alpha', 0,   'opts', struct(), 'family', "2x2");
cells(end+1) = struct('name', "CGL/CC",   'alpha', 0,   'opts', struct('weights', 'cc'), 'family', "2x2");
cells(end+1) = struct('name', "LGL/Cheb", 'alpha', 0.5, 'opts', struct('weights', 'interp', 'beta', 0), 'family', "2x2");
cells(end+1) = struct('name', "MGPI0.5",  'alpha', 0.5, 'opts', struct(), 'family', "2x2");
cells(end+1) = struct('name', "interpolating MCPI", 'alpha', 0, 'opts', struct('square', true), 'family', "reference");
cells(end+1) = struct('name', "Bai MCPI", 'alpha', 0, 'opts', struct('square', true, 'top_scale', 2, 'bai', true), 'family', "Bai");

probs = {};
for k = 1:numel(grid.runge), probs{end+1} = {'runge', grid.runge(k)}; end %#ok<AGROW>
for k = 1:numel(grid.lin),   probs{end+1} = {'peaked_linear', grid.lin(k)}; end %#ok<AGROW>
for k = 1:numel(grid.osc),   probs{end+1} = {'peaked_oscillator', grid.osc(k)}; end %#ok<AGROW>
Ns = grid.Ns;
parts = cell(numel(probs), 1);
t_run = tic;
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
            top_coef = NaN;
            if isfield(o, 'bai') && o.bai
                stp = drop_top(stp);
                o = rmfield(o, 'bai');
            end
            o.mgpi = stp;
            ws = warning('off', 'all');
            try
                [~, xo, ec, model] = odeMPGI(@(t, x) pb.f(t - 1, x), tq' + 1, pb.x0, o);   % odeMPGI time starts at 0
            catch
                ec = -3;  xo = NaN(numel(tq), pb.dim);  model = struct('iters', NaN, 'F', {{NaN}}, 'bi', NaN);
            end
            warning(ws);
            err = vecnorm(xo - xe, 2, 2);
            F = model.F{1};
            idr = NaN;
            if ec == 0
                fit_int = stp.C(end, :) * stp.P_fwd * stp.A * F;     % integral of the fit, tau in [-1, 1]
                quad = (2 / sum(stp.w)) * (stp.w' * F);
                idr = max(abs(fit_int - quad));
                top_coef = max(abs(model.bi(1, end, :)), [], 'all');  % T_(n+1) coefficient used (0 for Bai)
            end
            p = probs{ip}{2};
            rows(end+1, :) = {string(probs{ip}{1}), fieldval(p, 'a'), fieldval(p, 't0'), fieldval(p, 'k0'), ...
                fieldval(p, 'w0'), fieldval(p, 'b'), cells(ic).name, cells(ic).family, N, ...
                err(end), max(err), model.iters(1), ec == 0, stp.w_min, idr, top_coef}; %#ok<AGROW>
        end
    end
    parts{ip} = rows;
end
fprintf('run: %.1f min\n', toc(t_run) / 60);
T = cell2table(vertcat(parts{:}), 'VariableNames', {'problem', 'a', 't0', 'k0', 'w0', 'b', 'cell', 'family', 'N', ...
    'e_end', 'e_int', 'iters', 'converged', 'w_min', 'id_res', 'top_coef'});
T.AbsTol = repmat(1e-14, height(T), 1);  T.RelTol = zeros(height(T), 1);  T.maxIter = repmat(500, height(T), 1);
T.mode = repmat("single segment, t in [-1,1]", height(T), 1);
mkdir(td);
writetable(T, fullfile(td, 'test2_synth_bai.csv'));
out.T = T;

%% Check 1: the rerun cells reproduce tables/test2/test2_synth.csv exactly (as written)
R = readtable(fullfile(td, 'test2_synth_bai.csv'), 'TextType', 'string');
O = readtable(fullfile(root, 'paper2', 'results', 'tables', 'test2', ref_csv), 'TextType', 'string');
keys = {'problem', 'a', 't0', 'k0', 'w0', 'b', 'cell', 'N'};
vals = {'e_end', 'e_int', 'iters', 'converged', 'w_min', 'id_res'};
Rr = R(R.cell ~= "Bai MCPI", :);
O = O(ismember(O.cell, unique(Rr.cell)), :);
for k = ["k0" "w0" "b" "t0" "a"], Rr.(k)(isnan(Rr.(k))) = -1;  O.(k)(isnan(O.(k))) = -1; end   % join on NaN keys
J = innerjoin(Rr(:, [keys vals]), O(:, [keys vals]), 'Keys', keys);
fprintf('CHECK rows: rerun %d, original (same cells) %d, joined %d\n', height(Rr), height(O), height(J));
ndiff = 0;
for v = string(vals)
    a1 = J.(v + "_left");  a2 = J.(v + "_right");
    d = ~(a1 == a2 | (isnan(a1) & isnan(a2)));
    fprintf('CHECK %-9s differing rows: %d\n', v, nnz(d));
    ndiff = ndiff + nnz(d);
end
out.reproduced = height(J) == height(Rr) && height(J) == height(O) && ndiff == 0;
fprintf('CHECK reproduced exactly: %d\n', out.reproduced);
B = T(T.cell == "Bai MCPI" & T.converged, :);
fprintf('CHECK Bai: largest |T_(n+1) coefficient| over %d converged rows: %.1e\n', height(B), max(B.top_coef));
if ~out.reproduced
    fprintf('Rerun does not reproduce test2_synth.csv; summary not written.\n');
    return
end

%% Summary (only when the rerun reproduces): three cells and Bai, by a and parity
T.parity = repmat("even", height(T), 1);  T.parity(mod(T.N, 2) == 1) = "odd";
show = ["least-squares MCPI" "interpolating MCPI" "MGPI0.5" "Bai MCPI"];
S = T(ismember(T.cell, show), :);
[g, G] = findgroups(S(:, {'cell', 'a', 'parity'}));
G.n = splitapply(@numel, S.e_end, g);
G.converged_pct = splitapply(@(c) 100 * mean(c), S.converged, g);
G.median_iters = splitapply(@(it, c) median(it(c)), S.iters, S.converged, g);
G.median_e_end = splitapply(@(e, c) median(e(c)), S.e_end, S.converged, g);
G.median_e_int = splitapply(@(e, c) median(e(c)), S.e_int, S.converged, g);
writetable(G, fullfile(td, 'by_cell_a_parity.csv'));
[g, H] = findgroups(S(:, {'cell'}));
H.n = splitapply(@numel, S.e_end, g);
H.converged_pct = splitapply(@(c) 100 * mean(c), S.converged, g);
H.median_iters = splitapply(@(it, c) median(it(c)), S.iters, S.converged, g);
writetable(H, fullfile(td, 'by_cell.csv'));
% decades gained over Bai, paired on (problem, parameters, N): both converged and not
% both below 1e-13, errors floored at 1e-13 (as ref_compare in analyze_test2.m:248-264)
fl = 1e-13;
for k = ["k0" "w0" "b"], S.(k)(isnan(S.(k))) = -1; end
Bk = S(S.cell == "Bai MCPI", [keys {'parity', 'e_end', 'e_int', 'converged'}]);
D = table();
for c = ["MGPI0.5" "interpolating MCPI" "least-squares MCPI"]
    X = S(S.cell == c, [keys {'e_end', 'e_int', 'converged'}]);
    J = innerjoin(Bk, X, 'Keys', setdiff(keys, {'cell'}), 'LeftVariables', [setdiff(keys, {'cell'}) {'parity', 'e_end', 'e_int', 'converged'}], 'RightVariables', {'e_end', 'e_int', 'converged'});
    J.Properties.VariableNames(end-5:end) = {'eb_end', 'eb_int', 'cb', 'ex_end', 'ex_int', 'cx'};
    J = J(J.cb & J.cx, :);
    for m = ["end" "int"]
        eb = J.("eb_" + m);  ex = J.("ex_" + m);
        k = ~(eb < fl & ex < fl);
        Q = J(k, {'a', 'parity'});  Q.dec = log10(max(eb(k), fl)) - log10(max(ex(k), fl));
        [g, Gq] = findgroups(Q(:, {'a', 'parity'}));
        Gq.cell = repmat(c, height(Gq), 1);  Gq.measure = repmat("e_" + m, height(Gq), 1);
        Gq.n = splitapply(@numel, Q.dec, g);
        Gq.median_decades_over_Bai = splitapply(@median, Q.dec, g);
        Gq.n_pairs_both_converged = repmat(height(J), height(Gq), 1);
        D = [D; Gq]; %#ok<AGROW>
    end
end
writetable(D, fullfile(td, 'decades_over_bai.csv'));
out.G = G;  out.H = H;  out.D = D;
format shortG;  disp(H);  disp(G);  disp(D);
end

function stp = drop_top(stp)
% Bai's beta_n = F_(n-1)/(2n): drop the T_(n+1) term of the integrated series and
% rebuild the boundary row (x(-1) = x0) without it. P_fwd = (I - [Cm1; 0]) S, so row 1
% is -Cm1(2:end) * S(2:end, :); C(1, :) is the basis at tau = -1.
P = stp.P_fwd;
P(end, :) = 0;
P(1, :) = -stp.C(1, 2:end) * P(2:end, :);
stp.P_fwd = P;
end

function v = fieldval(p, name)
if isfield(p, name), v = p.(name); else, v = NaN; end
end
