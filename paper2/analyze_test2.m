function out = analyze_test2(synth_name, arcs_dir, onestep_name, floor_km, out_prefix, out_dir)
%ANALYZE_TEST2  Test 2 summaries (plan v3, section 4): convergence slopes per cell,
% fitted separately for even and odd node counts; identity residuals; real arcs
% by H_s decade, with band-edge-crossing segments as a separate group.
%
%   out = analyze_test2('test2_synth', 'test2_arcs')
%   out = analyze_test2(synth_name, arcs_dir)      either may be '' to skip
%
% Synthetic (tables/test2/<synth_name>.csv from run_test2): per (problem,
% parameters, cell, parity), the slope of log10 e_end and of log10 e_int against
% the node count N (least squares over the points above 1e-13, the double
% precision floor of these problems), and the number of points used. Identity:
% max id_res per (cell, parity).
% Real arcs (run_test2_arcs): segments binned by decade of H_s at N = 16 (MCPI
% rows); only decades where MCPI's median e_end at N = 16 is at least 10x the
% floor (3e-8 km); up to 200 segments per decade (seed 7); crossing segments
% (cached crossing table) a separate group. Per (group, decade, cell, parity):
% slope of median log10 e_end against N, median e_end per N, and the median
% ratio e_end(MCPI) / e_end(cell) per N.
% Writes tables/test2/<synth_name>_slopes.csv, _identity.csv, and
% tables/test2/<arcs_dir>_slopes.csv, _by_N.csv.
% floor_km, out_prefix, out_dir (optional, 2026-12-24; real arcs only): the floor (default
% 3e-8 km; the decade cut is 10x it), the file-name prefix (default arcs_dir) and the
% folder (default tables/test2); with out_prefix the files must not exist yet.

if nargin < 1, synth_name = 'test2_synth'; end
if nargin < 2, arcs_dir = 'test2_arcs'; end
if nargin < 3, onestep_name = [char(synth_name) '_onestep']; end   % '' to skip
if nargin < 4 || isempty(floor_km), floor_km = 3e-8; end
if nargin < 5 || isempty(out_prefix), out_prefix = ''; end
if nargin < 6, out_dir = ''; end
root = paper2_paths();
td = fullfile(root, 'paper2', 'results', 'tables', 'test2');
if ~isfolder(td), mkdir(td); end
out = struct();

%% Synthetic
if ~isempty(synth_name)
    T = readtable(fullfile(td, [synth_name '.csv']), 'TextType', 'string');
    T.parity = repmat("even", height(T), 1);  T.parity(mod(T.N, 2) == 1) = "odd";
    keys = {'problem', 'a', 't0', 'k0', 'w0', 'b', 'cell', 'family', 'parity'};
    for k = {'k0', 'w0', 'b'}, T.(k{1})(isnan(T.(k{1}))) = -1; end      % NaN keys do not group
    [gid, S] = findgroups(T(:, keys));
    S.slope_end = splitapply(@slope, T.N, T.e_end, T.converged, gid);
    S.slope_int = splitapply(@slope, T.N, T.e_int, T.converged, gid);
    S.n_points  = splitapply(@(n, e, c) sum(c & e > 1e-13), T.N, T.e_end, T.converged, gid);
    S.min_e_end = splitapply(@(e) min(e), T.e_end, gid);
    S.not_converged = splitapply(@(c) sum(~c), T.converged, gid);
    writetable(S, fullfile(td, [synth_name '_slopes.csv']));
    [g2, I] = findgroups(T(:, {'cell', 'family', 'parity'}));
    I.max_id_res = splitapply(@(r) max(r, [], 'omitnan'), T.id_res, g2);
    I.median_id_res = splitapply(@(r) median(r, 'omitnan'), T.id_res, g2);
    I.min_w = splitapply(@min, T.w_min, g2);
    writetable(I, fullfile(td, [synth_name '_identity.csv']));
    fprintf('Synthetic: %d rows, %d slope groups\nIdentity residual by cell and parity:\n', height(T), height(S));
    disp(I);
    M = groupsummary(S, {'problem', 'cell', 'parity'}, 'median', {'slope_end', 'slope_int'});
    fprintf('Median slopes (log10 error per node) by problem, cell, parity:\n');  disp(M);
    out.synth = S;  out.identity = I;
    % 2x2 decomposition by problem, sharpness a and parity
    T.unit = strcat(T.problem, '_', string(T.a), '_', string(T.t0), '_', string(T.k0), '_', string(T.w0), '_', string(T.b), '_', string(T.N));
    Dz = decompose(T, ["least-squares MCPI" "CGL/CC" "LGL/Cheb" "MGPI0.5"], {'problem', 'a', 'parity'}, 1e-13);
    Dz = [Dz; decompose(T, ["least-squares MCPI" "CGL/CC" "LGL/Cheb" "MGPI0.5"], {'a', 'parity'}, 1e-13)];   % all problems (problem = <missing>)
    writetable(Dz, fullfile(td, [synth_name '_decomposition.csv']));
    fprintf('2x2 decomposition, all problems (mean log10 R; positive = second cell better):\n');
    disp(Dz(ismissing(Dz.problem), :));
    out.synth_decomposition = Dz;
    % Interior vs endpoint (plan v3, section 4): the same 2x2 on e_int (max over 200
    % points) next to e_end. Prediction (SHBVM Theorem 2): interior errors of the
    % cells close, MGPI's gain at the endpoint.
    cn = ["least-squares MCPI" "CGL/CC" "LGL/Cheb" "MGPI0.5"];
    Di = [decompose(T, cn, {'problem', 'a', 'parity'}, 1e-13, 'e_int'); decompose(T, cn, {'a', 'parity'}, 1e-13, 'e_int')];
    Di.measure = repmat("e_int", height(Di), 1);  De = Dz;  De.measure = repmat("e_end", height(De), 1);
    writetable([De; Di], fullfile(td, [synth_name '_decomposition_int_vs_end.csv']));
    fprintf('2x2 on e_int vs e_end, all problems (mean log10 R):\n');
    Dk = [De; Di];  disp(Dk(ismissing(Dk.problem), {'measure', 'a', 'parity', 'n', 'mean_wC', 'mean_nM', 'mean_nC', 'mean_wL', 'mean_tot', 'mean_inter'}));
    % Reference cell: square MCPI (Bai & Junkins, Clenshaw-Curtis collocation)
    if any(T.cell == "interpolating MCPI")
        Q = [ref_compare(T, "least-squares MCPI", "interpolating MCPI", "MGPI0.5", {'a', 'parity'}, 1e-13, 'e_end'); ...
             ref_compare(T, "least-squares MCPI", "interpolating MCPI", "MGPI0.5", {'a', 'parity'}, 1e-13, 'e_int')];
        writetable(Q, fullfile(td, [synth_name '_square_mcpi.csv']));
        fprintf('Interpolating MCPI (reference), mean log10 R: least-squares -> interpolating MCPI, interpolating MCPI -> MGPI:\n');  disp(Q);
        out.synth_square = Q;
        CN = [colloc_nodes(T, {'problem', 'a', 'parity'}, 1e-13, 'e_end'); colloc_nodes(T, {'a', 'parity'}, 1e-13, 'e_end'); ...
              colloc_nodes(T, {'problem', 'a', 'parity'}, 1e-13, 'e_int'); colloc_nodes(T, {'a', 'parity'}, 1e-13, 'e_int')];
        writetable(CN, fullfile(td, [synth_name '_collocation_x_nodes.csv']));
        fprintf('Collocation x nodes, all problems (mean log10 R; prediction at a = 1: about 0.6-0.8 + 1.2 = 1.8-1.9):\n');
        disp(CN(ismissing(CN.problem), :));
        out.synth_collocation_x_nodes = CN;
    end
    % One Picard step from the exact solution (run_test2_onestep), same 2x2, side
    % by side with the converged iteration: at even N the one-step endpoint is the
    % measure-1 rule whatever the weights, so a weights effect present in the
    % iteration but absent here comes through the interior (the coupling).
    f1 = fullfile(td, [onestep_name '.csv']);
    if ~isempty(onestep_name) && isfile(f1)
        O = readtable(f1, 'TextType', 'string');
        for k = {'k0', 'w0', 'b'}, O.(k{1})(isnan(O.(k{1}))) = -1; end
        O.parity = repmat("even", height(O), 1);  O.parity(mod(O.N, 2) == 1) = "odd";
        O.unit = strcat(O.problem, '_', string(O.a), '_', string(O.t0), '_', string(O.k0), '_', string(O.w0), '_', string(O.b), '_', string(O.N));
        O.converged = true(height(O), 1);
        cn = ["least-squares MCPI" "CGL/CC" "LGL/Cheb" "MGPI0.5"];
        % the same units as the iteration (all four cells converged there)
        conv4 = T(ismember(T.cell, cn), {'unit', 'converged'});
        g4 = groupsummary(conv4, 'unit', 'sum', 'converged');
        O = O(ismember(O.unit, g4.unit(g4.sum_converged == 4)), :);
        D1 = [decompose(O, cn, {'problem', 'a', 'parity'}, 1e-13, 'e_end_1'); decompose(O, cn, {'a', 'parity'}, 1e-13, 'e_end_1')];
        D1.mode = repmat("one step from exact", height(D1), 1);
        Dz.mode = repmat("converged iteration", height(Dz), 1);
        DD = [Dz; D1];
        writetable(DD, fullfile(td, [onestep_name '_vs_iteration_decomposition.csv']));
        fprintf('2x2 decomposition, one step from exact vs converged iteration, all problems (mean log10 R):\n');
        disp(DD(ismissing(DD.problem), {'mode', 'a', 'parity', 'n', 'mean_wC', 'mean_nM', 'mean_nC', 'mean_wL', 'mean_tot', 'mean_inter'}));
        out.onestep_decomposition = DD;
    end
end

%% Real arcs
if ~isempty(arcs_dir)
    T = collect_results(arcs_dir);
    T.parity = repmat("even", height(T), 1);  T.parity(mod(T.N, 2) == 1) = "odd";
    X = load(fullfile(root, 'paper2', 'results', 'test0_crossings.mat'), 'crossings');
    T = innerjoin(T, X.crossings(:, {'arc_id', 'delta', 'seg', 'crosses'}), 'Keys', {'arc_id', 'delta', 'seg'});
    apre = char(arcs_dir);  if ~isempty(out_prefix), apre = char(out_prefix); end
    tda = td;  if ~isempty(out_dir), tda = out_dir; end
    if ~isfolder(tda), mkdir(tda); end
    if ~isempty(out_prefix) && ~isempty(dir(fullfile(tda, [apre '_*.csv']))), error('analyze_test2:exists', 'refusing to overwrite %s', fullfile(tda, apre)); end
    Nref = 16;  if ~any(T.N == Nref), Nref = median(unique(T.N)); end
    ref = T(T.cell == "least-squares MCPI" & T.N == Nref, {'arc_id', 'delta', 'seg', 'H_s', 'e_end', 'crosses'});
    ref.decade = floor(log10(max(ref.H_s, 1e-16)));
    ref.group = repmat("smooth", height(ref), 1);  ref.group(ref.crosses) = "crossing";
    [gd, D] = findgroups(ref(:, {'group', 'decade'}));
    D.n = splitapply(@numel, ref.e_end, gd);
    D.median_e_MCPI = splitapply(@median, ref.e_end, gd);
    D.used = D.median_e_MCPI >= 10 * floor_km;
    fprintf('\nReal arcs: H_s decades at N = %d (MCPI), used if median e_end >= 10x floor:\n', Nref);  disp(D);
    rs = RandStream('mlfg6331_64', 'Seed', 7);
    pick = false(height(ref), 1);
    for i = find(D.used)'
        m = find(gd == i);
        pick(m(randperm(rs, numel(m), min(200, numel(m))))) = true;
    end
    sel = ref(pick, {'arc_id', 'delta', 'seg', 'decade', 'group'});
    R = innerjoin(T, sel, 'Keys', {'arc_id', 'delta', 'seg'});
    C = R(R.cell == "least-squares MCPI", {'arc_id', 'delta', 'seg', 'N', 'e_end'});
    C.Properties.VariableNames{'e_end'} = 'e_MCPI';
    R = innerjoin(R, C, 'Keys', {'arc_id', 'delta', 'seg', 'N'});
    R.ratio = R.e_MCPI ./ R.e_end;
    [gb, B] = findgroups(R(:, {'group', 'decade', 'cell', 'parity', 'N'}));
    B.n = splitapply(@numel, R.e_end, gb);
    B.median_e_end = splitapply(@median, R.e_end, gb);
    B.median_ratio_vs_MCPI = splitapply(@median, R.ratio, gb);
    B.converged_pct = splitapply(@(c) 100 * mean(c), R.converged, gb);
    writetable(B, fullfile(tda, [apre '_by_N.csv']));
    [gs, Sl] = findgroups(B(:, {'group', 'decade', 'cell', 'parity'}));
    Sl.slope_median_e_end = splitapply(@(n, e) slope(n, e, true(size(e)), floor_km), B.N, B.median_e_end, gs);   % points above the floor
    writetable(Sl, fullfile(tda, [apre '_slopes.csv']));
    fprintf('Real-arc slopes (log10 median e_end per node):\n');  disp(Sl);
    out.arcs_by_N = B;  out.arcs_slopes = Sl;
    % 2x2 decomposition on the selected segments, by group (smooth / crossing),
    % H_s decade and parity, and pooled over decades
    R.unit = strcat(string(R.arc_id), '_', string(R.delta), '_', string(R.seg), '_', string(R.N));
    cn = ["least-squares MCPI" "CGL/CC" "LGL/Cheb" "MGPI0.5"];
    Dz = [decompose(R, cn, {'group', 'decade', 'parity'}, floor_km); decompose(R, cn, {'group', 'parity'}, floor_km)];
    writetable(Dz, fullfile(tda, [apre '_decomposition.csv']));
    fprintf('Real-arc 2x2 decomposition (mean log10 R, floor %.0e km; decade = <missing>: pooled):\n', floor_km);  disp(Dz);
    out.arcs_decomposition = Dz;
    % interior vs endpoint, and the square MCPI reference cell
    Di = [decompose(R, cn, {'group', 'decade', 'parity'}, floor_km, 'e_int'); decompose(R, cn, {'group', 'parity'}, floor_km, 'e_int')];
    Di.measure = repmat("e_int", height(Di), 1);  De = Dz;  De.measure = repmat("e_end", height(De), 1);
    writetable([De; Di], fullfile(tda, [apre '_decomposition_int_vs_end.csv']));
    fprintf('Real-arc 2x2 on e_int (mean log10 R):\n');  disp(Di);
    if any(R.cell == "interpolating MCPI")
        Q = [ref_compare(R, "least-squares MCPI", "interpolating MCPI", "MGPI0.5", {'group', 'decade', 'parity'}, floor_km, 'e_end'); ...
             ref_compare(R, "least-squares MCPI", "interpolating MCPI", "MGPI0.5", {'group', 'decade', 'parity'}, floor_km, 'e_int')];
        writetable(Q, fullfile(tda, [apre '_square_mcpi.csv']));
        fprintf('Real arcs, interpolating MCPI (reference), mean log10 R:\n');  disp(Q);
        out.arcs_square = Q;
        CN = [colloc_nodes(R, {'group', 'decade', 'parity'}, floor_km, 'e_end'); colloc_nodes(R, {'group', 'parity'}, floor_km, 'e_end'); ...
              colloc_nodes(R, {'group', 'decade', 'parity'}, floor_km, 'e_int'); colloc_nodes(R, {'group', 'parity'}, floor_km, 'e_int')];
        writetable(CN, fullfile(tda, [apre '_collocation_x_nodes.csv']));
        fprintf('Real arcs, collocation x nodes (mean log10 R; decade <missing>: pooled):\n');  disp(CN);
        out.arcs_collocation_x_nodes = CN;
    end
    if ismember('e_end_1', R.Properties.VariableNames) && any(~isnan(R.e_end_1))
        R1 = R;  R1.converged = ~isnan(R1.e_end_1) & R1.converged;   % same segments as the iteration
        D1 = [decompose(R1, cn, {'group', 'decade', 'parity'}, floor_km, 'e_end_1'); decompose(R1, cn, {'group', 'parity'}, floor_km, 'e_end_1')];
        D1.mode = repmat("one step from reference", height(D1), 1);
        Dz.mode = repmat("converged iteration", height(Dz), 1);
        writetable([Dz; D1], fullfile(tda, [apre '_onestep_vs_iteration_decomposition.csv']));
        fprintf('Real-arc 2x2, one step from the reference (mean log10 R):\n');  disp(D1);
        out.arcs_onestep_decomposition = D1;
    end
end
end

function D = colloc_nodes(T, by, fl, ecol)
%COLLOC_NODES  The collocation x nodes reading (plan v3, sections 2 and 4, Test 2).
% Units where all five cells converged (least-squares MCPI, CGL/CC, LGL/Cheb, MGPI0.5,
% interpolating MCPI) and not all five below fl; errors floored at fl. Mean and
% median log10 R (positive = second better):
%   coll_CGL   collocation on CGL nodes:  least-squares MCPI -> interpolating MCPI
%   coll_LGL   collocation on LGL nodes:  LGL/Cheb (mismatched) -> MGPI
%   nodes      between collocation methods: interpolating MCPI -> MGPI
%   total      least-squares MCPI -> MGPI
% On these common units coll_CGL + nodes = total exactly (log identity; checked,
% sum_check = max |coll_CGL + nodes - total|). The remainder reported is against the
% total on the 2x2's own units (all four 2x2 cells converged), i.e. the effect of
% requiring the interpolating cell to converge too: remainder = mean coll_CGL +
% mean nodes - mean total_2x2units.
cn = ["least-squares MCPI" "CGL/CC" "LGL/Cheb" "MGPI0.5" "interpolating MCPI"];
J = T(T.cell == cn(1), [{'unit'}, by, {ecol, 'converged'}]);
J.Properties.VariableNames(end-1:end) = {'e1', 'c1'};
for i = 2:5
    B = T(T.cell == cn(i), {'unit', ecol, 'converged'});
    B.Properties.VariableNames(2:3) = {sprintf('e%d', i), sprintf('c%d', i)};
    J = innerjoin(J, B, 'Keys', 'unit');
end
L = @(e) log10(max(e, fl));
J.tot = L(J.e1) - L(J.e4);
ok4 = J.c1 & J.c2 & J.c3 & J.c4 & ~(J.e1 < fl & J.e2 < fl & J.e3 < fl & J.e4 < fl);
ok5 = ok4 & J.c5 & ~(J.e1 < fl & J.e2 < fl & J.e3 < fl & J.e4 < fl & J.e5 < fl);
J.cC = L(J.e1) - L(J.e5);  J.cL = L(J.e3) - L(J.e4);  J.nd = L(J.e5) - L(J.e4);
[g, D] = findgroups(J(:, by));
D.n = splitapply(@sum, ok5, g);
for v = ["cC" "cL" "nd" "tot"]
    D.("mean_" + v)   = splitapply(@(x, m) mean(x(m)), J.(v), ok5, g);
    D.("median_" + v) = splitapply(@(x, m) median(x(m)), J.(v), ok5, g);
end
D = renamevars(D, ["mean_cC" "median_cC" "mean_cL" "median_cL" "mean_nd" "median_nd" "mean_tot" "median_tot"], ...
    ["mean_coll_CGL" "median_coll_CGL" "mean_coll_LGL" "median_coll_LGL" "mean_nodes" "median_nodes" "mean_total" "median_total"]);
D.sum_check = splitapply(@(a, b, c, m) max(abs(a(m) + b(m) - c(m)), [], 'omitnan'), J.cC, J.nd, J.tot, ok5, g);
D.n_2x2units = splitapply(@sum, ok4, g);
D.mean_total_2x2units = splitapply(@(x, m) mean(x(m)), J.tot, ok4, g);
D.remainder = D.mean_coll_CGL + D.mean_nodes - D.mean_total_2x2units;
D.measure = repmat(string(ecol), height(D), 1);
for c = {'problem', 'group'}
    if ~ismember(c{1}, D.Properties.VariableNames) && ismember(c{1}, T.Properties.VariableNames)
        D.(c{1}) = string(repmat(missing, height(D), 1));
    end
end
if ~ismember('decade', D.Properties.VariableNames) && ismember('decade', T.Properties.VariableNames)
    D.decade = NaN(height(D), 1);
end
D = movevars(D, intersect({'measure', 'problem', 'group', 'a', 'decade', 'parity'}, D.Properties.VariableNames, 'stable'), 'Before', 1);
end

function Q = ref_compare(T, c_ls, c_sq, c_mg, by, fl, ecol)
%REF_COMPARE  The square MCPI reference cell against least-squares MCPI and MGPI.
% Units where all three converged and not all three below fl; errors floored at fl.
% ls_to_square = log10 e(LS MCPI) - log10 e(square)  (positive: square better)
% square_to_mgpi = log10 e(square) - log10 e(MGPI)    (positive: MGPI better)
J = T(T.cell == c_ls, [{'unit'}, by, {ecol, 'converged'}]);
J.Properties.VariableNames(end-1:end) = {'e1', 'c1'};
k = 1;
for c = [c_sq c_mg]
    k = k + 1;
    B = T(T.cell == c, {'unit', ecol, 'converged'});
    B.Properties.VariableNames(2:3) = {sprintf('e%d', k), sprintf('c%d', k)};
    J = innerjoin(J, B, 'Keys', 'unit');
end
J = J(J.c1 & J.c2 & J.c3 & ~(J.e1 < fl & J.e2 < fl & J.e3 < fl), :);
L = @(e) log10(max(e, fl));
J.ls_sq = L(J.e1) - L(J.e2);  J.sq_mg = L(J.e2) - L(J.e3);
[g, Q] = findgroups(J(:, by));
Q.n = splitapply(@numel, J.ls_sq, g);
Q.mean_ls_to_square = splitapply(@mean, J.ls_sq, g);   Q.median_ls_to_square = splitapply(@median, J.ls_sq, g);
Q.mean_square_to_mgpi = splitapply(@mean, J.sq_mg, g); Q.median_square_to_mgpi = splitapply(@median, J.sq_mg, g);
Q.measure = repmat(string(ecol), height(Q), 1);
end

function D = decompose(T, cn, by, fl, ecol)
% ecol: the error column (default 'e_end'; 'e_end_1' for the one-step errors, which
% have no convergence flag: T.converged must then be all true)
if nargin < 5, ecol = 'e_end'; end
%DECOMPOSE  The nodes x weights 2x2, both decomposition paths and the interaction.
% T: one row per (unit, cell) with columns unit, cell, e_end, converged and the
% columns in `by`. cn: the four cells in the order [CGL/Cheb-measure, CGL/measure-1,
% LGL/Cheb-measure, LGL/measure-1]. Units where all four converged and not all four
% errors are below fl; errors floored at fl. log10 R (R = e(first)/e(second), so
% positive = second cell more accurate):
%   wC = weights on CGL (1->2), nM = nodes with measure-1 weights (2->4)   [path A]
%   nC = nodes with Chebyshev weights (1->3), wL = weights on LGL (3->4)   [path B]
%   tot = 1->4 = wC + nM = nC + wL;  inter = wL - wC = nM - nC
% Per group: n, mean and median of each term (means are additive, medians are not),
% and the median total ratio R_tot = e(1)/e(4).
J = T(T.cell == cn(1), [{'unit'}, by, {ecol, 'converged'}]);
J.Properties.VariableNames(end-1:end) = {'e1', 'c1'};
for i = 2:4
    B = T(T.cell == cn(i), {'unit', ecol, 'converged'});
    B.Properties.VariableNames(2:3) = {sprintf('e%d', i), sprintf('c%d', i)};
    J = innerjoin(J, B, 'Keys', 'unit');
end
ok = J.c1 & J.c2 & J.c3 & J.c4 & ~(J.e1 < fl & J.e2 < fl & J.e3 < fl & J.e4 < fl);
J = J(ok, :);
L = @(e) log10(max(e, fl));
J.wC = L(J.e1) - L(J.e2);  J.nM = L(J.e2) - L(J.e4);
J.nC = L(J.e1) - L(J.e3);  J.wL = L(J.e3) - L(J.e4);
J.tot = L(J.e1) - L(J.e4);  J.inter = J.wL - J.wC;
[g, D] = findgroups(J(:, by));
D.n = splitapply(@numel, J.tot, g);
for v = ["wC" "nM" "nC" "wL" "tot" "inter"]
    D.("mean_" + v)   = splitapply(@mean, J.(v), g);
    D.("median_" + v) = splitapply(@median, J.(v), g);
end
D.median_R_tot = 10 .^ D.median_tot;
% keep a fixed column set so tables with different `by` can be stacked
for c = {'problem', 'a', 'group', 'decade'}
    if ~ismember(c{1}, D.Properties.VariableNames) && any(ismember(c{1}, {'problem', 'group'})) && ismember(c{1}, T.Properties.VariableNames)
        D.(c{1}) = repmat(missing, height(D), 1);  D.(c{1}) = string(D.(c{1}));
    elseif ~ismember(c{1}, D.Properties.VariableNames) && ismember(c{1}, T.Properties.VariableNames)
        D.(c{1}) = NaN(height(D), 1);
    end
end
D = movevars(D, intersect({'problem', 'group', 'a', 'decade', 'parity'}, D.Properties.VariableNames, 'stable'), 'Before', 1);
end

function s = slope(N, e, c, thr)
% least-squares slope of log10 e against N over converged points above thr
if nargin < 4, thr = 1e-13; end
m = c & e > thr & isfinite(e);
if nnz(m) < 3, s = NaN; return; end
p = polyfit(N(m), log10(e(m)), 1);
s = p(1);
end
