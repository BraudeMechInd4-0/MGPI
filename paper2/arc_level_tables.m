root = paper2_paths();  cd(root);
T = fullfile(root, 'paper2', 'results', 'tables');  out = fullfile(T, 'weekend_1218_results_v2');
assert(~isfolder(out), 'exists');  mkdir(out);
rd = @(m) readtable(fullfile(T, ['local_' m], 'runs.csv'), 'TextType', 'string', 'Delimiter', ',');
AD = ["AMGPI_Nmin12" "AlsMCPI_Nmin12" "AintMCPI_Nmin12"];
grp = @(R) (R.family == "natural") .* 0 + strings(height(R), 1);
mkgrp = @(R) string(arrayfun(@(f, r) ternary(f == "natural", "natural " + r, f), R.family, R.regime));
wr = @(X, name) writetable(X, fullfile(out, name));
med = @(x) median(x, 'omitnan');
% ===================== MAIN
R = rd('main');  R = R(~R.skipped, :);  R.group = mkgrp(R);
fprintf('MAIN: %d runs, %d arcs\n', height(R), numel(unique(R.arc_id)));
% A1 adaptive per group x RelTol
A = R(ismember(R.method, AD), :);
[g, G] = findgroups(A(:, {'group', 'RelTol', 'method'}));
G.n = splitapply(@numel, A.e_end, g);  G.med_e = splitapply(med, A.e_end, g);  G.med_ea = splitapply(med, A.ea_end, g);
G.med_cpo = splitapply(med, A.fevals_per_orbit, g);  G.pct_at_ref = splitapply(@(x) 100 * mean(x), A.at_ref_end, g);
wr(G, 'main_adaptive_by_group.csv');
% paired: MCPI vs AMGPI on the same arc, delta, RelTol
K = {'arc_id', 'family_src', 'delta', 'RelTol'};   % ids repeat across families (one-off arcs keep the natural id)
P0 = A(A.method == AD(1), [K, {'group', 'e_end', 'fevals'}]);
q = @(x, p) quantile(x, p);
PR = table();
for m = AD(2:3)
    P1 = A(A.method == m, [K, {'e_end', 'fevals'}]);
    J = innerjoin(P0, P1, 'Keys', K);
    [g, Q] = findgroups(J(:, {'group', 'RelTol'}));
    Q.method = repmat(m, height(Q), 1);  Q.n = splitapply(@numel, J.e_end_P0, g);
    Q.cost_ratio = splitapply(med, J.fevals_P1 ./ J.fevals_P0, g);           % MCPI / AMGPI
    Q.err_ratio = splitapply(med, J.e_end_P1 ./ J.e_end_P0, g);              % MCPI / AMGPI
    Q.err_ratio_q25 = splitapply(@(x) q(x, 0.25), J.e_end_P1 ./ J.e_end_P0, g);  Q.err_ratio_q75 = splitapply(@(x) q(x, 0.75), J.e_end_P1 ./ J.e_end_P0, g);
    Q.cost_ratio_q25 = splitapply(@(x) q(x, 0.25), J.fevals_P1 ./ J.fevals_P0, g);  Q.cost_ratio_q75 = splitapply(@(x) q(x, 0.75), J.fevals_P1 ./ J.fevals_P0, g);
    Q.pct_AMGPI_lower_err = splitapply(@(a, b) 100 * mean(a < b), J.e_end_P0, J.e_end_P1, g);
    PR = [PR; Q]; %#ok<AGROW>
    fprintf('MAIN paired %s / AMGPI (all): n %d, cost ratio q25/50/75 %s, err ratio q10/25/50/75/90 %s, AMGPI lower err %.1f%%\n', m, height(J), ...
        mat2str(quantile(J.fevals_P1 ./ J.fevals_P0, [.25 .5 .75]), 3), mat2str(quantile(J.e_end_P1 ./ J.e_end_P0, [.1 .25 .5 .75 .9]), 3), 100 * mean(J.e_end_P0 < J.e_end_P1));
end
wr(PR, 'main_adaptive_paired.csv');
% fixed N: per cell x N x RelTol x group
F = R(contains(R.method, "_fixed"), :);
F.cellN = F.method;  F.N = str2double(extractAfter(F.method, "_fixed"));  F.base = extractBefore(F.method, "_fixed");
[g, H] = findgroups(F(:, {'group', 'RelTol', 'base', 'N'}));
H.n = splitapply(@numel, F.e_end, g);  H.med_e = splitapply(med, F.e_end, g);  H.med_cpo = splitapply(med, F.fevals_per_orbit, g);
wr(H, 'main_fixed_by_group.csv');
% fixed MGPI vs fixed MCPI, paired (arc, delta, RelTol, N): C2 on whole arcs
FM = F(F.base == "MGPI", [K, {'N', 'group', 'e_end', 'fevals'}]);
FX = table();
for b = ["lsMCPI" "intMCPI"]
    F1 = F(F.base == b, [K, {'N', 'e_end', 'fevals'}]);
    J = innerjoin(FM, F1, 'Keys', [K, {'N'}]);
    [g, Q] = findgroups(J(:, {'group', 'RelTol', 'N'}));
    Q.base = repmat(b, height(Q), 1);  Q.n = splitapply(@numel, J.e_end_FM, g);
    Q.err_ratio = splitapply(med, J.e_end_F1 ./ J.e_end_FM, g);  Q.cost_ratio = splitapply(med, J.fevals_F1 ./ J.fevals_FM, g);
    Q.err_ratio_q25 = splitapply(@(x) quantile(x, 0.25), J.e_end_F1 ./ J.e_end_FM, g);  Q.err_ratio_q75 = splitapply(@(x) quantile(x, 0.75), J.e_end_F1 ./ J.e_end_FM, g);
    Q.pct_MGPI_lower = splitapply(@(a, c) 100 * mean(a < c), J.e_end_FM, J.e_end_F1, g);
    FX = [FX; Q]; %#ok<AGROW>
    fprintf('MAIN fixed %s / MGPI (all N, RelTol): n %d, err ratio q10/25/50/75/90 %s, cost ratio %.3f, MGPI lower %.1f%%\n', b, height(J), mat2str(quantile(J.e_end_F1 ./ J.e_end_FM, [.1 .25 .5 .75 .9]), 3), med(J.fevals_F1 ./ J.fevals_FM), 100 * mean(J.e_end_FM < J.e_end_F1));
end
wr(FX, 'main_fixed_mgpi_vs_mcpi.csv');
% adaptive vs fixed at the same RelTol (1e-9, 1e-12): for each group, AMGPI median e and cost,
% and for each fixed base the smallest N whose median error <= AMGPI's, with its cost
EQ = table();
for rt = [1e-9 1e-12]
    for gg = unique(R.group)'
        a = G(G.group == gg & G.RelTol == rt & G.method == "AMGPI_Nmin12", :);
        for b = ["MGPI" "lsMCPI" "intMCPI"]
            h = H(H.group == gg & H.RelTol == rt & H.base == b, :);  h = sortrows(h, 'N');
            i = find(h.med_e <= a.med_e, 1);
            Nb = NaN;  cb = NaN;  eb = NaN;  if ~isempty(i), Nb = h.N(i);  cb = h.med_cpo(i);  eb = h.med_e(i); end
            EQ = [EQ; table(gg, rt, a.med_e, a.med_cpo, b, Nb, eb, cb, cb / a.med_cpo, min(h.med_e), ...
                'VariableNames', {'group', 'RelTol', 'AMGPI_e', 'AMGPI_cpo', 'fixed', 'N_match', 'e_match', 'cpo_match', 'cost_vs_AMGPI', 'best_fixed_e'})]; %#ok<AGROW>
        end
    end
end
wr(EQ, 'main_adaptive_vs_fixed_equal_error.csv');
% ===================== LONG14
L = rd('long14');  L = L(~L.skipped, :);
LA = L(ismember(L.method, AD), :);
[g, G4] = findgroups(LA(:, {'regime', 'family', 'RelTol', 'method'}));
G4.n = splitapply(@numel, LA.e_end, g);  G4.med_e = splitapply(med, LA.e_end, g);  G4.max_e = splitapply(@max, LA.e_end, g);
G4.med_cpo = splitapply(med, LA.fevals_per_orbit, g);  G4.med_day_ratio = splitapply(med, LA.cost_day_ratio, g);
G4.pct_at_ref = splitapply(@(x) 100 * mean(x), LA.at_ref_end, g);  G4.c3a_fail = splitapply(@(s) sum(s == "fail"), LA.c3a, g);
wr(G4, 'long14_adaptive.csv');
LF = L(contains(L.method, "_fixed"), :);  LF.N = str2double(extractAfter(LF.method, "_fixed"));  LF.base = extractBefore(LF.method, "_fixed");
[g, H4] = findgroups(LF(:, {'regime', 'family', 'base', 'N', 'delta'}));
H4.n = splitapply(@numel, LF.e_end, g);  H4.med_e = splitapply(med, LF.e_end, g);  H4.med_cpo = splitapply(med, LF.fevals_per_orbit, g);
H4.c3a_fail = splitapply(@(s) sum(s == "fail"), LF.c3a, g);
wr(H4, 'long14_fixed.csv');
% hardness: natural arcs, rank by H_s within regime (q1 easiest .. q4 hardest), AMGPI d8
LN = LA(LA.family == "natural" & LA.method == "AMGPI_Nmin12" & LA.delta == 8, :);
LN.q = zeros(height(LN), 1);
for r = unique(LN.regime)'
    ids = unique(LN.arc_id(LN.regime == r));  hs = arrayfun(@(i) LN.H_s_p90(find(LN.arc_id == i, 1)), ids);
    [~, o] = sort(hs);  for k = 1:numel(o), LN.q(LN.arc_id == ids(o(k))) = k; end
end
[g, HQ] = findgroups(LN(:, {'regime', 'q', 'RelTol'}));
HQ.arc_id = splitapply(@(x) x(1), LN.arc_id, g);  HQ.H_s = splitapply(@(x) x(1), LN.H_s_p90, g);
HQ.orbits = splitapply(@(x) x(1), LN.orbits, g);  HQ.e_end = splitapply(@(x) x(1), LN.e_end, g);
HQ.cpo = splitapply(@(x) x(1), LN.fevals_per_orbit, g);  HQ.day_ratio = splitapply(@(x) x(1), LN.cost_day_ratio, g);
wr(HQ, 'long14_hardness_AMGPI_d8.csv');
% ===================== ABLATION
B = rd('ablation');  B = B(~B.skipped, :);
B.variant = regexprep(B.method, '^.*_', '_');
Bf = B(B.variant == "_full", [K, {'family', 'e_end', 'fevals'}]);
[g0, V] = findgroups(B(:, {'variant', 'family', 'RelTol'}));
V.n = splitapply(@numel, B.e_end, g0);  V.med_e = splitapply(med, B.e_end, g0);  V.med_cpo = splitapply(med, B.fevals_per_orbit, g0);
J = innerjoin(B(:, [K, {'variant', 'family', 'e_end', 'fevals'}]), Bf, 'Keys', [K, {'family'}]);
fprintf('ABLATION pairs %d (expected %d)\n', height(J), height(B));
[g, W2] = findgroups(J(:, {'variant', 'family', 'RelTol'}));
W2.err_ratio = splitapply(med, J.e_end_left ./ J.e_end_Bf, g);  W2.cost_ratio = splitapply(med, J.fevals_left ./ J.fevals_Bf, g);
W2.pct_err_2x_worse = splitapply(@(a, b) 100 * mean(a > 2 * b), J.e_end_left, J.e_end_Bf, g);
W2.pct_identical = splitapply(@(a, b) 100 * mean(a == b), J.e_end_left, J.e_end_Bf, g);
W2.err_ratio_q25 = splitapply(@(x) quantile(x, 0.25), J.e_end_left ./ J.e_end_Bf, g);  W2.err_ratio_q75 = splitapply(@(x) quantile(x, 0.75), J.e_end_left ./ J.e_end_Bf, g);
V = join(V, W2);
wr(V, 'ablation_vs_full.csv');
% ===================== BURN
U = rd('burn');  U = U(~U.skipped, :);
W = load(fullfile(root, 'paper2', 'results', 'burn_sweep_refv2', 'sweep_arcs.mat'), 'W');  W = W.W;
U = innerjoin(U, W(:, {'arc_id', 'kind', 'length', 'start'}), 'Keys', 'arc_id');
fprintf('BURN kinds: %s; lengths: %s\n', strjoin(unique(string(W.kind))', ','), mat2str(unique(W.length)'));
[g, BU] = findgroups(U(:, {'regime', 'kind', 'length', 'method', 'RelTol', 'delta'}));
BU.n = splitapply(@numel, U.e_end, g);  BU.med_e = splitapply(med, U.e_end, g);  BU.max_e = splitapply(@max, U.e_end, g);
BU.med_fevals = splitapply(med, U.fevals, g);
wr(BU, 'burn_by_length.csv');
% ===================== LEDGER: share of |change in semi-major axis error| by tag, pooled
LG = table();
for m = ["long14" "main" "ablation" "burn"]
    Lr = readtable(fullfile(T, "local_" + m, 'ledger_runs.csv'), 'TextType', 'string', 'Delimiter', ',');
    Lr.cls = repmat("fixed N", height(Lr), 1);  Lr.cls(ismember(Lr.method, AD)) = "adaptive";
    if m == "ablation", Lr.cls = regexprep(Lr.method, '^.*_', '_'); end
    one = Lr(Lr.tag == "plain", :);                                 % one row per run for the totals
    [g, Q] = findgroups(Lr(:, {'family', 'cls', 'tag'}));
    Q.sum_abs_da = splitapply(@sum, Lr.sum_abs_da, g);  Q.net_da = splitapply(@sum, Lr.net_da, g);
    Q.n_seg = splitapply(@sum, Lr.n_seg, g);  Q.n_pos = splitapply(@sum, Lr.n_pos, g);  Q.n_neg = splitapply(@sum, Lr.n_neg, g);
    [g1, Q1] = findgroups(one(:, {'family', 'cls'}));  Q1.tot = splitapply(@sum, one.run_abs_da, g1);  Q1.n_runs = splitapply(@numel, one.run_abs_da, g1);
    Q = join(Q, Q1);  Q.share = Q.sum_abs_da ./ Q.tot;  Q.mode = repmat(m, height(Q), 1);
    LG = [LG; Q]; %#ok<AGROW>
end
wr(LG, 'ledger_shares.csv');
% ===================== REFERENCE LIMIT per regime
RL = table();
for m = ["long14" "main" "ablation" "burn"]
    X = readtable(fullfile(T, "local_" + m, 'ref_limit_by_arc.csv'), 'TextType', 'string', 'Delimiter', ',');
    Rm = rd(char(m));  na = groupcounts(unique(Rm(:, {'arc_id', 'regime', 'family'})), {'regime', 'family'});
    if isempty(X), continue; end
    [g, Q] = findgroups(X(:, {'regime', 'family'}));
    Q.arcs_limited = splitapply(@numel, X.arc_id, g);  Q.ends_r = splitapply(@sum, X.n_ends_r, g);  Q.ends_a = splitapply(@sum, X.n_ends_a, g);
    Q.max_d_r = splitapply(@(x) max(x, [], 'omitnan'), X.d_r_max, g);  Q.max_d_a = splitapply(@(x) max(x, [], 'omitnan'), X.d_a_max, g);
    Q = outerjoin(na, Q, 'Keys', {'regime', 'family'}, 'MergeKeys', true);  Q.mode = repmat(m, height(Q), 1);
    RL = [RL; Q]; %#ok<AGROW>
end
wr(RL, 'ref_limit_by_regime.csv');
fprintf('ALL WRITTEN -> %s\n', out);

function y = ternary(c, a, b)
if c, y = a; else, y = b; end
end
