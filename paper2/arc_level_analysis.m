% Weekend 1218, analysis 2 (2026-12-20). Read-only on saved runs; writes a new folder and md.
root = paper2_paths();  cd(root);
T = fullfile(root, 'paper2', 'results', 'tables');
out = fullfile(T, 'weekend_1218_analysis2');  figd = fullfile(out, 'figures');
mdf = fullfile(out, 'arc_level_analysis.md');
assert(~isfolder(out), 'output folder exists');  assert(~isfile(mdf), 'md exists');
mkdir(out);  mkdir(figd);
CTL = ["AMGPI_Nmin12" "AlsMCPI_Nmin12" "AintMCPI_Nmin12"];  BASE = ["MGPI" "lsMCPI" "intMCPI"];
CTLN = ["AMGPI" "adaptive l.s. MCPI" "adaptive interp. MCPI"];
BASEN = ["MGPI" "l.s. MCPI" "interp. MCPI"];
GRP = ["natural LEO" "natural MEO" "natural GEO" "natural HEO" "natural hard" "thrust" "oneoff"];
K = {'arc_id', 'family_src', 'delta', 'RelTol'};
md = strings(0, 1);
md(end + 1) = "# Weekend 1218 results, analysis 2 (2026-12-20)";
md(end + 1) = "";
md(end + 1) = "From the saved weekend runs (`paper2/results/local_main`, `local_long14`, `local_burn`) and their `runs.csv`; no new runs. Made by `arc_level_analysis.m` (session scratchpad). CSVs and figures: `paper2/results/tables/weekend_1218_analysis2/` (figures in `figures/`).";
md(end + 1) = "";
md(end + 1) = "Names: **with controller** = AMGPI, adaptive l.s. MCPI, adaptive interp. MCPI; **plain N = x** = fixed N, no controller. Every δ is its own case (8, 16, 32; only plain N was run at δ 32). The with-controller pairing of part 1 and the equal-error comparison of part 2 are at δ 8 and 16 only, since there is no with-controller run at δ 32. **At the reference** = e_end ≤ 10·d_end (d_end = |T/4608 − T/9216| at the arc end). Thrust and oneoff are pooled over regimes. Ratios are with controller / plain (part 1) and MCPI / AMGPI (part 2); medians with quartiles [q25, q75].";
md(end + 1) = "";

rd = @(m) readtable(fullfile(T, ['local_' m], 'runs.csv'), 'TextType', 'string', 'Delimiter', ',');
RR = struct();
for m = ["main" "long14"]
    R = rd(char(m));
    R = R(~R.skipped & ismember(R.delta, [8 16 32]), :);
    R.group = R.family;  nat = R.family == "natural";  R.group(nat) = "natural " + R.regime(nat);
    RR.(m) = R;
end
eqr = @(a, b) abs(a - b) <= 1e-6 * b;

%% ---------------- file pass (parallel): plain-N failed segments, C3a sign test, burn catches
fl = [dir(fullfile(root, 'paper2', 'results', 'local_main', '*_*.mat')); ...
      dir(fullfile(root, 'paper2', 'results', 'local_long14', '*_*.mat')); ...
      dir(fullfile(root, 'paper2', 'results', 'local_burn', '*_*.mat'))];
fl = fl(~strcmp({fl.name}, 'sweep_arcs.mat'));
fn = fullfile({fl.folder}, {fl.name});
W = load(fullfile(root, 'paper2', 'results', 'burn_sweep_refv2', 'sweep_arcs.mat'), 'W');  W = W.W;
SEG = cell(numel(fn), 1);  SGN = SEG;  BUR = SEG;
parfor i = 1:numel(fn)
    [SEG{i}, SGN{i}, BUR{i}] = one_file(fn{i}, W);
end
SEG = vertcat(SEG{:});  SGN = vertcat(SGN{:});  BUR = vertcat(BUR{:});
fprintf('file pass: %d files, %d plain-N runs, %d sign rows, %d burn rows\n', numel(fn), height(SEG), height(SGN), height(BUR));

%% ---------------- PART 1: with controller vs plain N
md(end + 1) = "## 1. With controller vs plain N (same method)";
md(end + 1) = "";
md(end + 1) = "Pairs on arc_id + family_src + δ + RelTol. Pairs where both runs are at the reference are counted as ""equal, at the reference"" and left out of the ratios. **No worse** = with-controller e_end ≤ plain's, or both at the reference; % of all pairs with a finite result. Long14 has plain N only at RelTol 1e-12.";
md(end + 1) = "";
P1 = table();
for m = ["main" "long14"]
    R = RR.(m);
    for k = 1:3
        for N = [12 16 24]
            for rt = [1e-9 1e-12]
                A = R(R.method == CTL(k) & eqr(R.RelTol, rt), [K, {'group', 'e_end', 'fevals_per_orbit', 'at_ref_end'}]);
                F = R(R.method == BASE(k) + "_fixed" + N & eqr(R.RelTol, rt), [K, {'e_end', 'fevals_per_orbit', 'at_ref_end'}]);
                if isempty(F) || isempty(A), continue; end
                J = innerjoin(A, F, 'Keys', K);
                for d = [8 16]
                    for g = [GRP "all"]
                        s = J.delta == d;  if g ~= "all", s = s & J.group == g; end
                        if ~any(s), continue; end
                        j = J(s, :);
                        both = j.at_ref_end_A & j.at_ref_end_F;
                        fin = isfinite(j.e_end_A) & isfinite(j.e_end_F);
                        v = fin & ~both;
                        cr = j.fevals_per_orbit_A(v) ./ j.fevals_per_orbit_F(v);
                        er = j.e_end_A(v) ./ j.e_end_F(v);
                        nw = (j.e_end_A <= j.e_end_F & fin) | both;
                        P1 = [P1; table(m, CTLN(k), N, rt, d, g, height(j), sum(both), sum(~fin & ~both), ...
                            qq(cr, 0.5), qq(cr, 0.25), qq(cr, 0.75), qq(er, 0.5), qq(er, 0.25), qq(er, 0.75), ...
                            100 * sum(nw) / sum(fin | both), 'VariableNames', {'mode', 'method', 'plain_N', 'RelTol', 'delta', ...
                            'group', 'pairs', 'both_at_ref', 'unfinished', 'cost_med', 'cost_q25', 'cost_q75', ...
                            'err_med', 'err_q25', 'err_q75', 'pct_no_worse'})]; %#ok<AGROW>
                    end
                end
            end
        end
    end
end
writetable(P1, fullfile(out, 'p1_controller_vs_plain.csv'));
for m = ["main" "long14"]
    for k = 1:3
        md(end + 1) = "### " + m + ": " + CTLN(k) + " vs plain " + BASEN(k);
        md(end + 1) = "";
        md(end + 1) = "| group | plain N | RelTol | δ | pairs | both at ref | cost ratio [q25, q75] | error ratio [q25, q75] | % no worse |";
        md(end + 1) = "|---|---|---|---|---|---|---|---|---|";
        X = P1(P1.mode == m & P1.method == CTLN(k), :);
        for g = [GRP "all"]
            for N = [12 16 24]
                for rt = [1e-9 1e-12]
                    for d = [8 16 32]
                        x = X(X.group == g & X.plain_N == N & X.RelTol == rt & X.delta == d, :);
                        if isempty(x), continue; end
                        md(end + 1) = sprintf("| %s | %d | %.0e | %d | %d | %d | %s [%s, %s] | %s [%s, %s] | %.0f |", g, N, rt, d, x.pairs, x.both_at_ref, ...
                            f3(x.cost_med), f3(x.cost_q25), f3(x.cost_q75), f3(x.err_med), f3(x.err_q25), f3(x.err_q75), x.pct_no_worse); %#ok<AGROW>
                    end
                end
            end
        end
        md(end + 1) = "";
    end
end
% failed-segment share, plain N = 12, 16 at 1e-12
SEG.group = SEG.family;  nat = SEG.family == "natural";  SEG.group(nat) = "natural " + SEG.regime(nat);
P1s = table();
for m = ["main" "long14"]
    for b = 1:3
        for N = [12 16]
            for d = [8 16 32]
                for g = [GRP "all"]
                    s = SEG.mode == m & SEG.config == BASE(b) + "_fixed" + N + "_loc1e-12" & SEG.delta == d;
                    if g ~= "all", s = s & SEG.group == g; end
                    if ~any(s), continue; end
                    P1s = [P1s; table(m, "plain " + BASEN(b), N, d, g, sum(s), sum(SEG.nseg(s)), sum(SEG.nfail(s)), ...
                        100 * sum(SEG.nfail(s)) / sum(SEG.nseg(s)), 'VariableNames', {'mode', 'method', 'N', 'delta', 'group', ...
                        'runs', 'segments', 'failed', 'pct_failed'})]; %#ok<AGROW>
                end
            end
        end
    end
end
writetable(P1s, fullfile(out, 'p1_plain_failed_segments.csv'));
md(end + 1) = "### Plain N = 12 and 16 at RelTol 1e-12: segments that failed their own error test (accepted anyway)";
md(end + 1) = "";
md(end + 1) = "Counted from each step's depth-limit count (plain N: one segment per step, a failing one is accepted at depth 0).";
md(end + 1) = "";
md(end + 1) = "| mode | group | method | N | δ | runs | segments | failed | % failed |";
md(end + 1) = "|---|---|---|---|---|---|---|---|---|";
for i = 1:height(P1s)
    x = P1s(i, :);
    md(end + 1) = sprintf("| %s | %s | %s | %d | %d | %d | %d | %d | %.1f |", x.mode, x.group, x.method, x.N, x.delta, x.runs, x.segments, x.failed, x.pct_failed); %#ok<AGROW>
end
md(end + 1) = "";

%% ---------------- PART 2: error vs cost, equal error / equal cost
md(end + 1) = "## 2. Error vs cost (with controller), MCPI / AMGPI at equal error and at equal cost";
md(end + 1) = "";
md(end + 1) = "Per arc and δ, each method's curve is its 5 RelTols (1e-8 … 1e-12), points at the reference left out. Each MCPI point inside AMGPI's range is compared with AMGPI's curve interpolated log-log: cost ratio at the same error, error ratio at the same cost. Per arc: the median over its points; then median and quartiles over arcs. **arcs** = arcs with at least one comparable point; **non-monotone** = AMGPI curves where error does not fall at every step of rising cost (interpolated as they are).";
md(end + 1) = "";
P2 = table();
for m = ["main" "long14"]
    R = RR.(m);
    for d = [8 16]
        A = R(R.delta == d & ismember(R.method, CTL) & ~R.at_ref_end & isfinite(R.e_end), :);
        [ga, ka] = findgroups(A(:, {'arc_id', 'family_src'}));
        res = NaN(height(ka), 4);  nonmono = false(height(ka), 1);  grp = strings(height(ka), 1);
        for i = 1:height(ka)
            a = A(ga == i, :);  grp(i) = a.group(1);
            ca = sortrows(a(a.method == CTL(1), :), 'RelTol', 'descend');
            if height(ca) < 2, continue; end
            nonmono(i) = any(diff(ca.fevals_per_orbit) <= 0) || any(diff(ca.e_end) >= 0);
            for k = 2:3
                cm = a(a.method == CTL(k), :);
                if isempty(cm), continue; end
                [e1, c1] = uniq_sorted(ca.e_end, ca.fevals_per_orbit);
                in = cm.e_end >= min(e1) & cm.e_end <= max(e1);
                if any(in) && numel(e1) >= 2
                    cA = exp(interp1(log(e1), log(c1), log(cm.e_end(in))));
                    res(i, 2 * k - 3) = median(cm.fevals_per_orbit(in) ./ cA);
                end
                [c2, e2] = uniq_sorted(ca.fevals_per_orbit, ca.e_end);
                in = cm.fevals_per_orbit >= min(c2) & cm.fevals_per_orbit <= max(c2);
                if any(in) && numel(c2) >= 2
                    eA = exp(interp1(log(c2), log(e2), log(cm.fevals_per_orbit(in))));
                    res(i, 2 * k - 2) = median(cm.e_end(in) ./ eA);
                end
            end
        end
        for g = [GRP "all"]
            s = true(height(ka), 1);  if g ~= "all", s = grp == g; end
            if ~any(s), continue; end
            for k = 2:3
                c = res(s, 2 * k - 3);  e = res(s, 2 * k - 2);
                P2 = [P2; table(m, g, d, CTLN(k), sum(s), sum(nonmono(s)), sum(isfinite(c)), qq(c, 0.5), qq(c, 0.25), qq(c, 0.75), ...
                    sum(isfinite(e)), qq(e, 0.5), qq(e, 0.25), qq(e, 0.75), 'VariableNames', {'mode', 'group', 'delta', 'method', ...
                    'arcs_total', 'AMGPI_nonmonotone', 'arcs_eqerr', 'cost_ratio_med', 'cost_ratio_q25', 'cost_ratio_q75', ...
                    'arcs_eqcost', 'err_ratio_med', 'err_ratio_q25', 'err_ratio_q75'})]; %#ok<AGROW>
            end
        end
    end
end
writetable(P2, fullfile(out, 'p2_equal_error_equal_cost.csv'));
md(end + 1) = "| mode | group | δ | method (vs AMGPI) | arcs | AMGPI non-monotone | arcs (eq. error) | cost ratio at equal error [q25, q75] | arcs (eq. cost) | error ratio at equal cost [q25, q75] |";
md(end + 1) = "|---|---|---|---|---|---|---|---|---|---|";
for i = 1:height(P2)
    x = P2(i, :);
    md(end + 1) = sprintf("| %s | %s | %d | %s | %d | %d | %d | %s [%s, %s] | %d | %s [%s, %s] |", x.mode, x.group, x.delta, x.method, x.arcs_total, ...
        x.AMGPI_nonmonotone, x.arcs_eqerr, f3(x.cost_ratio_med), f3(x.cost_ratio_q25), f3(x.cost_ratio_q75), x.arcs_eqcost, ...
        f3(x.err_ratio_med), f3(x.err_ratio_q25), f3(x.err_ratio_q75)); %#ok<AGROW>
end
md(end + 1) = "";
% figures: median curves per group, plain N as markers
col = [0 0.447 0.741; 0.85 0.325 0.098; 0.466 0.674 0.188];
figlist = strings(0, 1);
for m = ["main" "long14"]
    R = RR.(m);
    for g = GRP
        if ~any(R.group == g), continue; end
        fh = figure('Visible', 'off', 'Position', [0 0 1900 560]);
        tl = tiledlayout(fh, 1, 3, 'TileSpacing', 'compact');
        for d = [8 16 32]
            ax = nexttile(tl);  hold(ax, 'on');  set(ax, 'XScale', 'log', 'YScale', 'log');  grid(ax, 'on');
            Rg = R(R.group == g & R.delta == d & ~R.at_ref_end & isfinite(R.e_end), :);
            hl = gobjects(0);  lab = strings(0);
            for k = 1:3
                x = Rg(Rg.method == CTL(k), :);
                [gg, kk] = findgroups(x.RelTol);
                if isempty(kk), continue; end
                cm = splitapply(@median, x.fevals_per_orbit, gg);  em = splitapply(@median, x.e_end, gg);
                hl(end + 1) = plot(ax, cm, em, '-o', 'Color', col(k, :), 'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', col(k, :)); %#ok<AGROW>
                lab(end + 1) = CTLN(k) + " (RelTol 1e-8 … 1e-12)"; %#ok<AGROW>
            end
            mk = {'^', 's'};  rts = [1e-9 1e-12];
            for k = 1:3
                for r = 1:2
                    x = Rg(startsWith(Rg.method, BASE(k) + "_fixed") & eqr(Rg.RelTol, rts(r)), :);
                    if isempty(x), continue; end
                    Nx = str2double(extractAfter(x.method, "_fixed"));
                    [gg, kk] = findgroups(Nx);
                    cm = splitapply(@median, x.fevals_per_orbit, gg);  em = splitapply(@median, x.e_end, gg);
                    h = plot(ax, cm, em, mk{r}, 'Color', col(k, :), 'MarkerSize', 8, 'LineWidth', 1.2);
                    text(ax, cm * 1.04, em, string(kk), 'FontSize', 7, 'Color', [0.3 0.3 0.3]);
                    hl(end + 1) = h; %#ok<AGROW>
                    lab(end + 1) = sprintf("plain %s N = 12…48, RelTol %.0e", BASEN(k), rts(r)); %#ok<AGROW>
                end
            end
            xlabel(ax, 'force evaluations per orbit (median)');  ylabel(ax, 'e_{end} (km, median)');
            title(ax, sprintf('%s, %s, \\delta %d (points at the reference left out)', m, g, d));
            if d == 32, legend(ax, hl, lab, 'Location', 'eastoutside', 'FontSize', 7); end
        end
        f = fullfile(figd, sprintf('p2_%s_%s.png', m, replace(g, " ", "_")));
        exportgraphics(fh, f, 'Resolution', 130);  close(fh);
        figlist(end + 1) = f; %#ok<AGROW>
    end
end
md(end + 1) = "Figures (median over arcs per RelTol and per plain N, points at the reference left out; plain N markers labelled with N, triangles RelTol 1e-9, squares 1e-12): " + strjoin("`figures/" + string(cellfun(@(p) [n_(p)], cellstr(figlist), 'UniformOutput', false)) + "`", ", ");
md(end + 1) = "";

%% ---------------- PART 3: burns as catch rates
md(end + 1) = "## 3. Burns as catch rates";
md(end + 1) = "";
md(end + 1) = "**Caught** = both switches got a bridge (a segment of 0.05 s or less within 1 s of the switch): kind ""len"": the burn's start and end; kind ""gap"": the two ends of the off period. Not an error threshold. Counts are out of 10 start times. Plain N has no gap test, so it never places a bridge.";
md(end + 1) = "";
BUR.method = BUR.config;
for k = 1:3, BUR.method(startsWith(BUR.config, CTL(k) + "_loc")) = CTLN(k); end
for k = 1:3, BUR.method(startsWith(BUR.config, BASE(k) + "_fixed16")) = "plain " + BASEN(k) + " N = 16"; end
[g, P3] = findgroups(BUR(:, {'regime', 'kind', 'length', 'method', 'RelTol', 'delta'}));
P3.starts = splitapply(@numel, BUR.caught, g);
P3.caught = splitapply(@sum, BUR.caught, g);
P3.med_e_caught = splitapply(@(c, e) qq(e(c), 0.5), BUR.caught, BUR.e_end, g);
P3.med_e_missed = splitapply(@(c, e) qq(e(~c), 0.5), BUR.caught, BUR.e_end, g);
writetable(P3, fullfile(out, 'p3_burn_catch.csv'));
md(end + 1) = "Full table (every regime × kind × length × method × RelTol × δ, with median e_end of caught and of missed runs): `p3_burn_catch.csv`. Below: caught out of 10 for the three methods with controller, as AMGPI / l.s. / interp.; the plain N = 16 columns give the three plain methods the same way.";
md(end + 1) = "";
rts = [1e-8 1e-9 1e-10 1e-11 1e-12];
hdr = "| regime | kind | length (s) | δ |" + strjoin(compose(" %.0e |", rts), "") + " plain 1e-9 | plain 1e-12 |";
md(end + 1) = hdr;  md(end + 1) = "|---|---|---|---|" + strjoin(repmat("---|", 1, 7), "");
for rg = ["LEO" "MEO" "GEO" "HEO" "hard"]
    for kd = ["len" "gap"]
        for L = unique(P3.length)'
            for d = [8 16]
                line = sprintf("| %s | %s | %g | %d |", rg, kd, L, d);
                for rt = rts
                    line = line + " " + ccount(P3, rg, kd, L, d, rt, CTLN) + " |";
                end
                for rt = [1e-9 1e-12]
                    line = line + " " + ccount(P3, rg, kd, L, d, rt, "plain " + BASEN + " N = 16") + " |";
                end
                md(end + 1) = line; %#ok<AGROW>
            end
        end
    end
end
md(end + 1) = "";
% disagreements among the methods with controller
Bc = BUR(ismember(BUR.method, CTLN), :);
[g, D] = findgroups(Bc(:, {'regime', 'kind', 'length', 'start', 'RelTol', 'delta'}));
D.n = splitapply(@numel, Bc.caught, g);
D.ncaught = splitapply(@sum, Bc.caught, g);
D.who = splitapply(@(mm, c) strjoin(mm(c)', ", "), Bc.method, Bc.caught, g);
D = D(D.ncaught > 0 & D.ncaught < D.n, :);
writetable(D, fullfile(out, 'p3_burn_disagreements.csv'));
md(end + 1) = sprintf("### Starts where the methods with controller disagree (%d)", height(D));
md(end + 1) = "";
md(end + 1) = "| regime | kind | length (s) | start | RelTol | δ | caught by |";
md(end + 1) = "|---|---|---|---|---|---|---|";
for i = 1:height(D)
    md(end + 1) = sprintf("| %s | %s | %g | %d | %.0e | %d | %s |", D.regime(i), D.kind(i), D.length(i), D.start(i), D.RelTol(i), D.delta(i), D.who(i)); %#ok<AGROW>
end
md(end + 1) = "";

%% ---------------- PART 4: C3a failures
md(end + 1) = "## 4. Error falling along the arc (C3a failures), main and long14";
md(end + 1) = "";
md(end + 1) = "Population as in check C3a: runs not at the reference at the arc end; decided = at least 8 whole-orbit ends; fail = median error over the last quarter of them below the median over the first quarter. All δ included (8, 16, 32), as in `checks.csv`. % = failures / decided.";
md(end + 1) = "";
C = [RR.main; RR.long14];  C.mode = [repmat("main", height(RR.main), 1); repmat("long14", height(RR.long14), 1)];
C = C(~C.at_ref_end, :);
C.mname = plain_name(C.method, CTL, CTLN, BASE, BASEN);
C.dec = C.c3a ~= "not decided";  C.fail = C.c3a == "fail";
P4 = table();
for dim = ["mname" "family" "regime" "RelTol" "delta"]
    for m = ["main" "long14"]
        x = C(C.mode == m, :);
        [g, Q] = findgroups(x(:, char(dim)));
        Q.mode = repmat(m, height(Q), 1);  Q.dim = repmat(dim, height(Q), 1);
        Q.value = string(Q{:, 1});  Q(:, 1) = [];
        Q.runs = splitapply(@numel, x.dec, g);  Q.decided = splitapply(@sum, x.dec, g);  Q.failed = splitapply(@sum, x.fail, g);
        Q.pct = 100 * Q.failed ./ Q.decided;
        P4 = [P4; Q]; %#ok<AGROW>
    end
end
writetable(P4, fullfile(out, 'p4_c3a_breakdown.csv'));
[g, Full] = findgroups(C(:, {'mode', 'mname', 'family', 'regime', 'RelTol', 'delta'}));
Full.decided = splitapply(@sum, C.dec, g);  Full.failed = splitapply(@sum, C.fail, g);
writetable(Full, fullfile(out, 'p4_c3a_full_cross.csv'));
dn = struct('mname', "method", 'family', "family", 'regime', "regime", 'RelTol', "RelTol", 'delta', "δ");
for dim = ["mname" "family" "regime" "RelTol" "delta"]
    md(end + 1) = "### By " + dn.(dim);
    md(end + 1) = "";
    md(end + 1) = "| mode | " + dn.(dim) + " | runs | decided | failed | % of decided |";
    md(end + 1) = "|---|---|---|---|---|---|";
    x = P4(P4.dim == dim, :);
    for i = 1:height(x)
        md(end + 1) = sprintf("| %s | %s | %d | %d | %d | %.1f |", x.mode(i), x.value(i), x.runs(i), x.decided(i), x.failed(i), x.pct(i)); %#ok<AGROW>
    end
    md(end + 1) = "";
end
md(end + 1) = "Full cross (mode × method × family × regime × RelTol × δ): `p4_c3a_full_cross.csv`.";
md(end + 1) = "";
% sign test on the failing runs
Fl = C(C.fail, :);
Fl.config = Fl.method + "_loc" + compose("%.0e", Fl.RelTol);
S2 = SGN;  S2.method = regexprep(S2.config, '_loc[0-9.eE+-]+', '');
J = innerjoin(Fl(:, {'mode', 'arc_id', 'family_src', 'method', 'mname', 'RelTol', 'delta', 'family', 'regime', 'growth'}), ...
    S2(:, {'arc_id', 'family_src', 'method', 'RelTol', 'delta', 'n_whole', 'n_flips'}), 'Keys', {'arc_id', 'family_src', 'method', 'RelTol', 'delta'});
writetable(J, fullfile(out, 'p4_c3a_fail_sign.csv'));
md(end + 1) = "### Sign of the semi-major-axis error at the whole-orbit ends, failing runs";
md(end + 1) = "";
md(end + 1) = sprintf("Failing runs: %d; matched to their run file: %d. With at least one sign change of the signed semi-major-axis error (back-and-forth drift): %d. Without any: %d (listed below).", ...
    height(Fl), height(J), sum(J.n_flips > 0), sum(J.n_flips == 0));
md(end + 1) = "";
X = J(J.n_flips == 0, :);
md(end + 1) = "| mode | arc | family | regime | method | RelTol | δ | whole-orbit ends | last/first quarter median |";
md(end + 1) = "|---|---|---|---|---|---|---|---|---|";
for i = 1:height(X)
    md(end + 1) = sprintf("| %s | %d | %s | %s | %s | %.0e | %d | %d | %s |", X.mode(i), X.arc_id(i), X.family_src(i), X.regime(i), X.mname(i), ...
        X.RelTol(i), X.delta(i), X.n_whole(i), f3(X.growth(i))); %#ok<AGROW>
end
md(end + 1) = "";
writelines(md, mdf);
fprintf('DONE -> %s ; %s\n', mdf, out);

%% ================= local functions
function [SEG, SGN, BUR] = one_file(file, W)
SEG = table();  SGN = table();  BUR = table();
[~, folder] = fileparts(fileparts(file));
mode = string(extractAfter(folder, 'local_'));
if mode == "burn"
    L = load(file, 'segments', 'event_list', 'finals', 'arc_info');
    w = W(W.arc_id == L.arc_info.id, :);
    if isempty(w), return; end
    tk = sort(L.event_list.t(L.event_list.kind == "kick"));
    if w.kind == "len", sw = tk(1:2); else, sw = tk(2:3); end
    F = L.finals(~L.finals.skipped & ismember(L.finals.delta, [8 16]), :);
    G = L.segments;
    n = height(F);  caught = false(n, 1);
    for i = 1:n
        g = G(G.config == F.config(i) & G.delta == F.delta(i) & G.bridge, :);
        ok = arrayfun(@(t) any(g.ta - 1 <= t & g.tb + 1 >= t), sw);
        caught(i) = all(ok);
    end
    BUR = table(repmat(string(w.regime), n, 1), repmat(string(w.kind), n, 1), repmat(w.length, n, 1), repmat(w.start, n, 1), ...
        string(F.config), F.RelTol, F.delta, caught, F.e_final, 'VariableNames', {'regime', 'kind', 'length', 'start', 'config', ...
        'RelTol', 'delta', 'caught', 'e_end'});
    return
end
L = load(file, 'steps', 'finals', 'arc_info', 'ref_check');
S = L.steps;  F = L.finals;  ai = L.arc_info;
F = F(~F.skipped & ismember(F.delta, [8 16 32]), :);
fam = family3(string(F.family(1)));  fsrc = string(F.family(1));  rg = string(ai.regime);
% plain N = 12, 16 at 1e-12: failed segments
pc = F(endsWith(F.config, ["_fixed12_loc1e-12" "_fixed16_loc1e-12"]), :);
for i = 1:height(pc)
    s = S(S.config == pc.config(i) & S.delta == pc.delta(i), :);
    SEG = [SEG; table(mode, ai.id, fsrc, fam, rg, string(pc.config(i)), pc.delta(i), sum(s.leaves), sum(s.n_depth_limit), ...
        'VariableNames', {'mode', 'arc_id', 'family_src', 'family', 'regime', 'config', 'delta', 'nseg', 'nfail'})]; %#ok<AGROW>
end
% signed semi-major-axis error at whole-orbit ends (as analyze_local's C3a ends)
if ~isfield(L, 'ref_check') || isempty(L.ref_check) || ~ismember('da_chain', S.Properties.VariableNames), return; end
tO = L.ref_check.t;
nT = tO / ai.T_orb;  whole = abs(nT - round(nT)) < 1e-6 & round(nT) >= 1;
tW = tO(whole);
rows = cell(height(F), 1);
for i = 1:height(F)
    s = S(S.config == F.config(i) & S.delta == F.delta(i), :);
    [ok, loc] = ismembertol(tW, s.te, 1e-3, 'DataScale', 1);
    da = s.da_chain(loc(ok));
    sg = sign(da);  sg = sg(sg ~= 0);
    rows{i} = table(mode, ai.id, fsrc, string(F.config(i)), F.RelTol(i), F.delta(i), sum(ok), sum(diff(sg) ~= 0), ...
        'VariableNames', {'mode', 'arc_id', 'family_src', 'config', 'RelTol', 'delta', 'n_whole', 'n_flips'});
end
SGN = vertcat(rows{:});
end

function v = qq(x, p)
x = x(isfinite(x));
if isempty(x), v = NaN; else, v = quantile(x, p); end
end

function s = f3(x)
if ~isfinite(x), s = "–"; elseif abs(x) >= 1e4 || abs(x) < 1e-2, s = string(sprintf('%.2e', x)); else, s = string(sprintf('%.3g', x)); end
end

function [x, y] = uniq_sorted(x, y)
[x, o] = sort(x(:));  y = y(o);
[x, iu] = unique(x);  y = y(iu);
end

function s = ccount(P3, rg, kd, L, d, rt, names)
c = strings(1, numel(names));
for k = 1:numel(names)
    x = P3(P3.regime == rg & P3.kind == kd & P3.length == L & P3.delta == d & abs(P3.RelTol - rt) <= 1e-6 * rt & P3.method == names(k), :);
    if isempty(x), c(k) = "–"; else, c(k) = string(x.caught); end
end
s = strjoin(c, "/");
end

function n = plain_name(meth, CTL, CTLN, BASE, BASEN)
n = meth;
for k = 1:3
    n(meth == CTL(k)) = CTLN(k);
    f = startsWith(meth, BASE(k) + "_fixed");
    n(f) = "plain " + BASEN(k) + " N = " + extractAfter(meth(f), "_fixed");
end
end

function s = n_(p)
[~, a, b] = fileparts(p);  s = [a b];
end
