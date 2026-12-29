% Part 2 of analysis 2 redone on lower envelopes (2026-12-20). Read-only on runs.csv.
root = paper2_paths();  cd(root);
T = fullfile(root, 'paper2', 'results', 'tables');  out = fullfile(T, 'weekend_1218_analysis2');
f1 = fullfile(out, 'p2env_equal_error_equal_cost.csv');  f2 = fullfile(out, 'p2env_AMGPI_nonmonotone_d8.csv');
mdf = fullfile(out, 'arc_level_envelopes.md');
assert(~isfile(f1) && ~isfile(f2) && ~isfile(mdf), 'output exists');
CTL = ["AMGPI_Nmin12" "AlsMCPI_Nmin12" "AintMCPI_Nmin12"];
CTLN = ["AMGPI" "adaptive l.s. MCPI" "adaptive interp. MCPI"];
GRP = ["natural LEO" "natural MEO" "natural GEO" "natural HEO" "natural hard" "thrust" "oneoff"];
O = readtable(fullfile(out, 'p2_equal_error_equal_cost.csv'), 'TextType', 'string', 'Delimiter', ',');
P = table();  NM = table();
for m = ["main" "long14"]
    R = readtable(fullfile(T, ['local_' char(m)], 'runs.csv'), 'TextType', 'string', 'Delimiter', ',');
    R = R(~R.skipped & ismember(R.delta, [8 16]), :);
    R.group = R.family;  nat = R.family == "natural";  R.group(nat) = "natural " + R.regime(nat);
    for d = [8 16]
        Aall = R(R.delta == d & ismember(R.method, CTL), :);
        A = Aall(~Aall.at_ref_end & isfinite(Aall.e_end), :);
        [ga, ka] = findgroups(A(:, {'arc_id', 'family_src'}));
        res = NaN(height(ka), 4);  grp = strings(height(ka), 1);
        for i = 1:height(ka)
            a = A(ga == i, :);  grp(i) = a.group(1);
            ca = a(a.method == CTL(1), :);
            % non-monotone AMGPI curves (as in analysis 2: RelTol order 1e-8 -> 1e-12)
            if d == 8 && m == "main" && height(ca) >= 2
                c = sortrows(ca, 'RelTol', 'descend');
                if any(diff(c.fevals_per_orbit) <= 0) || any(diff(c.e_end) >= 0)
                    rise = [false; diff(c.e_end) >= 0];
                    last = abs(c.RelTol(end) - 1e-12) <= 1e-18;
                    r12 = last && rise(end);
                    NM = [NM; table(ka.arc_id(i), ka.family_src(i), grp(i), height(c), any(rise), r12, any(rise(1:end - 1)) , ...
                        any(diff(c.fevals_per_orbit) <= 0), c.e_end(end), c.d_end(end), c.e_end(end) / c.d_end(end), ...
                        ifelse(r12, (c.e_end(end) - c.e_end(end - 1)) / c.d_end(end), NaN), ...
                        'VariableNames', {'arc_id', 'family_src', 'group', 'points', 'error_rise', 'rise_at_1e12', ...
                        'rise_before_1e12', 'cost_not_rising', 'e_1e12', 'd_end', 'e_over_d', 'rise_over_d'})]; %#ok<AGROW>
                end
            end
            if height(ca) < 2, continue; end
            [cA, eA, vcA, veA] = envelope(ca.fevals_per_orbit, ca.e_end);
            for k = 2:3
                cm = a(a.method == CTL(k), :);
                if isempty(cm), continue; end
                [~, ~, vc, ve] = envelope(cm.fevals_per_orbit, cm.e_end);     % MCPI corner points
                % cost at equal error: AMGPI's corner points (error strictly falling)
                if numel(veA) >= 2
                    in = ve >= min(veA) & ve <= max(veA);
                    if any(in)
                        cI = exp(interp1(log(flip(veA)), log(flip(vcA)), log(ve(in))));
                        res(i, 2 * k - 3) = median(vc(in) ./ cI);
                    end
                end
                % error at equal cost: AMGPI's envelope (running minimum, flat to its largest cost)
                [cu, iu] = unique(cA);  eu = eA(iu);
                if numel(cu) >= 2
                    in = vc >= min(cu) & vc <= max(cu);
                    if any(in)
                        eI = exp(interp1(log(cu), log(eu), log(vc(in))));
                        res(i, 2 * k - 2) = median(ve(in) ./ eI);
                    end
                end
            end
        end
        for g = [GRP "all"]
            s = true(height(ka), 1);  if g ~= "all", s = grp == g; end
            if ~any(s), continue; end
            for k = 2:3
                c = res(s, 2 * k - 3);  e = res(s, 2 * k - 2);
                P = [P; table(m, g, d, CTLN(k), sum(s), sum(isfinite(c)), qq(c, .5), qq(c, .25), qq(c, .75), ...
                    sum(isfinite(e)), qq(e, .5), qq(e, .25), qq(e, .75), 'VariableNames', {'mode', 'group', 'delta', 'method', ...
                    'arcs_total', 'arcs_eqerr', 'cost_ratio_med', 'cost_ratio_q25', 'cost_ratio_q75', ...
                    'arcs_eqcost', 'err_ratio_med', 'err_ratio_q25', 'err_ratio_q75'})]; %#ok<AGROW>
            end
        end
    end
end
writetable(P, f1);  writetable(NM, f2);
% ---- md
md = strings(0, 1);
md(end + 1) = "# Weekend 1218, analysis 2, part 2 redone on lower envelopes (2026-12-20)";
md(end + 1) = "";
md(end + 1) = "From `runs.csv` of main and long14; no new runs. Made by `arc_level_envelopes.m` (session scratchpad). CSVs: `paper2/results/tables/weekend_1218_analysis2/p2env_equal_error_equal_cost.csv`, `p2env_AMGPI_nonmonotone_d8.csv`. Original values: `p2_equal_error_equal_cost.csv` (analysis 2).";
md(end + 1) = "";
md(end + 1) = "**Envelope:** per arc, δ and method with controller, the RelTol points (1e-8 … 1e-12, points at the reference left out) sorted by cost; at each cost, the best error reached at or below that cost (running minimum). The MCPI is compared at its envelope's corner points (where the error strictly falls): cost ratio at equal error against AMGPI's corner points, error ratio at equal cost against AMGPI's envelope (flat up to its largest cost), both interpolated log-log. Per arc: median over its points; then median [q25, q75] over arcs. Ratios are MCPI / AMGPI. **Verdict** per group and δ: ""MCPIs as cheap or cheaper"" when both MCPIs' median cost ratio at equal error is ≤ 1, ""AMGPI cheaper"" when both are > 1, ""mixed"" otherwise.";
md(end + 1) = "";
for m = ["main" "long14"]
    md(end + 1) = "## " + m;
    md(end + 1) = "";
    md(end + 1) = "| group | δ | method (vs AMGPI) | arcs eq. error (orig / env) | cost ratio at equal error: original | envelope | arcs eq. cost (orig / env) | error ratio at equal cost: original | envelope |";
    md(end + 1) = "|---|---|---|---|---|---|---|---|---|";
    for g = [GRP "all"]
        for d = [8 16]
            for k = 2:3
                x = P(P.mode == m & P.group == g & P.delta == d & P.method == CTLN(k), :);
                o = O(O.mode == m & O.group == g & O.delta == d & O.method == CTLN(k), :);
                if isempty(x), continue; end
                md(end + 1) = sprintf("| %s | %d | %s | %d / %d | %s [%s, %s] | %s [%s, %s] | %d / %d | %s [%s, %s] | %s [%s, %s] |", g, d, CTLN(k), ...
                    o.arcs_eqerr, x.arcs_eqerr, f3(o.cost_ratio_med), f3(o.cost_ratio_q25), f3(o.cost_ratio_q75), ...
                    f3(x.cost_ratio_med), f3(x.cost_ratio_q25), f3(x.cost_ratio_q75), o.arcs_eqcost, x.arcs_eqcost, ...
                    f3(o.err_ratio_med), f3(o.err_ratio_q25), f3(o.err_ratio_q75), f3(x.err_ratio_med), f3(x.err_ratio_q25), f3(x.err_ratio_q75)); %#ok<SAGROW>
            end
        end
    end
    md(end + 1) = "";
    md(end + 1) = "### Verdict per group (cost at equal error), " + m;
    md(end + 1) = "";
    md(end + 1) = "| group | δ | original | envelope | changed? |";
    md(end + 1) = "|---|---|---|---|---|";
    for g = [GRP "all"]
        for d = [8 16]
            vo = verdict(O(O.mode == m & O.group == g & O.delta == d & O.method ~= "AMGPI", :).cost_ratio_med);
            vn = verdict(P(P.mode == m & P.group == g & P.delta == d, :).cost_ratio_med);
            if vo == "" && vn == "", continue; end
            md(end + 1) = sprintf("| %s | %d | %s | %s | %s |", g, d, vo, vn, ifelse(vo == vn, "no", "**yes**")); %#ok<SAGROW>
        end
    end
    md(end + 1) = "";
end
% ---- non-monotone AMGPI curves, main, δ 8
md(end + 1) = "## The non-monotone AMGPI curves, main, δ 8";
md(end + 1) = "";
md(end + 1) = sprintf("Curves counted as in analysis 2 (RelTol order 1e-8 → 1e-12, points at the reference left out; non-monotone = error not falling at some step, or cost not rising): **%d**.", height(NM));
md(end + 1) = "";
md(end + 1) = sprintf("- error rises at some step: %d; cost does not rise at some step: %d", sum(NM.error_rise), sum(NM.cost_not_rising));
md(end + 1) = sprintf("- rise at 1e-12 (the 1e-12 point is present and its error is at or above the next looser point's): **%d**; rise only before 1e-12: %d", sum(NM.rise_at_1e12), sum(NM.error_rise & ~NM.rise_at_1e12));
r = NM(NM.rise_at_1e12, :);
md(end + 1) = sprintf("- of the rises at 1e-12, within 10x of the reference uncertainty (e_end at 1e-12 ≤ 10·d_end): %d — none can be, since points at the reference were left out. e_end / d_end at 1e-12 for them: median %s, range %s to %s; ≤ 100: %d.", ...
    sum(r.e_over_d <= 10), f3(median(r.e_over_d)), f3(min(r.e_over_d)), f3(max(r.e_over_d)), sum(r.e_over_d <= 100));
md(end + 1) = sprintf("- size of the rise at 1e-12 against d_end ((e_end at 1e-12 − e_end at 1e-11) / d_end): ≤ 10 in %d of %d; median %s.", sum(r.rise_over_d <= 10), height(r), f3(median(r.rise_over_d)));
md(end + 1) = "";
md(end + 1) = "| group | curves | error rise | rise at 1e-12 | cost not rising |";
md(end + 1) = "|---|---|---|---|---|";
for g = GRP
    s = NM.group == g;  if ~any(s), continue; end
    md(end + 1) = sprintf("| %s | %d | %d | %d | %d |", g, sum(s), sum(NM.error_rise(s)), sum(NM.rise_at_1e12(s)), sum(NM.cost_not_rising(s))); %#ok<SAGROW>
end
md(end + 1) = "";
writelines(md, mdf);
fprintf('DONE -> %s\n', mdf);

function [c, e, vc, ve] = envelope(c, e)
% running-minimum envelope; vc, ve: corner points (error strictly falling)
[c, o] = sort(c(:));  e = e(o);
e = cummin(e(:));
k = [true; diff(e) < 0];
vc = c(k);  ve = e(k);
end

function v = verdict(x)
x = x(isfinite(x));
if numel(x) < 2, v = ""; elseif all(x <= 1), v = "MCPIs as cheap or cheaper"; elseif all(x > 1), v = "AMGPI cheaper"; else, v = "mixed"; end
end

function v = qq(x, p)
x = x(isfinite(x));
if isempty(x), v = NaN; else, v = quantile(x, p); end
end

function s = f3(x)
if ~isfinite(x), s = "–"; elseif abs(x) >= 1e4 || abs(x) < 1e-2, s = string(sprintf('%.2e', x)); else, s = string(sprintf('%.3g', x)); end
end

function y = ifelse(c, a, b)
if c, y = a; else, y = b; end
end
