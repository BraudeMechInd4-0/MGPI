function out = end_error_3way_matched(out_name, nmax, F, earlier)
%END_ERROR_3WAY_MATCHED  Two follow-ups to end_error_3way_table (user, 2026-12-24).
% Read-only on the thrust run (thrust_refv2, all three methods), same join and labels.
%
%   out = end_error_3way_matched()                tables/end_error_3way_thrust_refv2_500_matched
%   out = end_error_3way_matched(out_name, nmax)  first nmax arc files only (check runs);
%                                                 out_name may be an absolute path
%
% A  practical.csv: end_error_3way_table's table restricted to N >= 12 and delta >= 8.
% B  matched hardness, HEO and hard: segments binned by (delta, N, decade of H_s),
%    decade = floor(log10(H_s)); H_s from the thrust rows themselves (MGPI 0.5's row; the
%    three methods' H_s must agree). Labels "kink" (band-edge crossing inside, no switch)
%    and "smooth". All statistics over segments where all three methods converged.
%    matched_bins.csv: per bin, counts of both labels (all segments, all-three-converged)
%    and per method the median e_end of each label and their ratio kink / smooth; a bin is
%    matched when both labels have at least one all-three-converged segment.
%    matched_summary.csv: per regime x method, the median over matched bins of the ratio,
%    the bins, and the kink segments in matched and in unmatched bins.
% Check: the unfiltered table is recomputed and compared with
% tables/end_error_3way_thrust_refv2_500/end_error_by_regime_label.csv (written as
% check_unfiltered_vs_earlier.txt). Refuses an existing output folder.

if nargin < 1 || isempty(out_name), out_name = 'end_error_3way_thrust_refv2_500_matched'; end
if nargin < 2 || isempty(nmax), nmax = Inf; end
if nargin < 3 || isempty(F), F = 3e-8; end   % floor (2026-12-24: 1e-8 re-analysis)
meth = ["MGPI0.5" "interpolating MCPI" "least-squares MCPI"];
regs = ["LEO" "MEO" "GEO" "HEO" "hard"];
labs = ["kick" "kink" "both" "smooth"];
base = fullfile(paper2_paths(), 'paper2', 'results');
td = fullfile(base, 'tables', out_name);
if contains(out_name, ':'), td = out_name; end
if isfolder(td), error('end_error_3way_matched:exists', 'refusing to overwrite %s', td); end
fl = dir(fullfile(base, 'thrust_refv2', 'arc_*.mat'));
fl = fl(1:min(numel(fl), nmax));
nm = fullfile({fl.folder}, {fl.name});
parts = cell(numel(nm), 1);
parfor k = 1:numel(nm)
    L = load(nm{k}, 'rows', 'switches', 'edge_events');
    sw = L.switches(:);
    R = L.rows;                          % one thrust run holds all three methods
    ee = [];  if isfield(L, 'edge_events') && ~isempty(L.edge_events), ee = L.edge_events.t(:); end
    c = string(R.cell);
    P = R(c == meth(1), {'arc_id', 'regime', 'delta', 'N', 'seg', 'ts', 'te', 'H_s', 'e_end', 'converged'});
    P.Properties.VariableNames(end-2:end) = {'H1', 'e1', 'c1'};
    for m = 2:3
        B = R(c == meth(m), {'arc_id', 'delta', 'N', 'seg', 'H_s', 'e_end', 'converged'});
        B.Properties.VariableNames(end-2:end) = {sprintf('H%d', m), sprintf('e%d', m), sprintf('c%d', m)};
        nA = height(P);
        P = innerjoin(P, B, 'Keys', {'arc_id', 'delta', 'N', 'seg'});
        if height(P) ~= nA || height(B) ~= nA
            error('end_error_3way_matched:join', '%s: %d / %d rows of %s joined', nm{k}, height(P), nA, meth(m));
        end
    end
    lab = strings(height(P), 1);
    for i = 1:height(P)
        ks = any(sw > P.ts(i) & sw < P.te(i));  kk = any(ee > P.ts(i) & ee < P.te(i));
        if ks && kk, lab(i) = "both"; elseif ks, lab(i) = "kick"; elseif kk, lab(i) = "kink"; else, lab(i) = "smooth"; end
    end
    P.label = lab;  P.regime = string(P.regime);
    parts{k} = P(:, {'regime', 'label', 'delta', 'N', 'H1', 'H2', 'H3', 'e1', 'c1', 'e2', 'c2', 'e3', 'c3'});
end
P = vertcat(parts{:});
fprintf('%d arc files, %d segments per method\n', numel(nm), height(P));
Hd = max(abs(P.H2 - P.H1), abs(P.H3 - P.H1));
fprintf('H_s: max |difference| between methods %.3g; NaN %d; <= 0 %d\n', max(Hd), nnz(isnan(P.H1)), nnz(P.H1 <= 0));
if ~(max(Hd) == 0), error('end_error_3way_matched:Hs', 'H_s differs between methods'); end
E = [P.e1 P.e2 P.e3];  C = logical([P.c1 P.c2 P.c3]);
mkdir(td);

% check: unfiltered table vs the earlier one
G0 = regime_label_table(P, E, C, true(height(P), 1), regs, labs, meth, F);
fid = fopen(fullfile(td, 'check_unfiltered_vs_earlier.txt'), 'w');
if nargin < 4 || isempty(earlier), earlier = 'end_error_3way_thrust_refv2_500'; end   % the unfiltered table to check against
ef = fullfile(base, 'tables', earlier, 'end_error_by_regime_label.csv');
if isfinite(nmax)
    fprintf(fid, 'check run on %d arc files: no comparison with the 500-arc table\n', numel(nm));
else
    O = readtable(ef, 'TextType', 'string');
    v = {'segments', 'converged_pct', 'all3_converged', 'median_e_end_km', 'p90_e_end_km', 'above_floor_pct'};
    same = isequal(O.regime, G0.regime) && isequal(O.label, G0.label) && isequal(O.method, G0.method);
    for j = 1:numel(v)
        d = max(abs(O.(v{j}) - G0.(v{j})) ./ max(abs(O.(v{j})), realmin), [], 'omitnan');
        nanok = isequal(isnan(O.(v{j})), isnan(G0.(v{j})));
        fprintf(fid, '%-16s max rel diff %.3g, NaN pattern equal %d\n', v{j}, d, nanok);
        fprintf('check %-16s max rel diff %.3g, NaN pattern equal %d\n', v{j}, d, nanok);
        same = same && nanok && d < 1e-12;
    end
    fprintf(fid, 'unfiltered table equals %s: %d\n', ef, same);
    fprintf('unfiltered table equals the earlier table: %d\n', same);
end
fclose(fid);

% A: practical settings
A = regime_label_table(P, E, C, P.N >= 12 & P.delta >= 8, regs, labs, meth, F);
writetable(A, fullfile(td, 'practical.csv'));
out.A = A;

% B: matched hardness
dec = floor(log10(P.H1));
a3 = all(C, 2);
rows = {};  summ = {};
for r = ["HEO" "hard"]
    in = P.regime == r & (P.label == "kink" | P.label == "smooth") & isfinite(dec);
    nbad = nnz(P.regime == r & (P.label == "kink" | P.label == "smooth") & ~isfinite(dec));
    if nbad, fprintf('%s: %d kink/smooth segments without a finite H_s decade, left out\n', r, nbad); end
    [g, K] = findgroups(table(P.delta(in), P.N(in), dec(in), 'VariableNames', {'delta', 'N', 'Hs_decade'}));
    lk = P.label(in) == "kink";  ok = a3(in);  Ei = E(in, :);
    K = [table(repmat(r, height(K), 1), 'VariableNames', {'regime'}) K]; %#ok<AGROW>
    K.n_kink = accumarray(g, lk);
    K.n_smooth = accumarray(g, ~lk);
    K.n_kink_all3 = accumarray(g, lk & ok);
    K.n_smooth_all3 = accumarray(g, ~lk & ok);
    K.matched = K.n_kink_all3 > 0 & K.n_smooth_all3 > 0;
    sn = ["MGPI" "intMCPI" "lsMCPI"];
    for m = 1:3
        mk = accumarray(g(lk & ok), Ei(lk & ok, m), [height(K) 1], @median, NaN);
        ms = accumarray(g(~lk & ok), Ei(~lk & ok, m), [height(K) 1], @median, NaN);
        K.("median_e_kink_" + sn(m) + "_km") = mk;
        K.("median_e_smooth_" + sn(m) + "_km") = ms;
        K.("ratio_" + sn(m)) = mk ./ ms;
        K.("ratio_" + sn(m))(~K.matched) = NaN;
    end
    rows{end+1} = K; %#ok<AGROW>
    for m = 1:3
        rt = K.("ratio_" + sn(m))(K.matched);
        summ{end+1} = table(r, meth(m), nnz(K.matched), height(K), median(rt), ...
            sum(K.n_kink(K.matched)), sum(K.n_kink(~K.matched)), ...
            sum(K.n_kink_all3(K.matched)), sum(K.n_kink_all3(~K.matched)), sum(K.n_kink), ...
            'VariableNames', {'regime', 'method', 'matched_bins', 'bins', 'median_ratio_kink_over_smooth', ...
            'kink_in_matched', 'kink_in_unmatched', 'kink_all3_in_matched', 'kink_all3_in_unmatched', 'kink_total'}); %#ok<AGROW>
    end
end
Bb = vertcat(rows{:});  Bs = vertcat(summ{:});
writetable(Bb, fullfile(td, 'matched_bins.csv'));
writetable(Bs, fullfile(td, 'matched_summary.csv'));
out.B_bins = Bb;  out.B_summary = Bs;
disp(A);  disp(Bs);
fprintf('written to %s\n', td);
end

function G = regime_label_table(P, E, C, sel, regs, labs, meth, F)
% as end_error_3way_table, on the segments sel
n = numel(regs) * numel(labs) * numel(meth);
regime = strings(n, 1);  label = regime;  method = regime;  status = regime;
[segments, all3_converged] = deal(zeros(n, 1));
[converged_pct, median_e_end_km, p90_e_end_km, above_floor_pct] = deal(NaN(n, 1));
r = 0;
for ir = 1:numel(regs)
    for il = 1:numel(labs)
        in = sel & P.regime == regs(ir) & P.label == labs(il);
        a3 = in & all(C, 2);
        for m = 1:numel(meth)
            r = r + 1;
            regime(r) = regs(ir);  label(r) = labs(il);  method(r) = meth(m);
            segments(r) = nnz(in);  all3_converged(r) = nnz(a3);
            if segments(r) == 0, status(r) = "none"; continue; end
            status(r) = "ok";
            converged_pct(r) = 100 * mean(C(in, m));
            if all3_converged(r) == 0, continue; end
            e = E(a3, m);
            median_e_end_km(r) = median(e);
            p90_e_end_km(r) = prctile(e, 90);
            above_floor_pct(r) = 100 * mean(e > F);
        end
    end
end
G = table(regime, label, method, status, segments, converged_pct, all3_converged, ...
    median_e_end_km, p90_e_end_km, above_floor_pct);
G.floor_km = repmat(F, n, 1);
end
