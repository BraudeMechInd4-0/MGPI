function G = end_error_3way_table(out_name, nmax, F)
%END_ERROR_3WAY_TABLE  Absolute segment-end errors of the three methods on the thrust
% run, by regime and segment label (user, 2026-12-24). Read-only on the runs.
%
%   G = end_error_3way_table()                 all 500 arcs, tables/end_error_3way_thrust_refv2_500
%   G = end_error_3way_table(out_name, nmax)   first nmax arc files only (check runs)
%
% Rows: thrust_refv2 (all three methods in one run), joined on (arc_id, delta, N, seg). Label per segment as silent_failure_table / analyze_detect:
% "kick" (a thrust switch strictly inside (ts, te)), "kink" (a band-edge crossing of the
% reference inside), "both", "smooth". All delta and N pooled.
% Per regime x label x method:
%   segments         segments of the group (the same for all three methods)
%   converged_pct    % of the segments where this method converged
%   all3_converged   segments where all three methods converged
%   median_e_end_km, p90_e_end_km, above_floor_pct (e_end > 3e-8 km):
%                    over the all-three-converged segments
% Regime x label groups with no segments get a row with segments 0 and status "none".
% Writes tables/<out_name>/end_error_by_regime_label.csv (refuses an existing folder).

if nargin < 1 || isempty(out_name), out_name = 'end_error_3way_thrust_refv2_500'; end
if nargin < 2 || isempty(nmax), nmax = Inf; end
if nargin < 3 || isempty(F), F = 3e-8; end   % floor (2026-12-24: 1e-8 re-analysis)
meth = ["MGPI0.5" "interpolating MCPI" "least-squares MCPI"];
regs = ["LEO" "MEO" "GEO" "HEO" "hard"];
labs = ["kick" "kink" "both" "smooth"];
base = fullfile(paper2_paths(), 'paper2', 'results');
td = fullfile(base, 'tables', out_name);
if contains(out_name, ':'), td = out_name; end     % an absolute path (check runs outside tables/)
if isfolder(td), error('end_error_3way_table:exists', 'refusing to overwrite %s', td); end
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
    P = R(c == meth(1), {'arc_id', 'regime', 'delta', 'N', 'seg', 'ts', 'te', 'e_end', 'converged'});
    P.Properties.VariableNames(end-1:end) = {'e1', 'c1'};
    for m = 2:3
        B = R(c == meth(m), {'arc_id', 'delta', 'N', 'seg', 'e_end', 'converged'});
        B.Properties.VariableNames(end-1:end) = {sprintf('e%d', m), sprintf('c%d', m)};
        nA = height(P);
        P = innerjoin(P, B, 'Keys', {'arc_id', 'delta', 'N', 'seg'});
        if height(P) ~= nA || height(B) ~= nA
            error('end_error_3way_table:join', '%s: %d / %d rows of %s joined', nm{k}, height(P), nA, meth(m));
        end
    end
    lab = strings(height(P), 1);
    for i = 1:height(P)
        ks = any(sw > P.ts(i) & sw < P.te(i));  kk = any(ee > P.ts(i) & ee < P.te(i));
        if ks && kk, lab(i) = "both"; elseif ks, lab(i) = "kick"; elseif kk, lab(i) = "kink"; else, lab(i) = "smooth"; end
    end
    P.label = lab;  P.regime = string(P.regime);
    parts{k} = P(:, {'regime', 'label', 'e1', 'c1', 'e2', 'c2', 'e3', 'c3'});
end
P = vertcat(parts{:});
fprintf('%d arc files, %d segments per method\n', numel(nm), height(P));
extra = setdiff(unique(P.regime), regs);
if ~isempty(extra), error('end_error_3way_table:regime', 'unexpected regime %s', strjoin(extra, ', ')); end
E = [P.e1 P.e2 P.e3];  C = logical([P.c1 P.c2 P.c3]);
n = numel(regs) * numel(labs) * numel(meth);
regime = strings(n, 1);  label = regime;  method = regime;  status = regime;
[segments, all3_converged] = deal(zeros(n, 1));
[converged_pct, median_e_end_km, p90_e_end_km, above_floor_pct] = deal(NaN(n, 1));
r = 0;
for ir = 1:numel(regs)
    for il = 1:numel(labs)
        in = P.regime == regs(ir) & P.label == labs(il);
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
mkdir(td);
writetable(G, fullfile(td, 'end_error_by_regime_label.csv'));
disp(G);
fprintf('written to %s\n', td);
end
