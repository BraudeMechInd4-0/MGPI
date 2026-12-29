cd(paper2_paths());
R = readtable('paper2/results/tables/local_main/runs.csv', 'TextType', 'string', 'Delimiter', ',');
N = readtable('paper2/results/tables/weekend_1218_analysis2/p2env_AMGPI_nonmonotone_d8.csv', 'TextType', 'string', 'Delimiter', ',');
N = N(N.rise_at_1e12 == 1, :);
X = table();
for i = 1:height(N)
    r = R(R.arc_id == N.arc_id(i) & R.family_src == N.family_src(i) & R.method == "AMGPI_Nmin12" & R.delta == 8, :);
    g = @(rt) r(abs(r.RelTol - rt) <= 1e-6 * rt, :);
    a = g(1e-10); b = g(1e-11); c = g(1e-12);
    X = [X; table(N.arc_id(i), N.group(i), a.e_end, a.at_ref_end, b.e_end, b.at_ref_end, c.e_end, c.at_ref_end, c.d_end, ...
        'VariableNames', {'arc', 'group', 'e10', 'ref10', 'e11', 'ref11', 'e12', 'ref12', 'd_end'})]; %#ok<AGROW>
end
X.ref10 = logical(X.ref10); X.ref11 = logical(X.ref11); X.ref12 = logical(X.ref12);
X.prev = X.e11;  X.prev(X.ref11) = X.e10(X.ref11);
X.kind = repmat("strict rise", height(X), 1);  X.kind(X.e12 == X.prev) = "tie";
X.ratio = X.e12 ./ X.d_end;  X.rise_d = (X.e12 - X.prev) ./ X.d_end;
X = sortrows(X, {'kind', 'group'});
disp(X(:, {'arc', 'group', 'e10', 'e11', 'ref11', 'e12', 'd_end', 'kind', 'ratio', 'rise_d'}));
fprintf('ties %d, strict %d, 1e-11 at ref (compared with 1e-10) %d, d_end==0 %d\n', sum(X.kind == "tie"), sum(X.kind == "strict rise"), sum(X.ref11), sum(X.d_end == 0));
s = X.kind == "strict rise" & X.d_end > 0;
fprintf('strict rises with d_end > 0: %d; e12/d_end median %.3g; <=100: %d; rise/d_end <= 10: %d\n', sum(s), median(X.ratio(s)), sum(X.ratio(s) <= 100), sum(X.rise_d(s) <= 10));
fprintf('strict rises by group:\n'); disp(groupcounts(X(X.kind == "strict rise", :), 'group'));
