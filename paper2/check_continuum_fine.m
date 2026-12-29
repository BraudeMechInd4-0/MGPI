% H3 prediction on the node continuum: with measure-1 interpolatory weights every
% alpha_n should behave like Clenshaw-Curtis (rule exact to M-1); only alpha_n = 0.5
% (where those weights are the Gauss-Lobatto weights, exact to 2M-3) should stand out.
T = readtable(fullfile(paper2_paths(), 'paper2', 'results', 'tables', 'test2', 'test2_synth_alpha_fine.csv'), 'TextType', 'string');
for k = {'k0', 'w0', 'b'}, T.(k{1})(isnan(T.(k{1}))) = -1; end
T.unit = strcat(T.problem, '_', string(T.a), '_', string(T.t0), '_', string(T.k0), '_', string(T.w0), '_', string(T.b), '_', string(T.N));
fl = 1e-13;
L = @(e) log10(max(e, fl));
base = T(T.cell == "CGL/CC", {'unit', 'problem', 'a', 'N', 'e_end', 'converged'});
base.Properties.VariableNames(5:6) = {'eB', 'cB'};
mc = T(T.cell == "CGL/Cheb" | T.cell == "least-squares MCPI", {'unit', 'e_end', 'converged'});   % old / current run_test2 name (2026-12-22)
mc.Properties.VariableNames(2:3) = {'eM', 'cM'};
base = innerjoin(base, mc, 'Keys', 'unit');
% exactness of each rule (polynomial degree integrated exactly with measure 1), M = 16
fprintf('Degree of exactness for integral f dtau of each rule, M = 16 nodes:\n');
for an = [0.3 0.35 0.4 0.45 0.5 0.55 0.6 0.65 0.7]
    for wr = ["own" "meas1"]
        if wr == "own", s = mgpi_setup(16, 0.5, struct('alpha_nodes', an));
        else,           s = mgpi_setup(16, 0.5, struct('alpha_nodes', an, 'weights', 'interp', 'beta', 0.5)); end
        w = 2 * s.w / sum(s.w);  t = s.tau(:);  d = -1;
        for k = 0:40
            ex = (1 - (-1)^(k+1)) / (k + 1);
            if abs(w' * t.^k - ex) > 1e-12, break; end
            d = k;
        end
        fprintf('  alpha_n %5.2f, %-5s weights: exact to degree %d\n', an, wr, d);
    end
end
fprintf('\nmean log10 R vs CGL/CC (positive = cell better than Clenshaw-Curtis), and vs MCPI in brackets;\n');
fprintf('all three converged, not all below 1e-13. Columns: a = 1 even, a = 1 odd, a = 3 even, a = 3 odd.\n');
for an = [0.3 0.35 0.4 0.45 0.5 0.55 0.6 0.65 0.7]
    for wr = ["own" "meas1"]
        c = sprintf("GGL(%g)/%s", an, wr);
        X = T(T.cell == c, {'unit', 'e_end', 'converged'});
        J = innerjoin(base, X, 'Keys', 'unit');
        ok = J.cB & J.cM & J.converged & ~(J.eB < fl & J.eM < fl & J.e_end < fl);
        J = J(ok, :);
        rB = L(J.eB) - L(J.e_end);  rM = L(J.eM) - L(J.e_end);
        fprintf('  %-17s', c);
        for a = [1 3]
            for par = [0 1]
                s = J.a == a & mod(J.N, 2) == par;
                fprintf('  %6.2f (%5.2f)', mean(rB(s)), mean(rM(s)));
            end
        end
        fprintf('\n');
    end
end
