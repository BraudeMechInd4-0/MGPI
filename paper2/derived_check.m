% Synthetic check of the two derived results in MGPI_paper_results.md section 8.3.
% (1) One sweep, same node values: least-squares fit + integrate vs interpolate + integrate,
%     end value and interior node values. LGL (MGPI vs Lobatto IIIA), CGL (l.s. vs interp. MCPI).
% (2) Converged Picard on two-body motion (1/8 LEO orbit): end-point difference of the same pairs.
paper2_paths();
g = @(t) exp(sin(3 * t)) + 0.3 * cos(7 * t);          % smooth test integrand
fprintf('(1) one sweep, integral of g from -1: |end diff|, max |interior node diff|\n');
fprintf('  n   LGL: l.s.-IIIA end   interior      CGL: l.s.-interp end   interior\n');
for n = 6:17
    d = zeros(1, 4);
    for a = [0.5 0]
        sL = mgpi_setup(n, a);                          % least squares, n nodes, n-1 coefficients
        sI = mgpi_setup(n + 1, a, struct('M', n));      % square: interpolation on the same n nodes
        assert(max(abs(sL.tau - sI.tau)) < 1e-14);
        F = g(sL.tau(:));
        xL = sL.C * (sL.P_fwd * (sL.A * F));
        xI = sI.C * (sI.P_fwd * (sI.A * F));
        k = 1 + 2 * (a == 0);
        d(k) = abs(xL(end) - xI(end));  d(k + 1) = max(abs(xL(2:end-1) - xI(2:end-1)));
    end
    fprintf('%3d   %10.2e  %10.2e        %10.2e  %10.2e\n', n, d);
end

fprintf('\n(2) converged Picard, two-body, 1/8 LEO orbit: |end-point difference| (km)\n');
mu = 398600.4418;  r0 = 6378.137 + 500;  v0 = sqrt(mu / r0);
x0 = [r0 0 0 0 v0 * 0.99 v0 * 0.1];
T = 2 * pi * sqrt(r0^3 / mu);  h = T / 8;
f = @(t, x) [x(:, 4:6), -mu * x(:, 1:3) ./ vecnorm(x(:, 1:3), 2, 2).^3];
fprintf('  n   MGPI - IIIA     l.s. MCPI - interp. MCPI\n');
for n = 8:17
    e = zeros(1, 2);
    for a = [0.5 0]
        o = struct('alpha', a, 'N', n, 'AbsTol', 1e-10, 'RelTol', 0, 'maxIter', 2000, 'Sec', h);
        [~, xa] = odeMPGI(f, [0 h], x0, o);
        o.N = n + 1;  o.M = n;
        [~, xb] = odeMPGI(f, [0 h], x0, o);
        e(1 + (a == 0)) = norm(xa(end, 1:3) - xb(end, 1:3));
    end
    fprintf('%3d   %10.2e      %10.2e\n', n, e);
end
