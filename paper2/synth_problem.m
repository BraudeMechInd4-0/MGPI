function pb = synth_problem(kind, p)
%SYNTH_PROBLEM  Test 2 synthetic problems on one segment, t in [-1, 1].
%
%   pb = synth_problem('runge', struct('a', 10, 't0', 0.5))
%   pb = synth_problem('peaked_linear', struct('a', 10, 't0', 0.5, 'k0', 1))
%   pb = synth_problem('peaked_oscillator', struct('a', 10, 't0', 0.5, 'w0', 1, 'b', 4))
%
% All three put a peak of sharpness a at position t0 in the segment.
%   runge              y' = 1/(1 + a^2 (t - t0)^2), y(-1) = 0. The force does not
%                      depend on y, so one Picard step gives the converged answer:
%                      pure fit + integration (quadrature). Exact:
%                      y(t) = [atan(a(t - t0)) - atan(a(-1 - t0))] / a
%   peaked_linear      x' = -k(t) x, k = k0/(1 + a^2 (t - t0)^2), x(-1) = 1. Exact:
%                      x(t) = exp(-(k0/a) [atan(a(t - t0)) - atan(a(-1 - t0))])
%                      k0 sets the coupling (how much the iteration matters).
%   peaked_oscillator  x'' = -w(t)^2 x, w = w0 (1 + b/(1 + a^2 (t - t0)^2)),
%                      x(-1) = 1, x'(-1) = 0. No closed form: ode89 reference at
%                      RelTol = AbsTol = 1e-14, dense output (deval).
%
% pb fields: kind, p, f (odeMPGI form: f(t, X) with t a column of node times and X
% one state per row; returns one derivative per row), x0 (row), exact(t) (rows of
% states at the column t), dim.

pb.kind = kind;  pb.p = p;
a = p.a;  t0 = p.t0;
switch kind
    case 'runge'
        pb.dim = 1;
        pb.f = @(t, x) 1 ./ (1 + a^2 * (t(:) - t0).^2);
        pb.x0 = 0;
        pb.exact = @(t) (atan(a * (t(:) - t0)) - atan(a * (-1 - t0))) / a;
    case 'peaked_linear'
        k0 = p.k0;
        pb.dim = 1;
        pb.f = @(t, x) -k0 ./ (1 + a^2 * (t(:) - t0).^2) .* x(:, 1);
        pb.x0 = 1;
        pb.exact = @(t) exp(-(k0 / a) * (atan(a * (t(:) - t0)) - atan(a * (-1 - t0))));
    case 'peaked_oscillator'
        w0 = p.w0;  b = p.b;
        pb.dim = 2;
        w = @(t) w0 * (1 + b ./ (1 + a^2 * (t(:) - t0).^2));
        pb.f = @(t, x) [x(:, 2), -w(t).^2 .* x(:, 1)];
        pb.x0 = [1 0];
        o = odeset('RelTol', 1e-14, 'AbsTol', 1e-14, 'MaxStep', 1 / (50 * max(a, 1)));
        sol = ode89(@(t, y) [y(2); -w(t)^2 * y(1)], [-1 1], [1; 0], o);
        pb.exact = @(t) deval(sol, t(:)')';
    otherwise
        error('synth_problem: unknown kind ''%s''', kind);
end
end
