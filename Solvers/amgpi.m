function [t, X, info] = amgpi(f, tspan, x0, opts)
%AMGPI  Discontinuity-aware MGPI orbit propagator (Paper 2): Picard iteration on a fixed grid of
% segments per orbit, with a per-step error test, automatic choice of N, and detection
% and cutting of force discontinuities (thrust switches, burns, drag band edges).
%
%   [t, X] = amgpi(f, tspan, x0)
%   [t, X, info] = amgpi(f, tspan, x0, opts)
%
% f      force, in odeMPGI's form: f(t, X) with t a column of node times (s) and X the
%        states at those nodes, one row each (km, km/s). It returns the state
%        derivative (one row per node) and, as a second output, the non-gravitational
%        part of the acceleration (one row per node, 3 columns: drag, SRP, thrust, ...),
%        which the propagator uses to tell gravity failures from discontinuities. Return
%        zeros(n, 3) if there is none. orbit_eq_J6_drag_SRP_moon has this form, e.g.
%          c = earthConstants();
%          f = @(t, X) orbit_eq_J6_drag_SRP_moon(t, X, c.mu, c.Cd, A, m, c.Re, c.J, ...
%                                               c.jdepoch, c.rhoSRP, c.Cr, A, c.muM);
% tspan  [t0 tf] (s); f is called with absolute times in [t0, tf]
% x0     initial state [r v] (km, km/s), 1 x 6
% opts   (all optional)
%   RelTol    relative tolerance per step                       (default 1e-10)
%   AbsTol_r  absolute position tolerance per step, km           (default 1e-12)
%   AbsTol_v  absolute velocity tolerance per step, km/s         (default 1e-15)
%   delta     segments (grid steps) per orbit                    (default 16)
%   T_orb     orbital period used for the grid, s     (default: two-body period of x0)
%   mu        gravitational parameter for T_orb, km^3/s^2       (default earthConstants)
%   method    "MGPI0.5" (default), "least-squares MCPI" or "interpolating MCPI"
%   Nmin      smallest N of the N rule                           (default 12)
%
% t      [t0; the end time of every accepted piece] (s), column
% X      the state at those times, one row each
% info   fevals (force evaluations, discarded solves included), n_steps, complete
%        (false if the run ended early), stop ("" or why it ended: "nonconverged",
%        "solve_error", "nonfinite"), stop_t, n_nonconv, x_end; steps (one row per grid
%        step: N, solves, force evaluations, depth, cuts, ...); pieces (ta, tb, N of
%        every accepted piece); config (the march_arc configuration)
%
% The tolerances are those of the paper's runs (RelTol 1e-8 to 1e-12, AbsTol 1e-12 km
% and 1e-15 km/s). The method is march_arc with amgpi_local's configuration; see their
% headers for the algorithm.

if nargin < 4 || isempty(opts), opts = struct(); end
d = struct('RelTol', 1e-10, 'AbsTol_r', 1e-12, 'AbsTol_v', 1e-15, 'delta', 16, 'T_orb', [], ...
    'mu', [], 'method', "MGPI0.5", 'Nmin', 12);
for k = fieldnames(opts)'
    if ~isfield(d, k{1}), error('amgpi:option', 'unknown option %s', k{1}); end
    d.(k{1}) = opts.(k{1});
end
x0 = x0(:)';
if numel(x0) ~= 6, error('amgpi:x0', 'x0 must have 6 elements [r v]'); end
if numel(tspan) ~= 2 || ~(tspan(2) > tspan(1)), error('amgpi:tspan', 'tspan must be [t0 tf] with tf > t0'); end
t0 = tspan(1);
if isempty(d.T_orb)
    if isempty(d.mu), c = earthConstants();  d.mu = c.mu; end
    a = 1 / (2 / norm(x0(1:3)) - norm(x0(4:6))^2 / d.mu);
    if ~(a > 0), error('amgpi:orbit', 'x0 is not on an elliptic orbit; give opts.T_orb'); end
    d.T_orb = 2 * pi * sqrt(a^3 / d.mu);
end
cfg = amgpi_local(struct('RelTol', d.RelTol, 'AbsTol_r', d.AbsTol_r, 'AbsTol_v', d.AbsTol_v), ...
    string(d.method), d.Nmin);
arc = struct('id', 0, 'T_orb', d.T_orb, 'tm', tspan(2) - t0, 'x0', x0);
ev = table(zeros(0, 1), strings(0, 1), 'VariableNames', {'t', 'kind'});
[S, ~, fin, Lv] = march_arc(arc, @fs, [], ev, cfg, struct(), containers.Map(), d.delta);

L = Lv(~cellfun(@isempty, Lv(:)));
I = cell2mat(cellfun(@(v) v.leafI, L, 'UniformOutput', false));
N = cell2mat(cellfun(@(v) v.leafN(:), L, 'UniformOutput', false));
XL = cell2mat(cellfun(@(v) v.leafX, L, 'UniformOutput', false));
[~, o] = sort(I(:, 1));  I = I(o, :);  N = N(o);  XL = XL(o, :);
t = [t0; t0 + I(:, 2)];
X = [x0; XL(:, 7:12)];
if nargout > 2
    info = struct('fevals', fin.fevals, 'n_steps', fin.n_steps, 'complete', fin.complete, ...
        'stop', fin.stop, 'stop_t', t0 + fin.stop_t, 'n_nonconv', fin.n_nonconv, 'x_end', fin.x_end, ...
        'steps', S, 'pieces', table(t0 + I(:, 1), t0 + I(:, 2), N, 'VariableNames', {'ta', 'tb', 'N'}), ...
        'config', cfg);
end

    function varargout = fs(tt, xx)
        % the force in the propagator's time (0 at t0)
        [varargout{1:nargout}] = f(tt + t0, xx);
    end
end
