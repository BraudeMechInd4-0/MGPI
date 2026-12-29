function [arcs, gen_info] = generate_arcs(out_file, n_per_cell, nrev_set, seed, use_parallel)
%GENERATE_ARCS  The Paper 2 study's propagation arcs.
%
%   [arcs, gen_info] = generate_arcs()
%   [arcs, gen_info] = generate_arcs(out_file, n_per_cell, nrev_set, seed, use_parallel)
%
% A propagation-only port of AMDR generate_benchmark_testcases.m. The sampling is
% the same (satellite m and A/m, regime cuts on perigee/apogee altitude, uniform
% angles, tm = T_orb*(nrev + U), per-cell seed = seed + 100*nrev + regime index);
% the Lambert fields (r2, v2, dm, de, chord checks) are gone, and the analytic
% hitearth test is replaced by integrating the arc itself: an arc is rejected and
% resampled if the trajectory goes below Re + 100 km at any time.
%
% The screening integration is ode78 at 1e-10 with a terminal altitude event --
% enough to decide a 100 km threshold. The study's 1e-13 reference is computed
% separately by reference_arc.
%
% Defaults: out_file = <root>/paper2/results/arcs.mat ('' = do not save), 100 arcs per cell,
% nrev_set = [0 5 10 15 25], seed = 42, parallel if a pool can be used.
%
% Regime cuts (altitudes, km), identical to AMDR:
%   LEO  rp 350-2000,  ra rp-2000          MEO  rp 2000-20200, ra rp-20200
%   GEO  rp, ra 35286-36286                HEO  rp 350-1000,   ra 20000-42000
%   hard rp 200-350,   ra rp-42000
%
% arcs fields: id, regime, nrev, r0, v0, tm, A, m, a, e, inc, Omega, argp, nu0,
%              T_orb, rp, ra, rp_alt, ra_alt, min_alt (screening minimum altitude)

root = paper2_paths();
% out_file: [] (or omitted) -> the default path; '' -> do not save (tests, pilots).
if nargin < 1 || (isnumeric(out_file) && isempty(out_file)), out_file = fullfile(root, 'paper2', 'results', 'arcs.mat'); end
if nargin < 2 || isempty(n_per_cell),   n_per_cell = 100;          end
if nargin < 3 || isempty(nrev_set),     nrev_set = [0 5 10 15 25]; end
if nargin < 4 || isempty(seed),         seed = 42;                 end
if nargin < 5 || isempty(use_parallel), use_parallel = license('test', 'Distrib_Computing_Toolbox'); end

c = earthConstants();
regimes = {'LEO', 'MEO', 'GEO', 'HEO', 'hard'};
[NI, RI] = ndgrid(1:numel(nrev_set), 1:numel(regimes));
n_cells = numel(NI);
cells = cell(n_cells, 1);
attempted = zeros(n_cells, 1);

t0 = tic;
if use_parallel
    parfor k = 1:n_cells
        [cells{k}, attempted(k)] = generate_cell(n_per_cell, regimes{RI(k)}, RI(k), nrev_set(NI(k)), seed, c);
    end
else
    for k = 1:n_cells
        [cells{k}, attempted(k)] = generate_cell(n_per_cell, regimes{RI(k)}, RI(k), nrev_set(NI(k)), seed, c);
    end
end

arcs = vertcat(cells{:});
for i = 1:numel(arcs)
    arcs(i).id = i;
end
nrev_col = reshape(nrev_set(NI(:)), [], 1);
gen_info = struct('nrev', num2cell(nrev_col), 'regime', reshape(regimes(RI(:)), [], 1), ...
                  'accepted', n_per_cell, 'attempted', num2cell(attempted(:)), ...
                  'reject_rate', num2cell(1 - n_per_cell ./ attempted(:)), ...
                  'seed', seed, 'screen_tol', 1e-10, 'min_alt_km', 100, ...
                  'constants', c, 'wall_s', toc(t0));

if ~isempty(out_file)
    if ~isfolder(fileparts(out_file)), mkdir(fileparts(out_file)); end
    save(out_file, 'arcs', 'gen_info');
end
end

% -------------------------------------------------------------------------
function [list, attempted] = generate_cell(n_target, regime, ri, nrev, seed, c)
rng(seed + 100*nrev + ri, 'twister');
template = struct('id', 0, 'regime', regime, 'nrev', nrev, 'r0', zeros(1,3), 'v0', zeros(1,3), ...
                  'tm', 0, 'A', 0, 'm', 0, 'a', 0, 'e', 0, 'inc', 0, 'Omega', 0, 'argp', 0, ...
                  'nu0', 0, 'T_orb', 0, 'rp', 0, 'ra', 0, 'rp_alt', 0, 'ra_alt', 0, 'min_alt', 0);
list = repmat(template, n_target, 1);
accepted = 0;
attempted = 0;
while accepted < n_target
    attempted = attempted + 1;

    % Same draw order as AMDR generate_benchmark_testcases
    m        = 0.1 + rand() * (500 - 0.1);
    A_over_m = 0.001 + rand() * (0.013 - 0.001);
    A        = A_over_m * m * 1e-6;          % km^2
    switch regime
        case 'LEO'
            rp_alt = 350  + rand() * (2000 - 350);
            ra_alt = rp_alt + rand() * (2000 - rp_alt);
        case 'MEO'
            rp_alt = 2000 + rand() * (20200 - 2000);
            ra_alt = rp_alt + rand() * (20200 - rp_alt);
        case 'GEO'
            rp_alt = 35286 + rand() * 1000;
            ra_alt = 35286 + rand() * 1000;
            if ra_alt < rp_alt, [rp_alt, ra_alt] = deal(ra_alt, rp_alt); end
        case 'HEO'
            rp_alt = 350   + rand() * (1000 - 350);
            ra_alt = 20000 + rand() * (42000 - 20000);
        case 'hard'
            rp_alt = 200 + rand() * (350 - 200);
            ra_alt = rp_alt + rand() * (42000 - rp_alt);
    end
    rp  = c.Re + rp_alt;
    ra  = c.Re + ra_alt;
    a   = (rp + ra) / 2;
    ecc = (ra - rp) / (ra + rp);
    incl  = rand() * pi;
    Omega = rand() * 2 * pi;
    argp  = rand() * 2 * pi;
    nu0   = rand() * 2 * pi;
    T_orb = 2 * pi * sqrt(a^3 / c.mu);
    tm    = T_orb * (nrev + rand());
    [r0, v0] = posnvelos(a, ecc, incl, Omega, argp, nu0, c.mu);

    % Screening propagation with a terminal event at Re + 100 km
    arc = struct('A', A, 'm', m);
    f = force_model(arc, c);
    opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-10, 'Events', @(t, x) impact_event(t, x, c.Re + 100));
    try
        [~, X, te] = ode78(f, [0, tm], [r0, v0]', opts);
    catch
        continue
    end
    if ~isempty(te) || any(~isfinite(X), 'all')
        continue
    end
    min_alt = min(vecnorm(X(:, 1:3), 2, 2)) - c.Re;

    accepted = accepted + 1;
    list(accepted) = struct('id', 0, 'regime', regime, 'nrev', nrev, 'r0', r0(:)', 'v0', v0(:)', ...
        'tm', tm, 'A', A, 'm', m, 'a', a, 'e', ecc, 'inc', incl, 'Omega', Omega, 'argp', argp, ...
        'nu0', nu0, 'T_orb', T_orb, 'rp', rp, 'ra', ra, 'rp_alt', rp_alt, 'ra_alt', ra_alt, ...
        'min_alt', min_alt);
end
end

function [value, isterminal, direction] = impact_event(~, x, r_min)
value      = norm(x(1:3)) - r_min;
isterminal = 1;
direction  = -1;
end
