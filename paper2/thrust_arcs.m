function arcs = thrust_arcs(n_per_cell, acc_ms2, half_deg, seed, out_file)
%THRUST_ARCS  Continuous-thrust family: existing arcs with apogee thrust added.
%
%   arcs = thrust_arcs()                         20 per regime x nrev (500), 1e-4 m/s^2, +-30 deg
%   arcs = thrust_arcs(n_per_cell, acc_ms2, half_deg, seed, out_file)
%
% Picks n_per_cell arcs from every (regime, nrev) cell of paper2/results/arcs.mat
% (same id, r0, v0, tm, A, m) and adds arc.thrust:
%   acc       thrust acceleration A in km/s^2 (acc_ms2 * 1e-3)
%   half_deg  window half-width (deg), cos_half = cos(half_deg)
%   a_hat     apogee direction at t0: -e/|e|, e the eccentricity vector of (r0, v0)
%   h_hat     orbit normal at t0
%   b_hat     h_hat x a_hat (in-plane, 90 deg from apogee)
% Thrust is on while the position is within half_deg of a_hat (thrust_switch),
% along v/|v| (prograde, raises perigee). The window is fixed in inertial space.
% No integration here. Saved to paper2/results/arcs_thrust.mat unless
% out_file is '' (no save).

if nargin < 1 || isempty(n_per_cell), n_per_cell = 20;   end
if nargin < 2 || isempty(acc_ms2),    acc_ms2 = 1e-4;    end
if nargin < 3 || isempty(half_deg),   half_deg = 30;     end
if nargin < 4 || isempty(seed),       seed = 7;          end
root = paper2_paths();
if nargin < 5 || (isnumeric(out_file) && isempty(out_file))
    out_file = fullfile(root, 'paper2', 'results', 'arcs_thrust.mat');
end
c = earthConstants();
S = load(fullfile(root, 'paper2', 'results', 'arcs.mat'), 'arcs');
src = S.arcs;
regimes = {'LEO', 'MEO', 'GEO', 'HEO', 'hard'};
nrevs = unique([src.nrev]);
rs = RandStream('twister', 'Seed', seed);
pick = zeros(1, 0);
for ri = 1:numel(regimes)
    for ni = 1:numel(nrevs)
        idx = find(strcmp({src.regime}, regimes{ri}) & [src.nrev] == nrevs(ni));
        pick = [pick, idx(sort(randperm(rs, numel(idx), n_per_cell)))]; %#ok<AGROW>
    end
end
arcs = src(pick);
for k = 1:numel(arcs)
    arcs(k).thrust = thrust_window(arcs(k).r0, arcs(k).v0, c.mu, acc_ms2, half_deg);
end
info = struct('n_per_cell', n_per_cell, 'acc_ms2', acc_ms2, 'half_deg', half_deg, 'seed', seed, ...
              'source', 'paper2/results/arcs.mat', 'created', string(datetime('now')));
if ~isempty(out_file)
    save(out_file, 'arcs', 'info');
    fprintf('saved %d thrust arcs -> %s\n', numel(arcs), out_file);
end
end
