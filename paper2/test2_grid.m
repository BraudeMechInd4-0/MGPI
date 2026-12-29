function grid = test2_grid(mode)
%TEST2_GRID  Parameter grid of the Test 2 synthetic problems (plan v3, section 4;
% values decided with the user 2026-12-01).
%
%   grid = test2_grid('full')    the decided grid
%   grid = test2_grid('smoke')   a few cases and node counts, for the smoke run
%
% full: node counts 6:32 (even and odd); a in {1, 3, 10, 30, 100};
% t0 in {0, 0.5, 0.9, 1}; peaked linear k0 in {1, 3, 10}; oscillator w0 in {1, 2, 5},
% b in {1, 4}; node continuum alpha_n in {-0.25, 0, 0.25, 0.5, 0.75, 1}.
% (k0 = 3 and w0 = 2 added 2026-12-01; 'extra' is just those, run separately.)
if nargin < 1, mode = 'full'; end
switch mode
    case 'full'
        A = [1 3 10 30 100];  T0 = [0 0.5 0.9 1];  K0 = [1 3 10];  W0 = [1 2 5];  B = [1 4];
        grid.Ns = 6:32;
        grid.continuum = [-0.25 0 0.25 0.5 0.75 1];
    case 'extra'
        % added 2026-12-01 (user): weaker coupling, since k0 = 10 and w0 = 5 put many
        % cases outside Picard's convergence range on one segment. Run on its own
        % and appended to the first run's table (Runge cases not repeated).
        A = [1 3 10 30 100];  T0 = [0 0.5 0.9 1];  K0 = 3;  W0 = 2;  B = [1 4];
        grid.Ns = 6:32;
        grid.continuum = [-0.25 0 0.25 0.5 0.75 1];
    case 'smoke'
        A = [3 30];  T0 = [0 0.9];  K0 = 1;  W0 = 1;  B = 4;
        grid.Ns = [8 9 16 17];
        grid.continuum = [-0.25 0.5];
    otherwise
        error('test2_grid: mode ''full'' or ''smoke''');
end
grid.runge = struct('a', {}, 't0', {});
grid.lin   = struct('a', {}, 't0', {}, 'k0', {});
grid.osc   = struct('a', {}, 't0', {}, 'w0', {}, 'b', {});
for a = A
    for t0 = T0
        if ~strcmp(mode, 'extra'), grid.runge(end+1) = struct('a', a, 't0', t0); end
        for k0 = K0, grid.lin(end+1) = struct('a', a, 't0', t0, 'k0', k0); end
        for w0 = W0
            for b = B, grid.osc(end+1) = struct('a', a, 't0', t0, 'w0', w0, 'b', b); end
        end
    end
end
end
