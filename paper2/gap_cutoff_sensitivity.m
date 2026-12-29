function T = gap_cutoff_sensitivity(src, tag, arcs_txt, fig_cell)
%GAP_CUTOFF_SENSITIVITY  Is the gap test's cut-off (gap_cut = 1, march_arc.m line 90) a
% tuned value? Detection rates against the cut-off, read-only on the saved per-segment
% gap statistic (open item O6, 2026-12-14). No marching is rerun.
%
%   T = gap_cutoff_sensitivity()      src 'eps_check_refv2' (344 thrust arcs, refv2)
%
% Data: <src>/arc_*.mat, table S: cell, N, label (smooth / kink / kick / both), conv,
% gap_max (the largest gap statistic s over the segment's node gaps, gap_test).
% Population: all converged segments of each label. In AMGPI the gap test runs only on
% a step that failed the end-point bound with a_pert as the cause, at N >= 12
% (march_arc interval_tf / find_jumps); that subset depends on the tolerance and is not
% in S. For kicks (non-decaying tail, always fail the bound) it is close to all kick
% segments; for smooth segments the rate here is an upper bound on what the method sees.
% A segment is called a jump at cut-off c when gap_max > c (find_jumps: any gap with
% s > c, local maxima only, so "at least one jump" <=> gap_max > c).
% Per cell x N x c, c in [0.5 0.6 0.75 1 1.25 1.5 2 3 5 7.5 10]: n per label, kick_detect,
% kink_as_jump, smooth_as_jump, both_detect, and segments with gap_max NaN.
% Plateau per cell x N: the cut-offs of the grid with kick_detect >= 0.99 and
% kink_as_jump <= 0.01 (lowest, highest, contiguous or not).
% Writes tables/gap_cutoff_sensitivity_refv2/{gap_cutoff_by_N.csv, gap_cutoff_plateau.csv,
% gap_cutoff_summary.md} and figures/gap_cutoff_sensitivity_refv2/gap_cutoff_vs_c.png;
% refuses to overwrite either folder.
% tag, arcs_txt (optional, 2026-12-22): output folders gap_cutoff_sensitivity_<tag>
% (default 'refv2') and the figure-title text (default 'refv2, 344 thrust arcs').
%   gap_cutoff_sensitivity('eps_check_refv2_500', 'refv2_500', 'refv2, 500 thrust arcs')
% fig_cell (optional, 2026-12-23): the method in the figure (default "MGPI0.5"), e.g.
% "interpolating MCPI" for its own run (eps_check_refv2_500_imcpi).

if nargin < 1 || isempty(src), src = 'eps_check_refv2'; end
if nargin < 2 || isempty(tag), tag = 'refv2'; end
if nargin < 3 || isempty(arcs_txt), arcs_txt = 'refv2, 344 thrust arcs'; end
if nargin < 4 || isempty(fig_cell), fig_cell = "MGPI0.5"; end
cs = [0.5 0.6 0.75 1 1.25 1.5 2 3 5 7.5 10];
base = fullfile(paper2_paths(), 'paper2', 'results');
td = fullfile(base, 'tables', ['gap_cutoff_sensitivity_' tag]);
fd = fullfile(base, 'figures', ['gap_cutoff_sensitivity_' tag]);
if isfolder(td) || isfolder(fd), error('gap_cutoff_sensitivity:exists', 'refusing to overwrite %s or %s', td, fd); end
fl = dir(fullfile(base, src, 'arc_*.mat'));
nm = fullfile({fl.folder}, {fl.name});
parts = cell(numel(nm), 1);
parfor k = 1:numel(nm)
    L = load(nm{k}, 'S');
    S = L.S(:, {'cell', 'N', 'label', 'conv', 'gap_max'});
    S.cell = string(S.cell);  S.label = string(S.label);
    parts{k} = S;
end
S = vertcat(parts{:});
fprintf('%s: %d arc files, %d segment rows, %d converged\n', src, numel(nm), height(S), nnz(S.conv));
S = S(S.conv == 1, :);

cells = unique(S.cell)';  Ns = unique(S.N)';
rows = {};
for c = cells
    for N = Ns
        m = S.cell == c & S.N == N;
        g = S.gap_max(m);  lab = S.label(m);
        for cc = cs
            r = table(c, N, cc, 'VariableNames', {'cell', 'N', 'c'});
            for L = ["kick" "kink" "smooth" "both"]
                x = g(lab == L);
                r.(sprintf('n_%s', L)) = numel(x);
                r.(sprintf('nan_%s', L)) = nnz(isnan(x));
                r.(sprintf('above_%s', L)) = mean(x > cc);       % NaN counts as not above
            end
            rows{end + 1} = r; %#ok<AGROW>
        end
    end
end
T = vertcat(rows{:});
T = renamevars(T, {'above_kick', 'above_kink', 'above_smooth', 'above_both'}, ...
    {'kick_detect', 'kink_as_jump', 'smooth_as_jump', 'both_detect'});

P = table();
for c = cells
    for N = Ns
        q = T(T.cell == c & T.N == N, :);
        ok = q.kick_detect >= 0.99 & q.kink_as_jump <= 0.01;
        lo = NaN;  hi = NaN;  contig = false;
        if any(ok)
            i = find(ok);  lo = q.c(i(1));  hi = q.c(i(end));  contig = all(diff(i) == 1);
        end
        P = [P; table(c, N, nnz(ok), lo, hi, contig, ...
            q.kick_detect(q.c == 1), q.kink_as_jump(q.c == 1), q.smooth_as_jump(q.c == 1), ...
            'VariableNames', {'cell', 'N', 'n_cutoffs_ok', 'c_lowest_ok', 'c_highest_ok', 'contiguous', ...
            'kick_detect_at_1', 'kink_as_jump_at_1', 'smooth_as_jump_at_1'})]; %#ok<AGROW>
    end
end

mkdir(td);  mkdir(fd);
writetable(T, fullfile(td, 'gap_cutoff_by_N.csv'));
writetable(P, fullfile(td, 'gap_cutoff_plateau.csv'));

% short summary md
fid = fopen(fullfile(td, 'gap_cutoff_summary.md'), 'w');
fprintf(fid, '# Gap cut-off sensitivity (%s, %s)\n\n', src, char(datetime('now', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'Population: all converged segments per label (see the script header). Jump called when gap_max > c.\n');
fprintf(fid, 'Plateau: cut-offs of the grid [%s] with kick_detect >= 99%% and kink_as_jump <= 1%%.\n\n', num2str(cs));
fprintf(fid, '| cell | N | cut-offs ok | lowest | highest | contiguous | at c = 1: kicks caught | kinks called jumps | smooth called jumps |\n');
fprintf(fid, '|---|---|---|---|---|---|---|---|---|\n');
for i = 1:height(P)
    fprintf(fid, '| %s | %d | %d | %g | %g | %d | %.2f%% | %.2f%% | %.2f%% |\n', P.cell(i), P.N(i), P.n_cutoffs_ok(i), ...
        P.c_lowest_ok(i), P.c_highest_ok(i), P.contiguous(i), 100 * P.kick_detect_at_1(i), ...
        100 * P.kink_as_jump_at_1(i), 100 * P.smooth_as_jump_at_1(i));
end
fclose(fid);

% figure: fig_cell (default MGPI), kick_detect and kink_as_jump against c, one line per N
f = figure('Visible', 'off', 'Position', [100 100 900 360], 'Color', 'w');
q = T(T.cell == string(fig_cell), :);
col = interp1([0 1], [0.62 0.78 0.95; 0.03 0.19 0.45], linspace(0, 1, numel(Ns)));   % light -> dark blue with N
yl = {'kicks called jumps (%)', 'kinks called jumps (%)'};  v = {'kick_detect', 'kink_as_jump'};
for k = 1:2
    ax = subplot(1, 2, k);  hold(ax, 'on');
    for i = 1:numel(Ns)
        m = q.N == Ns(i);
        plot(ax, q.c(m), 100 * q.(v{k})(m), '-o', 'Color', col(i, :), 'LineWidth', 1.5, ...
            'MarkerFaceColor', col(i, :), 'MarkerSize', 4, 'DisplayName', sprintf('N = %d', Ns(i)));
    end
    set(ax, 'XScale', 'log', 'XTick', [0.5 1 2 5 10]);  xlim(ax, [0.45 11]);  ylim(ax, [0 101]);
    xline(ax, 1, '--', 'c = 1 (used)', 'Color', [0.3 0.3 0.3], 'LabelVerticalAlignment', 'middle', 'HandleVisibility', 'off');
    xline(ax, 0.5, ':', 'kink bound 1/2', 'Color', [0.3 0.3 0.3], 'LabelVerticalAlignment', 'middle', 'HandleVisibility', 'off');
    xlabel(ax, 'cut-off c (log scale)');  ylabel(ax, yl{k});  grid(ax, 'on');  box(ax, 'off');
    if k == 2, legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 8); end
end
sgtitle(f, sprintf('Gap test cut-off sensitivity, %s, all converged segments (%s)', fig_name(fig_cell), arcs_txt));
exportgraphics(f, fullfile(fd, 'gap_cutoff_vs_c.png'), 'Resolution', 200);  close(f);

fprintf('\nPlateau per cell and N:\n');  disp(P);
fprintf('written to %s and %s\n', td, fd);
end

function s = fig_name(c)
% figure title: MGPI0.5 kept as "MGPI", as before (2026-12-23)
s = char(c);  if strcmp(s, 'MGPI0.5'), s = 'MGPI'; end
end
