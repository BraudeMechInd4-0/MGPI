function [sol, f, info] = reference_study(arc, c, tol, solver, max_step, edges)
%REFERENCE_STUDY  The reference every runner uses: v2 (Encke, terminal band edges,
% reference_arc_encke) by default since 2026-12-09; the v1 reference (reference_arc,
% full state, band edges stepped through) with the environment variable
% MGPI_REFERENCE=v1, to reproduce results made before then.
%
%   [sol, f, info] = reference_study(arc, c, tol, solver, max_step, edges)  (as reference_arc;
%                    under v2, empty edges means drag_band_edges(): v2 always stops there)
%   reference_study()  -> returns the name of the reference in use ("v2" or "v1")
if nargin == 0, sol = reference_kind(); return; end
if nargin < 2, c = []; end
if nargin < 3, tol = []; end
if nargin < 4, solver = []; end
if nargin < 5, max_step = []; end
if nargin < 6, edges = []; end
if reference_kind() == "v1"
    [sol, f, info] = reference_arc(arc, c, tol, solver, max_step, edges);
else
    % v2 always ends a piece at the drag band edges: they are part of the reference,
    % not an option (Test 0 passed [] unless opts.edge_events; found 2026-12-09)
    if isempty(edges), edges = drag_band_edges(); end
    [sol, f, info] = reference_arc_encke(arc, c, tol, solver, max_step, edges);
end
end

function k = reference_kind()
k = string(getenv('MGPI_REFERENCE'));
if k == "", k = "v2"; end
if ~ismember(k, ["v1" "v2"]), error('reference_study: MGPI_REFERENCE must be v1 or v2, not %s', k); end
end
