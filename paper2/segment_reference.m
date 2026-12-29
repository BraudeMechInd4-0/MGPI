function ref = segment_reference(sol, ts, te, n_pts)
%SEGMENT_REFERENCE  Reference states for one segment, shared by every arm and N.
%
%   ref = segment_reference(sol, ts, te)
%   ref = segment_reference(sol, ts, te, n_pts)
%
% ref.x0   reference state at ts (1x6)
% ref.tq   n_pts equidistant times on [0, te-ts], both ends included (column)
% ref.xref reference states at ts + tq (n_pts x 6)

if nargin < 4 || isempty(n_pts), n_pts = 200; end
ref.tq   = linspace(0, te - ts, n_pts)';
X        = ref_deval(sol, [ts; ts + ref.tq]')';
ref.x0   = X(1, :);
ref.xref = X(2:end, :);
end
