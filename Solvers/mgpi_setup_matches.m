function tf = mgpi_setup_matches(options, Nnodes, setup_opts)
%MGPI_SETUP_MATCHES  True if options.mgpi was built by mgpi_setup for these settings.
%
%   tf = mgpi_setup_matches(options, Nnodes, setup_opts)
%
% setup_opts carries alpha_nodes, alpha_basis and M as resolved by the integrator.
% A precomputed struct from an older mgpi_setup (no alpha_nodes/alpha_basis/Mnodes
% fields) only matches the default case: equal alphas and M = Nnodes.
%
% See also: mgpi_setup, odeMPGI, odeMPGIrev

tf = false;
if ~isfield(options, 'mgpi') || ~isstruct(options.mgpi)
    return
end
s = options.mgpi;
if s.Nnodes ~= Nnodes
    return
end
% A setup built before 2026-12-01 holds the old power-sum basis (cell arrays):
% never reuse it; the integrator rebuilds the setup with the recurrence.
if isfield(s, 'coeffs') && ~isempty(s.coeffs) && ~isstruct(s.coeffs)
    return
end
if isfield(s, 'alpha_nodes')
    tf = s.alpha_nodes == setup_opts.alpha_nodes && ...
         s.alpha_basis == setup_opts.alpha_basis && ...
         s.Mnodes      == setup_opts.M;
    % weight rule (absent field = the default 'matched')
    wr = 'matched';  wb = NaN;
    if isfield(setup_opts, 'weights') && ~isempty(setup_opts.weights), wr = lower(char(setup_opts.weights)); end
    if strcmp(wr, 'cc'), wr = 'interp'; wb = 0.5; end
    if isfield(setup_opts, 'beta') && ~isempty(setup_opts.beta) && strcmp(wr, 'interp'), wb = setup_opts.beta; end
    sr = 'matched';  sb = NaN;
    if isfield(s, 'weights'), sr = s.weights; sb = s.beta; end
    tf = tf && strcmp(sr, wr) && isequaln(sb, wb);
    % top-coefficient scale (absent field = 1)
    ts = 1;  if isfield(setup_opts, 'top_scale') && ~isempty(setup_opts.top_scale), ts = setup_opts.top_scale; end
    ss = 1;  if isfield(s, 'top_scale'), ss = s.top_scale; end
    tf = tf && ss == ts;
else
    tf = s.alpha == setup_opts.alpha_nodes && ...
         s.alpha == setup_opts.alpha_basis && ...
         Nnodes  == setup_opts.M;
end
end
