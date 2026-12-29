function [sol, f, info] = reference_arc_encke(arc, c, tol, solver, max_step, edges, f_override)
%REFERENCE_ARC_ENCKE  The study reference, v2 (2026-12-09): Encke formulation with
% terminal drag band edges. Same interface and output use as reference_arc
% (evaluate with ref_deval).
%
%   [sol, f, info] = reference_arc_encke(arc)
%   [sol, f, info] = reference_arc_encke(arc, c, tol, solver, max_step, edges)
%   [...] = reference_arc_encke(..., f_override)   force f(t, x) to use instead of the
%                                                 arc's (validation only, e.g. Kepler only)
%
% Why (MGPI_reference_encke_plan.md): integrating the full state over ~10^5 steps
% accumulates double-precision rounding (about 1e-7 km LEO, 1e-6 km GEO at nrev 25),
% and stepping through the band edges costs order at every crossing.
%
% Per piece k, from the state x0k at t0k: the osculating Kepler orbit
% rho(tau) = kepler_prop(x0k, mu, tau) is a formula; ode integrates only the deviation
% delta = x - rho from delta(0) = 0:
%   delta'' = (mu/|rho|^3) (F r - delta) + a_d(t, r, v),   r = rho + delta,
%   F = 1 - (1+q)^(3/2) = -q (3 + 3q + q^2) / (1 + (1+q)^(3/2)),  q = delta.(delta - 2 r)/(r.r)
% (Battin's form: no difference of two nearly equal two-body terms). a_d is the
% force model minus the two-body term, a_d = f(t, x)(4:6) + mu r/|r|^3, so the force
% model (thrust, burns) is used exactly as reference_arc uses it.
%
% Pieces end (and the Kepler orbit is restarted from the true state) at every orbit
% boundary, burn start and end, thrust switch (terminal event) and, new, every drag
% band-edge crossing (terminal event). After edge e is crossed in direction d its
% event direction is -d, so it cannot fire again at the start of the next piece.
%
% Defaults as reference_arc: ode89, RelTol = AbsTol = 1e-13 (now on delta),
% MaxStep T/4608.
%
% sol: as reference_arc, plus kind = "encke", mu, x0 (6 x pieces, the Kepler start of
% each piece; pieces{k} integrates delta in local time).

if nargin < 2 || isempty(c),        c = earthConstants();        end
if nargin < 3 || isempty(tol),      tol = 1e-13;                 end
if nargin < 4 || isempty(solver),   solver = 'ode89';            end
if nargin < 5 || isempty(max_step), max_step = arc.T_orb / 4608; end
if nargin < 6, edges = []; end
if nargin < 7, f_override = []; end
edges = edges(:);
ne = numel(edges);
mu = c.mu;
has_thrust = isfield(arc, 'thrust') && ~isempty(arc.thrust);
has_burns = isfield(arc, 'burns') && ~isempty(arc.burns);
if has_thrust
    f = force_model_thrust(arc, c);
elseif has_burns
    f = force_model_burn(arc, c);
else
    f = force_model(arc, c);
end
if ~isempty(f_override), f = f_override; has_thrust = false; has_burns = false; end

T = arc.T_orb;  tm = arc.tm;
x = [arc.r0(:); arc.v0(:)];
tcur = 0;
% arc.t_start (optional): start at this absolute time from [r0; v0]
% (the force model and burn times stay in absolute time); sol then covers [t_start, tm]
if isfield(arc, 't_start') && ~isempty(arc.t_start), tcur = arc.t_start; end
if has_thrust
    s = double(thrust_switch(x, arc.thrust) >= 0);
else
    s = NaN;
end
pieces = {};  t0 = [];  t1 = [];  sp = [];  X0 = zeros(6, 0);
ev_t = zeros(0, 1);  ev_h = zeros(0, 1);  ev_a = zeros(0, 1);
edir = zeros(ne, 1);                                        % event direction per edge (0 = any)
guard = 0;
while tm - tcur > 1e-9 * T
    guard = guard + 1;
    if guard > 1000000, error('reference_arc_encke: too many pieces'); end
    tnext = min((floor(tcur / T + 1e-9) + 1) * T, tm);     % next orbit boundary
    if has_burns                                            % next burn start or end
        bb = sort(arc.burns(:));
        bb = bb(bb > tcur + 1e-9 * T & bb < tnext);
        if ~isempty(bb), tnext = bb(1); end
        tmid = (tcur + tnext) / 2;
        s = double(any(tmid >= arc.burns(:, 1) & tmid < arc.burns(:, 2)));
    end
    if has_thrust
        fk = force_model_thrust(arc, c, s);                 % thrust held at s
    elseif has_burns
        fk = force_model_burn(arc, c, s);                   % burn held at s
    else
        fk = f;
    end
    x0 = x;  tk = tcur;
    rhs = @(tl, d) encke_rhs(tl, d, fk, tk, x0, mu);
    o = odeset('RelTol', tol, 'AbsTol', tol, 'MaxStep', max_step);
    th = [];  dirn = [];
    if has_thrust
        th = arc.thrust;  dirn = 1 - 2 * s;                 % exit when s = 1, entry when s = 0
    end
    if has_thrust || ne > 0
        o = odeset(o, 'Events', @(tl, d) all_events(tl, d, x0, mu, th, dirn, edges, edir, c.Re));
    end
    sk = feval(solver, rhs, [0, tnext - tcur], zeros(6, 1), o);
    len = sk.x(end);
    pieces{end+1} = sk;  t0(end+1) = tcur;  t1(end+1) = tcur + len;  sp(end+1) = s;  X0(:, end+1) = x0; %#ok<AGROW>
    x = kepler_prop(x0, mu, len) + sk.y(:, end);            % rectify: the true state at the piece end
    ie = [];
    if isfield(sk, 'ie'), ie = sk.ie(:); end
    off = double(has_thrust);                               % event 1 is the thrust switch
    for j = find(ie > off)'                                 % band-edge crossings
        ye = kepler_prop(x0, mu, sk.xe(j)) + sk.ye(:, j);
        e = ie(j) - off;
        ev_t(end+1, 1) = tcur + sk.xe(j);                   %#ok<AGROW>
        ev_h(end+1, 1) = edges(e);                          %#ok<AGROW>
        ev_a(end+1, 1) = norm(drag_accel(ye', c.Cd, arc.A, arc.m, c.Re)); %#ok<AGROW>
        edir(e) = -sign(dot(ye(1:3), ye(4:6)));             % its next crossing goes the other way
    end
    if has_thrust
        if any(ie == 1) && abs(len - sk.xe(find(ie == 1, 1, 'last'))) < 1e-12 * T
            s = 1 - s;                                      % stopped at the switch (g = 0 there)
        else
            s = double(thrust_switch(x, arc.thrust) >= 0);  % orbit boundary or band edge: from position
        end
    end
    tcur = tcur + len;
end
sol = struct('t0', t0(:), 't1', t1(:), 's', sp(:), 'tm', tm);
sol.pieces = pieces;
sol.kind = "encke";  sol.mu = mu;  sol.x0 = X0;
if ne > 0
    sol.edge_events = table(ev_t, ev_h, ev_a, 'VariableNames', {'t', 'edge', 'adrag'});
end
how = 'per orbit';
if has_thrust, how = 'per orbit and thrust switch'; end
if has_burns, how = 'per orbit and burn start/end'; end
if ne > 0, how = [how ' and band edge']; end
info = sprintf('%s tol %.0e MaxStep T/%g, Encke, piecewise shifted time (%s)', ...
               solver, tol, round(T / max_step), how);
end

function dd = encke_rhs(tl, d, fk, tk, x0, mu)
% deviation derivative; tl may be a scalar (ode solvers call column by column)
nt = numel(tl);
dd = zeros(6, nt);
rho = kepler_prop(x0, mu, tl);
for i = 1:nt
    del = d(1:3, i);  rk = rho(1:3, i);
    r = rk + del;  v = rho(4:6, i) + d(4:6, i);
    q = dot(del, del - 2 * r) / dot(r, r);
    s32 = (1 + q)^1.5;
    F = -q * (3 + 3 * q + q^2) / (1 + s32);
    xf = fk(tl(i) + tk, [r; v]);
    ad = xf(4:6) + mu * r / norm(r)^3;                      % force model minus two-body
    dd(:, i) = [d(4:6, i); mu / norm(rk)^3 * (F * r - del) + ad];
end
end

function [value, isterminal, direction] = all_events(tl, d, x0, mu, th, dirn, edges, edir, Re)
% [thrust switch, if th given; band edges], all terminal, on the full state.
y = kepler_prop(x0, mu, tl) + d;
value = norm(y(1:3)) - Re - edges;
isterminal = ones(numel(edges), 1);
direction = edir(:);
if ~isempty(th)
    value = [thrust_switch(y, th); value];
    isterminal = [1; isterminal];
    direction = [dirn; direction];
end
end
