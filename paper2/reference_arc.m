function [sol, f, info] = reference_arc(arc, c, tol, solver, max_step, edges)
%REFERENCE_ARC  The study's reference trajectory for one arc (piecewise).
%
%   [sol, f, info] = reference_arc(arc)
%   [sol, f, info] = reference_arc(arc, c, tol, solver, max_step)
%   [sol, f, info] = reference_arc(arc, c, tol, solver, max_step, edges)
%
% Evaluate with ref_deval(sol, t) (a drop-in for deval).
%
% Defaults: ode89, RelTol = AbsTol = 1e-13, MaxStep = arc.T_orb/4608 (tightened
% from T/2304 on 2026-11-30: through a 600 km perigee one orbit at T/2304 vs
% T/4608 differs by 4.6e-8 km, T/4608 vs T/9216 by 1.6e-8 km).
%
% Piecewise in shifted time (changed 2026-11-30). Integrating the whole arc in
% absolute time t loses accuracy as t grows: the per-segment error stepped up at
% t = 2^19 s (3.4e-8 km) and 2^21 s (3.8e-7 km) on a GEO nrev-25 arc, while the
% same segments integrated in shifted time agreed to ~2e-9 km at any step cap
% (MGPI_mechanism_handoff.md, 6.4). So the arc is split into pieces of at most
% one orbit; each piece is integrated over [0, t1 - t0] with f(t' + t0, x),
% starting from the previous piece's end state.
%
% Thrust arcs (arc.thrust present, see thrust_arcs): the thrust switches on/off
% where the switch function g = thrust_switch(x) crosses zero. A Runge-Kutta
% step containing that jump loses its order, so pieces also end at every switch:
% each piece is integrated with the thrust held fixed (s = 0 or 1) and g as a
% terminal ode event; at the event s flips and a new piece starts. The force
% model itself is unchanged; only the reference integration is split.
%
% Drag band-edge crossings (edges given, e.g. drag_band_edges()): one ode event
% per edge altitude (|r| - Re - h_b, both directions, NON-terminal). Non-terminal
% events only locate and record the crossings; the step sequence is unchanged, so
% the reference is the same as without them. Recorded in sol.edge_events: table
% with t (absolute), edge (km), adrag (|a_drag| at the crossing, km/s^2).
%
% f is the force model the integrators under test see (force_model, or
% force_model_thrust with s decided from the position at every call).
% sol: struct with t0, t1 (piece start/end, absolute), s (thrust state per
% piece, NaN without thrust), pieces (ode solution structures, local time).

if nargin < 2 || isempty(c),        c = earthConstants();        end
if nargin < 3 || isempty(tol),      tol = 1e-13;                 end
if nargin < 4 || isempty(solver),   solver = 'ode89';            end
if nargin < 5 || isempty(max_step), max_step = arc.T_orb / 4608; end
if nargin < 6, edges = []; end
edges = edges(:);
ne = numel(edges);
has_thrust = isfield(arc, 'thrust') && ~isempty(arc.thrust);
% One-off burns (Test 6, 2026-12-06; arc.burns = [t_on t_off] rows, arc.burn_acc):
% switch times are known, so pieces also end at every burn start and end, each
% piece integrated with the burn held on or off (no events needed). Arcs without
% burns take exactly the paths below as before.
has_burns = isfield(arc, 'burns') && ~isempty(arc.burns);
if has_thrust
    f = force_model_thrust(arc, c);
elseif has_burns
    f = force_model_burn(arc, c);
else
    f = force_model(arc, c);
end

T = arc.T_orb;  tm = arc.tm;
x = [arc.r0(:); arc.v0(:)];
tcur = 0;
if has_thrust
    s = double(thrust_switch(x, arc.thrust) >= 0);
else
    s = NaN;
end
pieces = {};  t0 = [];  t1 = [];  sp = [];
ev_t = zeros(0, 1);  ev_h = zeros(0, 1);  ev_a = zeros(0, 1);
guard = 0;
while tm - tcur > 1e-9 * T
    guard = guard + 1;
    if guard > 100000, error('reference_arc: too many pieces'); end
    tnext = min((floor(tcur / T + 1e-9) + 1) * T, tm);     % next orbit boundary
    if has_burns                                            % next burn start or end
        bb = sort(arc.burns(:));
        bb = bb(bb > tcur + 1e-9 * T & bb < tnext);
        if ~isempty(bb), tnext = bb(1); end
        tmid = (tcur + tnext) / 2;
        s = double(any(tmid >= arc.burns(:, 1) & tmid < arc.burns(:, 2)));
    end
    o = odeset('RelTol', tol, 'AbsTol', tol, 'MaxStep', max_step);
    if has_thrust
        fk = force_model_thrust(arc, c, s);                 % thrust held at s
        % inside the window (s = 1) the exit is g decreasing through 0;
        % outside (s = 0) the entry is g increasing through 0
        dirn = 1 - 2 * s;
        th = arc.thrust;
        o = odeset(o, 'Events', @(t, y) all_events(y, th, dirn, edges, c.Re));
    else
        fk = f;
        if has_burns, fk = force_model_burn(arc, c, s); end  % burn held at s
        if ne > 0
            o = odeset(o, 'Events', @(t, y) all_events(y, [], [], edges, c.Re));
        end
    end
    tk = tcur;
    fs = @(t, y) fk(t + tk, y);
    sk = feval(solver, fs, [0, tnext - tcur], x, o);
    len = sk.x(end);
    pieces{end+1} = sk;  t0(end+1) = tcur;  t1(end+1) = tcur + len;  sp(end+1) = s; %#ok<AGROW>
    x = sk.y(:, end);
    ie = [];
    if isfield(sk, 'ie'), ie = sk.ie(:); end
    off = double(has_thrust);                               % event 1 is the thrust switch
    k = find(ie > off);                                     % band-edge crossings
    for j = k'
        ev_t(end+1, 1) = tcur + sk.xe(j);                   %#ok<AGROW>
        ev_h(end+1, 1) = edges(ie(j) - off);                %#ok<AGROW>
        ev_a(end+1, 1) = norm(drag_accel(sk.ye(:, j)', c.Cd, arc.A, arc.m, c.Re)); %#ok<AGROW>
    end
    if has_thrust
        if any(ie == 1)
            s = 1 - s;                                      % switch at the event (g = 0 there)
        else
            s = double(thrust_switch(x, arc.thrust) >= 0);  % orbit boundary: re-read from position
        end
    end
    tcur = tcur + len;
end
sol = struct('t0', t0(:), 't1', t1(:), 's', sp(:), 'tm', tm);
sol.pieces = pieces;
if ne > 0
    sol.edge_events = table(ev_t, ev_h, ev_a, 'VariableNames', {'t', 'edge', 'adrag'});
end
how = 'per orbit';
if has_thrust, how = 'per orbit and thrust switch'; end
if has_burns, how = 'per orbit and burn start/end'; end
if ne > 0, how = [how ', band-edge events recorded']; end
info = sprintf('%s tol %.0e MaxStep T/%g, piecewise shifted time (%s)', ...
               solver, tol, round(T / max_step), how);
end

function [value, isterminal, direction] = all_events(y, th, dirn, edges, Re)
% ode events: [thrust switch (terminal), if th given; band edges (non-terminal)].
% The thrust switch function stops the piece where it crosses zero; each
% band-edge event only records where |r| - Re crosses that edge altitude.
h = norm(y(1:3)) - Re;
value = h - edges;
isterminal = zeros(numel(edges), 1);
direction = zeros(numel(edges), 1);
if ~isempty(th)
    value = [thrust_switch(y, th); value];
    isterminal = [1; isterminal];
    direction = [dirn; direction];
end
end
