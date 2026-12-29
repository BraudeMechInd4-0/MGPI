function P = kw_build(in)
%KW_BUILD  Pattern carried to step k + delta (the same section next orbit) by the
% kink-window tracking of AMGPI (plan v3, section 4, AMGPI, "Kink-window tracking",
% decided 2026-12-08, user).
%
%   P = kw_build(in)      P = [] means nothing is carried (the next orbit starts the
%                         step from scratch)
%
% in (all times are offsets from the start of this step, s):
%   leaves   n x 2  accepted pieces of this step, in time order
%   leafP    n x 1  perturbation signal of each piece at acceptance (B_pert > B_grav)
%   kinkI    m x 2  pieces that failed with the perturbation as the cause and no jump
%                   (halved for a kink, or failed at the maximum depth)
%   gravC    g x 1  cuts made for gravity (top N failed, piece halved)
%   kick     true if a kick was found in the step: nothing is carried
%   used     the pattern this step ran with ([] if none)
%   Lnext    length of step k + delta (the last step of an arc can be shorter)
%   maxwin   largest number of windows that are tracked (3); above it the step's
%            whole segmentation is carried as it is ("dense")
%
% Windows: the smallest kink-failed pieces (those holding no smaller one), plus the
% carried windows that still show the perturbation signal; overlapping ones merged.
% Each window keeps the piece cuts inside it.
%   track  (up to maxwin windows): cuts = the gravity cuts outside the windows;
%          the smooth pieces between are re-united. Window position for the next
%          orbit: as observed (orbit 2), or observed + (observed - observed the
%          orbit before) when the previous pattern had the same number of windows
%          (orbit 3 on; windows matched by order).
%   dense  (more than maxwin windows, or a dense pattern was used): all piece cuts,
%          as they are; no windows, no prediction.
% P fields: mode ("track" | "dense"), cuts (fixed cuts), win (q x 2, predicted),
%   wincut (cell, inner cuts relative to the window start), obs (observed window
%   starts this orbit, for the next drift), drift (q x 1, s per orbit; 0 if unknown).
P = [];
if in.kick, return; end
tiny = 1e-9 * max(in.Lnext, 1);
lv = in.leaves;  bnd = unique([lv(:, 1); lv(:, 2)]);
used = in.used;
% observed windows
W = zeros(0, 2);
K = in.kinkI;
for i = 1:size(K, 1)
    inner = K(:, 1) >= K(i, 1) - tiny & K(:, 2) <= K(i, 2) + tiny & (K(:, 2) - K(:, 1)) < (K(i, 2) - K(i, 1)) - tiny;
    if ~any(inner), W(end + 1, :) = K(i, :); end %#ok<AGROW>
end
if ~isempty(used) && used.mode == "track"
    for j = 1:size(used.win, 1)
        m = lv(:, 1) >= used.win(j, 1) - tiny & lv(:, 2) <= used.win(j, 2) + tiny;
        if any(in.leafP(m)), W(end + 1, :) = used.win(j, :); end %#ok<AGROW>
    end
end
W = merge_spans(W, tiny);
nw = size(W, 1);
if (~isempty(used) && used.mode == "dense") || nw > in.maxwin
    c = bnd(bnd > tiny & bnd < in.Lnext - tiny);
    if isempty(c), return; end
    P = struct('mode', "dense", 'cuts', c(:), 'win', zeros(0, 2), 'wincut', {{}}, 'obs', zeros(0, 1), 'drift', zeros(0, 1));
    return
end
% track
g = in.gravC(:);
for j = 1:nw, g = g(~(g > W(j, 1) + tiny & g < W(j, 2) - tiny)); end
obs = W(:, 1);
drift = zeros(nw, 1);
if ~isempty(used) && used.mode == "track" && numel(used.obs) == nw && nw > 0
    drift = obs - used.obs;
end
win = W + drift;
wc = cell(nw, 1);
for j = 1:nw
    b = bnd(bnd > W(j, 1) + tiny & bnd < W(j, 2) - tiny);
    wc{j} = b(:) - W(j, 1);
end
% clip to the next step
keep = true(nw, 1);
for j = 1:nw
    if win(j, 1) >= in.Lnext - tiny || win(j, 2) <= tiny, keep(j) = false; continue; end
    s0 = win(j, 1);
    win(j, 1) = max(win(j, 1), 0);  win(j, 2) = min(win(j, 2), in.Lnext);
    cc = wc{j} + s0;  cc = cc(cc > win(j, 1) + tiny & cc < win(j, 2) - tiny);
    wc{j} = cc - win(j, 1);
end
win = win(keep, :);  wc = wc(keep);  drift = drift(keep);
% predicted windows that overlap: merged (inner cuts kept)
[win, wc, drift] = merge_windows(win, wc, drift, tiny);
g = g(g > tiny & g < in.Lnext - tiny);
if isempty(win) && isempty(g), return; end
P = struct('mode', "track", 'cuts', g, 'win', win, 'wincut', {wc}, 'obs', obs, 'drift', drift);
end

function S = merge_spans(S, tiny)
if isempty(S), return; end
S = sortrows(S);
o = S(1, :);
for i = 2:size(S, 1)
    if S(i, 1) < o(end, 2) - tiny, o(end, 2) = max(o(end, 2), S(i, 2));
    else, o(end + 1, :) = S(i, :); end %#ok<AGROW>
end
S = o;
end

function [win, wc, dr] = merge_windows(win, wc, dr, tiny)
if size(win, 1) < 2, return; end
[~, o] = sort(win(:, 1));  win = win(o, :);  wc = wc(o);  dr = dr(o);
i = 1;
while i < size(win, 1)
    if win(i + 1, 1) < win(i, 2) - tiny
        cc = unique([wc{i} + win(i, 1); wc{i + 1} + win(i + 1, 1); win(i + 1, 1); win(i, 2)]);
        s = win(i, 1);  e = max(win(i, 2), win(i + 1, 2));
        cc = cc(cc > s + tiny & cc < e - tiny);
        win(i, :) = [s e];  wc{i} = cc - s;  dr(i) = (dr(i) + dr(i + 1)) / 2;
        win(i + 1, :) = [];  wc(i + 1) = [];  dr(i + 1) = [];
    else
        i = i + 1;
    end
end
end
