function [pc, pw] = kw_layout(P, L)
%KW_LAYOUT  Pieces of a step from a carried kink-window pattern (kw_build).
%
%   [pc, pw] = kw_layout(P, L)
%
% P   pattern (cuts, win, wincut), times as offsets from the step start (s)
% L   step length (s)
% pc  n x 2 pieces [start end] (offsets), in time order, covering [0, L]
% pw  n x 1 window of each piece (0: not in a window)
tiny = 1e-9 * max(L, 1);
c = P.cuts(:);
for j = 1:size(P.win, 1)
    c = [c; P.win(j, :)'; P.wincut{j}(:) + P.win(j, 1)]; %#ok<AGROW>
end
c = sort(c(c > tiny & c < L - tiny));
if ~isempty(c), c = c([true; diff(c) > tiny]); end
e = [0; c; L];
pc = [e(1:end - 1), e(2:end)];
pw = zeros(size(pc, 1), 1);
mid = mean(pc, 2);
for j = 1:size(P.win, 1)
    pw(mid > P.win(j, 1) & mid < P.win(j, 2)) = j;
end
end
