function [status, ratio] = c3a_trend(e)
%C3A_TREND  Check C3a of analyze_local (decided 2026-12-17, user): does the error grow
% along the arc? Judged as a trend, because the error at an orbit end is a signed sum of
% local errors and can drop from one orbit end to the next through cancellation.
%
%   [status, ratio] = c3a_trend(e)
%   e       errors at the whole-orbit ends, in time order
%   status  "not decided" (fewer than 8 values), "fail" (the median over the last
%           quarter is below the median over the first quarter) or "pass"
%   ratio   median(last quarter) / median(first quarter); NaN when not decided
% A quarter is floor(n / 4) values (at least 2, since n >= 8).
e = e(:);
n = numel(e);
ratio = NaN;
if n < 8, status = "not decided"; return; end
q = floor(n / 4);
m1 = median(e(1:q));  m2 = median(e(end - q + 1:end));
ratio = m2 / m1;
if m2 < m1, status = "fail"; else, status = "pass"; end
end
