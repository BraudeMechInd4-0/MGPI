function edges = drag_band_edges()
%DRAG_BAND_EDGES  Altitudes [km] where the piecewise-exponential density table in
% drag_accel switches band: the slope of the density (and of the drag force) jumps
% there. Same table as drag_accel's htable, without 0 and inf. Altitude is
% |r| - Re, as in drag_accel.
edges = [25, 30:10:150, 180, 200:50:500, 600:100:1000];
end
