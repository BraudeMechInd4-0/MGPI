function t = pair_tag(cellA, cellB)
%PAIR_TAG  Folder-safe name for a pair of arms, e.g. "least-squares_MCPI_vs_MGPI0.5".
t = string(cellA) + "_vs_" + string(cellB);
t = regexprep(t, '[^A-Za-z0-9_.\-]', '_');
end
