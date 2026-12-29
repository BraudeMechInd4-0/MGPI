function [stop, nerr, nruns, nnc] = chain_error_rate(out)
%CHAIN_ERROR_RATE  The chain's only stop rule (user, 2026-12-18): stop = more than 10% of
% the runs in folder out (absolute) ended in a caught error (finals.err not empty; skipped
% runs not counted). nnc: runs that ended on a non-converged solve (not errors).
fl = dir(fullfile(out, '*_*.mat'));  fl = fl(~strcmp({fl.name}, 'sweep_arcs.mat'));
nerr = 0;  nruns = 0;  nnc = 0;
for k = 1:numel(fl)
    L = load(fullfile(fl(k).folder, fl(k).name), 'finals');
    if ~isfield(L, 'finals'), continue; end
    F = L.finals(~L.finals.skipped, :);
    nruns = nruns + height(F);
    nerr = nerr + sum(strlength(string(F.err)) > 0);
    if ismember('stop', F.Properties.VariableNames)
        nnc = nnc + sum(string(F.stop) == "nonconverged" & strlength(string(F.err)) == 0);
    end
end
stop = nruns > 0 && nerr > 0.1 * nruns;
end
