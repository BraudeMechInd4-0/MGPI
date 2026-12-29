function cells = picard_methods(names)
%PICARD_METHODS  The study's cell (arm) definitions, one source for every driver.
%
%   cells = picard_methods(["least-squares MCPI" "MGPI0.5" "interpolating MCPI"])
%
% Each cell: name (the label in tables, figures and logs), nodes, weights, basis
% (setup fields copied into the rows), mopts (odeMPGI options except N/Sec; see
% run_reference_started). Labels per MGPI_mcpi_variants_for_code.md (2026-12-03):
%   "least-squares MCPI"   CGL nodes, N-1 coefficients, discrete Chebyshev weights
%                          (Woollands 2016, APC; the JGCD paper's MCPI); not collocation
%   "interpolating MCPI"   CGL nodes, N coefficients (exact interpolation, Feagin &
%                          Nacozy's last-term halving) = Clenshaw-Curtis collocation;
%                          option `square`
%   "MGPI0.5"              LGL nodes, Legendre weights = Lobatto IIIA collocation
%   "CGL/CC"               CGL nodes, Clenshaw-Curtis (measure-1) weights, least squares
%   "LGL/Cheb"             LGL nodes, interpolatory Chebyshev-measure weights, least squares
% Bai's original MCPI (Bai & Junkins 2011) is neither and is not run (unit-test
% comparator only, test_phase5).
names = string(names);
cells = struct('name', {}, 'nodes', {}, 'weights', {}, 'basis', {}, 'mopts', {});
for nm = names
    switch nm
        case "least-squares MCPI"
            c = struct('name', nm, 'nodes', "CGL", 'weights', "Chebyshev-measure (matched)", 'basis', "Chebyshev", ...
                'mopts', struct('alpha', 0));
        case "interpolating MCPI"
            c = struct('name', nm, 'nodes', "CGL", 'weights', "none (interpolation)", 'basis', "Chebyshev", ...
                'mopts', struct('alpha', 0, 'square', true));
        case "MGPI0.5"
            c = struct('name', nm, 'nodes', "LGL", 'weights', "measure-1 (matched)", 'basis', "Legendre (recurrence)", ...
                'mopts', struct('alpha', 0.5));
        case "CGL/CC"
            c = struct('name', nm, 'nodes', "CGL", 'weights', "measure-1 (Clenshaw-Curtis)", 'basis', "Chebyshev", ...
                'mopts', struct('alpha', 0, 'weights', 'cc'));
        case "LGL/Cheb"
            c = struct('name', nm, 'nodes', "LGL", 'weights', "Chebyshev-measure (interpolatory)", 'basis', "Legendre (recurrence)", ...
                'mopts', struct('alpha', 0.5, 'weights', 'interp', 'beta', 0));
        otherwise
            error('picard_methods: unknown cell "%s"', nm);
    end
    cells(end + 1) = c; %#ok<AGROW>
end
end
