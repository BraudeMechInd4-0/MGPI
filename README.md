# MGPI — Modified Gauss-Picard Integration


> Companion code for two papers:
>
> **Paper 1.** E. Denenberg, **"Modified Gegenbauer–Picard Iteration for Highly Eccentric Orbit Propagation"**  
> *AIAA Journal of Guidance, Control, and Dynamics* (accepted Nov 2026). Code: [`paper1/`](#paper-1-the-benchmark).
>
> **Paper 2.** E. Denenberg, **"[TITLE — to be filled in]"**  
> *[JOURNAL / STATUS — to be filled in]*. Code: [`paper2/`](#paper-2).
>
> The integrators and the force model both papers use are in [`Solvers/`](#solvers).


---

## Overview

MGPI generalises the Modified Picard-Chebyshev Integration (MCPI) method to arbitrary Gegenbauer polynomial bases via a single blending parameter **α**.

- **α = 0** recovers standard MCPI with Chebyshev-Gauss-Lobatto (CGL) collocation nodes  
- **α > 0** shifts nodes toward the interior of each segment (Gegenbauer-Gauss-Lobatto, GGL), improving convergence for highly eccentric orbits

**Paper 1** benchmarks MGPI against MCPI on 30 orbital scenarios: 4 circular anchors (LEO×2, MEO, GEO), a 10-orbit eccentricity sweep, an 8-orbit perigee sweep and an 8-orbit inclination sweep. The force model is J2–J6 + drag + SRP + lunar third body. Each orbit is propagated for 30 days (alpha and sensitivity sweeps) or 7 days (full timing sweep), against an ode78 reference at RelTol = AbsTol = 1×10⁻¹³.

**Paper 2** studies when and why MGPI with α = 0.5 (Legendre) beats MCPI (least-squares and interpolating Chebyshev) on real orbit arcs. It also presents the propagator built on it, **AMGPI**, a discontinuity-aware MGPI. The study uses the same force model on thousands of natural, continuous-thrust and burn arcs in LEO, MEO, GEO, HEO and hard (low-perigee, highly eccentric) regimes.

---

## Repository structure

```
MGPI/
├── README.md
├── LICENSE
├── setup_matlab_paths.m     puts the dependencies and Solvers/ on the path
├── Solvers/                 everything needed to use the integrators
├── paper1/                  Paper 1: benchmark pipeline, figures and tables
└── paper2/                  Paper 2: pipeline, all tests, CSVs, tables and figures
```

---

## Requirements

- **MATLAB.** Paper 1 needs R2020b or later. Paper 2 was developed and run on R2025a.
- **Paper 2** also needs the **Parallel Computing Toolbox** (`parfor`, 4 workers) and the **Statistics and Machine Learning Toolbox**.
- **Python 3.9 or later** (standard library only), only for Paper 1's LaTeX figure post-processing (`gen_figures_tex.py`, `make_subplot_tikz.py`).

## Dependencies

Download each library and edit the path variables in `setup_matlab_paths.m` to point to your copies.

| Library | Where to get it | What it is used for |
|---------|----------------|---------------------|
| **Vallado's Astrodynamics Library** | Clone `https://github.com/CelesTrak/fundamentals-of-astrodynamics` and sparse-checkout `software/matlab/` | `getgravc` (WGS-84 constants), `ode78` (reference integrator) |
| **OPQ** (Gautschi) | Download from `https://purr.purdue.edu/publications/1582/1` | Orthogonal polynomial recurrence + Gauss-Lobatto quadrature nodes for GGL collocation |
| **matlab2tikz** | Clone `https://github.com/matlab2tikz/matlab2tikz` | Export MATLAB figures to PGFPlots/TikZ |
| **table2latex** | Search MATLAB File Exchange for *"table2latex"* | Export MATLAB tables to LaTeX `tabular` |
| **maxdistcolor** | Search MATLAB File Exchange for *"maxdistcolor"* (S. Cobeldick) | Perceptually maximally distinct color palette for α-sweep figures |


Sparse checkout of Vallado's library:

```bash
git clone --no-checkout https://github.com/CelesTrak/fundamentals-of-astrodynamics.git
cd fundamentals-of-astrodynamics
git sparse-checkout init
git sparse-checkout set software/matlab
git checkout
```

## Installation

```bash
git clone https://github.com/BraudeMechInd4-0/MGPI.git
```

Then edit the path variables in `setup_matlab_paths.m` and run it in MATLAB:

```matlab
run setup_matlab_paths
```

---

## Solvers

`Solvers/` holds everything needed to propagate an orbit: the integrators, the force model and their helper functions. Add it to the path (`setup_matlab_paths` does this). Apart from `Solvers/` itself, the integrators need only OPQ.

| File | Role |
|------|------|
| `odeMPGI.m` | MGPI integrator, fixed segments and N (α = 0: MCPI with CGL nodes) |
| `odeMPCI.m` | MCPI integrator |
| `amgpi.m` | AMGPI, the discontinuity-aware MGPI propagator of Paper 2 (see [below](#amgpi-api)) |
| `mgpi_setup.m`, `mgpi_setup_matches.m`, `gegenbauer_precompute.m`, `gegenbauer_eval.m` | Nodes, weights and basis of odeMPGI |
| `march_arc.m`, `amgpi_local.m`, `amgpi_method.m`, `amgpi_configs.m`, `amgpi_step_tol.m`, `picard_methods.m`, `segments.m`, `coeff_tail.m`, `gap_test.m`, `kink_cut_point.m`, `kw_build.m`, `kw_layout.m` | The AMGPI machinery: the arc marcher (error test, N rule, jump and kink detection, cuts) and its configuration |
| `orbit_eq_J6_drag_SRP_moon.m` | Force model: J2–J6, drag, SRP, lunar third body |
| `orbit_eq.m`, `orbit_eq_J6_drag.m` | Two-body and J2–J6 + drag force models |
| `earthConstants.m` | The force model's constants |
| `drag_accel.m`, `moon_v.m`, `sun_v.m`, `kep_elements.m`, `posnvelos.m` | Force-model and orbital-element helpers |

> **Solver files updated for Paper 2.** `odeMPGI.m`, `gegenbauer_eval.m`, `gegenbauer_precompute.m`, `orbit_eq_J6_drag_SRP_moon.m`, `moon_v.m` and `sun_v.m` are the versions used for Paper 2. Their signatures are unchanged. Paper 1's results were produced with the earlier versions, which are in the git history.

### `odeMPGI` API

```matlab
[tout, xout, err, model] = odeMPGI(ODEFUN, TSPAN, X0)
[tout, xout, err, model] = odeMPGI(ODEFUN, TSPAN, X0, options)
```

| Parameter | Description | Default |
|-----------|-------------|---------|
| `ODEFUN` | Function handle `f(t,x)` for `dx/dt = f` | — |
| `TSPAN` | `[t0, tf]` or a vector of output times | — |
| `X0` | Initial state vector | — |
| `options.alpha` | Gegenbauer parameter (0 = MCPI/Chebyshev) | `0.5` |
| `options.N` | Nodes per segment | `numel(TSPAN)` if TSPAN has more than 2 elements, else `32` |
| `options.Sec` | Segment duration (s) | the whole span |
| `options.AbsTol` | Picard convergence absolute tolerance | `1e-12` |
| `options.RelTol` | Picard convergence relative tolerance | `1e-9` |
| `options.maxIter` | Picard iteration limit per segment | `2000` |
| `options.StopTest` | Picard stop test: `"mixed"` stops when every change is within `AbsTol + RelTol·abs(x)`; `"strict"` (Paper 1) stops only when every change is within `AbsTol` **and** every relative change within `RelTol` (see [Paper 1's stop test](#paper-1s-picard-stop-test)) | `"mixed"` |

| Output | Description |
|--------|-------------|
| `tout` | Output times (s) |
| `xout` | States, one row per `tout` |
| `err` | `0` = converged, `-1` = failed |
| `model` | Segment start times (`model.ts`) and polynomial coefficients (`model.b`) |

Example — LEO, 4 segments per orbit:

```matlab
run setup_matlab_paths
mu = 398600.4418;                       % km^3/s^2
r0 = [6778; 0; 0];                      % km, 400 km altitude
v0 = [0; sqrt(mu/norm(r0)); 0];         % km/s, circular
T  = 2*pi*sqrt(norm(r0)^3/mu);          % orbital period (s)
opts = struct('alpha', 0.5, 'N', 16, 'Sec', T/4);
[t, x] = odeMPGI(@(t, x) orbit_eq(t, x, mu), [0, 10.3*T], [r0; v0]', opts);   % X0 as a row
plot(x(:,1), x(:,2)); axis equal
```

> **Known issue.** `odeMPGI` does not return when the last time in `TSPAN` is an exact multiple of `Sec` (for example `linspace(0, T, 41)` with `Sec = T/8`). Until it is fixed, use an end time that is not a multiple of `Sec`.

### AMGPI API

```matlab
[t, X]       = amgpi(f, tspan, x0)
[t, X, info] = amgpi(f, tspan, x0, opts)
```

AMGPI marches a fixed grid of δ steps per orbit. Each step is solved by Picard iteration with an error test per step, and the propagator chooses N automatically. It detects force discontinuities (thrust switches, burns, drag band edges) and cuts the step at them.

| Input | Description | Default |
|-------|-------------|---------|
| `f` | Force `f(t, X)`: `t` a column of node times (s), `X` one state per row (km, km/s). It returns the state derivative (one row per node) and, as a second output, the non-gravitational acceleration (one row per node, 3 columns; `zeros(n, 3)` if none). `orbit_eq_J6_drag_SRP_moon` has this form. | — |
| `tspan` | `[t0 tf]` (s) | — |
| `x0` | Initial state `[r v]`, 1×6 | — |
| `opts.RelTol` | Relative tolerance per step | `1e-10` |
| `opts.AbsTol_r`, `opts.AbsTol_v` | Absolute tolerances per step (km, km/s) | `1e-12`, `1e-15` |
| `opts.delta` | Grid steps per orbit | `16` |
| `opts.T_orb` | Orbital period for the grid (s) | two-body period of `x0` |
| `opts.method` | `"MGPI0.5"`, `"least-squares MCPI"` or `"interpolating MCPI"` | `"MGPI0.5"` |
| `opts.Nmin` | Smallest N of the N rule | `12` |

Outputs: `t` and `X` hold the start and the end of every accepted piece. `info` holds the force evaluations, completion status, end state, per-step and per-piece tables, and the configuration. See `help amgpi`.

```matlab
c = earthConstants();  A = 2.4e-6;  m = 334;          % area (km^2), mass (kg)
f = @(t, X) orbit_eq_J6_drag_SRP_moon(t, X, c.mu, c.Cd, A, m, c.Re, c.J, ...
                                      c.jdepoch, c.rhoSRP, c.Cr, A, c.muM);
x0 = [-36874 -14076 14248 -1.2185 0.3441 -2.8154];    % km, km/s
[t, X, info] = amgpi(f, [0 86400], x0, struct('RelTol', 1e-10));
```

---

## Paper 1: the benchmark

Run Paper 1's scripts from `paper1/` (`cd paper1`). Their outputs are written under that folder.

### Paper 1's Picard stop test

Paper 1 runs `odeMPGI` with `StopTest = "strict"` (set in `run_sweep_case.m`), at AbsTol = 1×10⁻⁹ and RelTol = 1×10⁻⁶. The strict test is tight on purpose. It ends a segment's Picard iteration only when every change is below AbsTol in absolute terms **and** below RelTol in relative terms. Positions (km) must therefore settle to 1×10⁻⁹ km, so the iteration runs to convergence. The error that remains is that of the basis and nodes, which is the quantity Paper 1 compares across α.

The default `"mixed"` test is the usual ODE-solver test (every change within AbsTol + RelTol·|x|). It is looser at the same numbers. At RelTol = 1×10⁻⁶ it accepts position changes of about 0.03 km on a 30,000 km orbit. Over a 30-day run, the error of stopping early then hides the differences between the bases. On HEO-E07 (δ = 16, N = 16), all α end 166–196 km off with the mixed test. With the strict test they end 3.6 km (α = 0), 0.049 km (α = 0.5) and 24 km (α = 1) off. Paper 2 uses the mixed test, with tolerances tight enough that the stop does not limit the error.

### Quick start (5–15 min)

```matlab
run setup_matlab_paths
cd paper1
test_sweep_alpha    % smoke test: HEO-E07 reference, then α = {0, 0.5, 1} (δ = 16, N = 16)
```

`sanity_check` checks the integrator output structure on LEO-1; it needs `benchmark_suite.mat` and `ref_trajectories/` from stage 0 (`init_benchmark_suite`).

### Full pipeline (one command, ~1–4 days)

```matlab
run_all_sweeps
```

| Stage | Script | Runtime | Output |
|-------|--------|---------|--------|
| 0 — Reference trajectories | `init_benchmark_suite` | ~1–2 h | `ref_trajectories/`, `benchmark_suite.mat` |
| 1 — Alpha sweep | `sweep_alpha` | ~1–2 h | `results/sweep/` |
| 2 — Sensitivity sweep | `sweep_sensitivity` | ~1–2 h | `results/sensitivity/` |
| 3 — Full timing sweep | `sweep_full` | ~6–12 h | `results/full/` |
| 4 — Figures and tables | `regen_figures` | ~30 min | `results/figures/` |

### `paper1/` files by role

| Role | Files |
|------|-------|
| Pipeline | `run_all_sweeps` (stages 0–3), `regen_figures` (stage 4: all figures, data-point check, processed TikZ) |
| Benchmark suite and references | `init_benchmark_suite` (the 30 orbits, ode78 reference trajectories) |
| Sweeps | `sweep_alpha` (α ∈ {0, 0.1, …, 1}, δ = 16, N = 16, all orbits), `sweep_sensitivity` (δ × N × α on LEO-1, MEO-1, HEO-E07, GEO-1), `sweep_full` (δ × N × α timing and accuracy, 7 days), `run_sweep_case` (one orbit, force model, α, δ, N) |
| Figures and tables | `plot_alpha_sweep`, `plot_sensitivity`, `plot_full`, `get_alpha_colors` (fixed colours per α) |
| Checks | `test_sweep_alpha` (smoke test on HEO-E07), `sanity_check` (two LEO-1 cases; needs stage 0) |
| LaTeX post-processing (Python) | `gen_figures_tex.py` (figures section), `make_subplot_tikz.py` (2×2 full-sweep panels) |

### LaTeX figures

After stage 4, from `paper1/`:

```bash
python gen_figures_tex.py               # writes results/figures_section.tex
python make_subplot_tikz.py E03 E05 E07 E09   # subplot panels, e.g. 2×2 full-sweep comparison
```

Copy `results/figures_processed/` to the `Figures/` folder of the LaTeX project and `\input` `figures_section.tex`.

---

## Paper 2

### Setup

1. Put OPQ, matlab2tikz and table2latex on the path with `setup_matlab_paths`. Alternatively, place them in the repository root as `OPQ/`, `matlab2tikz/` and `table2latex/`, where `paper2/paper2_paths.m` finds them. `paper2_paths` stops with a message if any of them is missing.
2. Leave the environment variable `MGPI_REFERENCE` unset.

### Full pipeline (one command, about 4.5 days on 4 workers)

```matlab
run setup_matlab_paths
addpath paper2
run_all_paper2                   % every part, in dependency order
run_all_paper2("test2")          % one part
run_all_paper2(["arcs" "test0"]) % several parts
```

`run_all_paper2` runs every test, writes every CSV and table, and makes every figure of the paper. It adds its own folders to the path. Outputs go to `paper2/results/`, with one log per part in `paper2/results/logs/`. A failed step is logged as `FAILED` and the next step runs. Nothing is overwritten: the run steps resume per arc file, and the table and figure steps refuse an existing output folder.

| Part | What it runs | Runtime (4 workers) | Main outputs (in `paper2/results/`) |
|------|--------------|---------------------|-------------------------------------|
| `arcs` | arc sets: natural, continuous thrust, arc-level test sets | ~20 min | `arcs.mat`, `arcs_thrust.mat`, `test6_arcs.mat` |
| `test0` | Test 0: reference-started segments of 2,500 natural arcs, three methods; censored ratios, parity, band-edge crossings, slow contraction | ~50 h | `test0v3_refv2/`, `tables/test0v3_refv2_floor1e8/` |
| `arcs2` | arc hardness, arc-level test suite, burn-sweep arcs | ~5 min | `tables/arc_hardness/`, `burn_sweep_refv2/sweep_arcs.mat` |
| `test1` | Test 1: where MCPI is hard | ~15 min | `tables/test1/test0v3_refv2/` |
| `test2` | Test 2: synthetic problems (with Bai's MCPI variant), one Picard step, α-fine grid, real arcs | ~11 h, plus the Bai run (not timed) | `tables/test2/`, `tables/test2_bai/`, `test2_arcs_refv2/` |
| `thrust` | 500 continuous-thrust arcs, three methods; silent failure, detection, error bounds, jump-test cut-off, kink gap location, end-error tables | ~12 h, plus the end-error tables (not timed) | `thrust_refv2/`, `eps_check_refv2_500/`, `tables/*_floor1e8/` |
| `refcheck` | per-segment self-check of the reference; derived-result check | ~25 min | `ref_selfcheck_v2/` (and printed) |
| `weekend` | arc-level AMGPI runs with the local tolerance: 14-day arcs, main comparison, ablation, burn sweep | ~35 h | `local_long14/`, `local_main/`, `local_ablation/`, `local_burn/`, `tables/local_*/` |
| `analysis` | arc-level result tables, ablation cut variants, burn catch thresholds | ~1 h | `tables/weekend_1218_results_v2/`, `tables/weekend_1218_analysis2/`, `tables/ablation_cut_vs_full/`, `tables/burn_catch_thresholds/` |
| `paper` | every figure and table of the paper | ~20 min | `paper/figures/`, `paper/tables/`, `manifest.csv`, `manifest.md` |

The runtimes come from the logs of the original runs. In those runs interpolating MCPI was run separately on the thrust arcs, so one three-method thrust run may take longer than shown. Some output folder names keep the dates of the original runs (for example `weekend_1218_results_v2`).

**Conventions.**
- The physical error floor is 1×10⁻⁸ km wherever one is used. The per-segment analyses write to folders with the suffix `_floor1e8`.
- The synthetic Test 2 problems keep their machine-precision floor of 1×10⁻¹³.
- A whole arc counts as "at the reference" when its arc-end error is at most 10 times the difference between the T/4608 and T/9216 references.
- The AMGPI runs use a local tolerance per step: RelTol 1×10⁻⁸ to 1×10⁻¹², AbsTol 1×10⁻¹² km and 1×10⁻¹⁵ km/s.

### Paper figures and tables

`run_all_paper2("paper")` calls `make_paper2_outputs` and `make_f6_error_vs_hs`. Every figure is written as PNG and TikZ, and every table as CSV and LaTeX. `manifest.csv` and `manifest.md` list each file with its source and rule.

| Item | Content | Source (in `paper2/results/`) |
|------|---------|--------|
| F1a, F1b | end vs interior error, synthetic problems and real arcs | `tables/test2/`, `tables/test2_bai/`, `test2_arcs_refv2/` |
| F2 | error against α near α = 0.5 | `tables/test2/test2_synth_alpha_fine.csv` |
| T1, F4, F5, F6 | Test 0: error by regime, ratio against segments per orbit, hardness H_s against mean anomaly, error and ratio against H_s | `test0v3_refv2/` |
| T2 | segment-end error at jumps and derivative discontinuities | `tables/end_error_3way_thrust_refv2_500_matched_floor1e8/` |
| F7, T-detect, T3 | error at jumps against N and δ, detection decisions, the propagator's error estimate against the true error | `thrust_refv2/`, `eps_check_refv2_500/` |
| F9 | jump-test cut-off sensitivity | `tables/gap_cutoff_sensitivity_refv2_500/` |
| F10, T4 | arc-level error against cost; median error, cost, % at the reference | `tables/local_main/`, `tables/weekend_1218_results_v2/` |
| T5, F11 | ablation: error and cost ratios against the full method, cut variants | `tables/weekend_1218_results_v2/`, `tables/ablation_cut_vs_full/` |
| F12 | error against time on 14-day arcs | `tables/local_long14/` |
| T6 | burn catch thresholds | `tables/burn_catch_thresholds/` |

### `paper2/` files by role

Every function has a header comment with its purpose, its call, and its inputs and outputs. The solver files they use are in `Solvers/`.

| Role | Files |
|------|-------|
| Pipeline and setup | `run_all_paper2`, `paper2_paths` (path and dependency check) |
| Arcs | `generate_arcs`, `thrust_arcs`, `thrust_window`, `thrust_switch`, `thrust_accel`, `arc_level_sets`, `arc_suite`, `burn_sweep_arcs`, `arc_hardness`, `arc_Hs`, `hardness`, `segment_geometry`, `family3` |
| Force and reference | `force_model`, `force_model_thrust`, `force_model_burn`, `drag_band_edges`, `reference_study`, `reference_arc_encke` (the reference), `reference_arc`, `ref_deval`, `kepler_prop`, `segment_reference`, `check_reference_self` |
| Per-segment runs | `run_segment`, `run_reference_started`, `picard_one_step`, `run_test0`, `run_test2`, `run_test2_onestep`, `run_test2_bai`, `run_test2_arcs`, `test2_grid`, `synth_problem`, `run_thrust`, `collect_results`, `collect_pairs`, `pair_tag` |
| Per-segment analyses | `analyze_test0_censored`, `analyze_test0_parity`, `analyze_test0_crossings`, `rho_check_test0`, `test1_values`, `analyze_test2`, `check_continuum_fine`, `derived_check`, `silent_failure_table`, `analyze_detect`, `check_eps_bounds`, `gap_cutoff_sensitivity`, `kink_gap_location`, `end_error_3way_table`, `end_error_3way_matched` |
| Arc-level runs and analyses | `march_set`, `run_local`, `run_local_chain`, `chain_error_rate`, `analyze_local`, `c3a_trend`, `ledger_local`, `segment_table`, `arc_level_tables`, `arc_level_analysis`, `arc_level_envelopes`, `rise_check`, `ablation_cut_vs_full`, `burn_catch_thresholds` |
| Paper outputs | `make_paper2_outputs`, `make_f6_error_vs_hs` |
