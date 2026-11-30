# LandscapeDisturbance.jl

Surface wildfire spread physics (Rothermel 1972; Finney 2002 MTT), catchment hydrology
(Barnes et al. 2014 Priority-Flood; Tarboton 1997 $D_\infty$; Beven & Kirkby 1979 TWI;
USDA SCS-CN; Green & Ampt 1911), and land-use / land-cover change (Markov LUCC; Verburg
et al. 2002 CLUE-S; disturbance recovery metrics) in Julia 1.13 for the `ecorecipes`
ecosystem.

## Place in the ecosystem

`LandscapeDisturbance.jl` is the Catlab-free spatial-disturbance and catchment-hydrology
core of the `ecorecipes` ecosystem.

- Hard dependencies: `Distributions`, `EcologicalInterfaces` (via `[sources]` GitHub URL),
  `Graphs`, `SpecialFunctions`, `Tables`, and Julia standard libraries (`LinearAlgebra`,
  `Logging`, `Random`, `SparseArrays`, `Statistics`).
- Weak-dependency extensions (`ext/`):
  - `LandscapeConnectivity` → `LandscapeDisturbanceConnectivityExt`
    (`hydrology_to_river_network`, `post_fire_resistance`).
  - `ConservationPlanning` → `LandscapeDisturbanceConservationPlanningExt`
    (`disturbance_risk_scenarios`).
  - `DecisionAnalysis` → `LandscapeDisturbanceDecisionAnalysisExt`
    (`disturbance_decision_problem`).
  - `ResilienceCore` → `LandscapeDisturbanceResilienceCoreExt`
    (`derivation_events`, `derivation_ledger`, `coarsening_bound`,
    `disturbance_coarsening_bound`).
- A planned `CategoricalLandscapeDisturbance.jl` companion lifts anisotropic wildfire
  arrival quasimetrics, monotone hydrological DAG functors, and LUCC Markov semigroups
  into enriched categories and structured cospans (`docs/src/categorical.md`).

## Invariants that must not be broken

- **Strictly Catlab-free (ADR 0009)**: zero `Catlab`, `GATlab`, or `ACSets` in `[deps]`,
  `[weakdeps]`, `[extras]`, `docs/`, or `vignettes/`. Never define or export `:compose`,
  `:otimes`, `:id`, `:mcopy`, `:delete`, `:braid`, `:dom`, `:codom`, `:regret`, `:regrets`,
  or `:ConvergenceError` (enforced by `test/test_docstrings.jl` and
  `test/test_algebraic_laws.jl`).
- **Keep every `[sources]` entry a GitHub URL** (except `{path = ".."}` in `docs/` and
  `vignettes/` for the package itself).
- **Zero precompilation method overwrites**: public extension stubs dispatch via
  `Base.get_extension(LandscapeDisturbance, ...)` and throw
  `MissingDisturbanceExtensionError` when unloaded.
- **Immutability**: `FuelModel`, `FireLandscape`, `ElevationGrid`, `FlowDirectionD8`,
  `FlowDirectionDInf`, `StreamNetwork`, `MarkovLUCCModel`, `CLUESResult`, and all result
  structs are immutable and copy caller arrays on construction.
- **Anisotropic wildfire Lawvere quasimetric & fuel-break monotonicity**: arrival times
  obey $T(x, x) = 0$, the directed triangle inequality, and adding any fuel break or
  proportional prescribed burn never decreases arrival times or increases burned area.
- **Hydrological closure & mass conservation**: Priority-Flood `fill_depressions` is an
  extensive, monotone, idempotent closure operator; `flow_accumulation` conserves exact
  catchment mass across outlets for both D8 and $D_\infty$ to `< 1e-11`.
- **LUCC semigroup & area conservation**: `project_markov_lucc` satisfies the Chapman–
  Kolmogorov semigroup identity, and CLUE-S preserves exact total landscape area while
  matching target class demands within tolerance.
- **No `Core.Box` closures**: no method in `LandscapeDisturbance` may box a captured
  variable (enforced by `test/test_docstrings.jl`).
- **Deterministic randomness**: stochastic fire simulations and Weibull parameter draws
  use seeded `Random.Xoshiro`.
- **Typed exceptions (ADR 0013)**: domain errors raise concrete subtypes of
  `DisturbanceError` (`FuelModelError`, `HydrologyError`, `LUCCError`,
  `MissingDisturbanceExtensionError`); invalid arguments raise `ArgumentError`; never call
  bare `error(...)`.

## Cross-language validation

- `validation/disturbance_reference.R` (R `Rothermel` 1.4.1, `terra`, `markovchain` 1.2.3,
  `igraph` 2.3.4) and `validation/scipy_disturbance_reference.py` (Python `numpy` 2.0.2 /
  `scipy` 1.13.1) generate provenance-stamped JSON fixtures under `test/fixtures/validation/`.
- `test/test_validation.jl` reads only those JSON fixtures, so `Pkg.test()` requires
  neither R nor Python. Never copy GPL R source code into the package; compare numerical
  outputs only (see `validation/README.md`).

## Commands

```sh
julia +1.13 --project -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia +1.13 scripts/render_vignettes.jl
julia +1.13 scripts/sync_vignettes.jl [--check]
julia +1.13 --project=docs docs/make.jl --no-deploy
```

## Style

`JuliaFormatter` v2 (`style = "yas"`); `snake_case` functions, `CamelCase` types, leading
underscore for internals; British spelling in prose and American in identifiers; no emojis.
Every exported name owned by `LandscapeDisturbance` has a docstring
(`test/test_docstrings.jl`) and appears in `docs/src/api/*.md` (strict Documenter build).
