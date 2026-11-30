# LandscapeDisturbance.jl

Surface wildfire spread physics, catchment hydrology and topographic flow routing, and
land-use / land-cover change (LUCC) with ecological recovery metrics in Julia 1.13 for the
`ecorecipes` ecosystem.

## Architecture and Design

- **Wildfire physics & spatial spread**: standard Anderson (1982) 13 fuel models
  ([`FuelModel`](@ref), [`anderson_fuel_model`](@ref)), exact **Rothermel (1972)** surface
  fire rate of spread, reaction intensity, Byram fireline intensity, and flame length
  ([`rothermel_spread`](@ref)), **Anderson (1983) / Finney (1998)** elliptical directional
  spread ([`elliptical_fire_ros`](@ref)), immutable [`FireLandscape`](@ref)
  (`EcologicalInterfaces.AbstractSpatialDomain`), **Finney (2002)** anisotropic
  minimum-travel-time (MTT) Dijkstra/Huygens fire-front arrival
  ([`simulate_fire_arrival`](@ref)), seeded cellular percolation with ember spotting
  ([`simulate_stochastic_fire`](@ref)), strategic [`apply_fuel_break`](@ref) and
  [`apply_prescribed_burn`](@ref) interventions, and **Johnson & Gutsell (1994)** Weibull
  fire-return-interval MLE ([`fit_fire_regime_weibull`](@ref)).
- **Catchment hydrology & topographic routing**: immutable [`ElevationGrid`](@ref)
  (`EcologicalInterfaces.AbstractSpatialDomain`), **Horn (1981)** 3×3 slope and aspect
  ([`terrain_slope_aspect`](@ref)), **Barnes, Lehman & Mulla (2014)** ``O(N \log N)``
  Priority-Flood depression filling ([`fill_depressions`](@ref)), **O'Callaghan & Mark
  (1984)** D8 ([`flow_direction_d8`](@ref)) and **Tarboton (1997)** continuous-angle
  ``D_\infty`` ([`flow_direction_dinf`](@ref)) routing, exact topological
  [`flow_accumulation`](@ref), **Beven & Kirkby (1979)** [`topographic_wetness_index`](@ref),
  Horton–Strahler [`strahler_order`](@ref), [`delineate_streams`](@ref),
  [`delineate_watershed`](@ref), USDA NRCS [`scs_cn_runoff`](@ref), and exact
  **Green & Ampt (1911)** [`green_ampt_infiltration`](@ref).
- **Land-use / land-cover change & ecological recovery**: empirical Markov chain
  estimation and projection ([`fit_markov_lucc`](@ref), [`project_markov_lucc`](@ref)),
  **Verburg et al. (2002)** CLUE-S demand-constrained spatial allocation
  ([`simulate_clues_lucc`](@ref)), and ecological resistance / recovery time / recovery
  debt ([`disturbance_recovery_metrics`](@ref)).
- **Lean, framework-free core (ADR 0009)**: zero dependency on external category-theory
  libraries and zero export of reserved categorical or regret identifiers; see the
  [Categorical Blueprint](categorical.md) for the exact algebraic laws verified in the
  test suite.
- **Ecosystem weak-dependency extensions**:
  - `LandscapeConnectivity`: [`hydrology_to_river_network`](@ref) and
    [`post_fire_resistance`](@ref).
  - `ConservationPlanning`: [`disturbance_risk_scenarios`](@ref).
  - `DecisionAnalysis`: [`disturbance_decision_problem`](@ref).
  - `ResilienceCore`: `derivation_events`, `derivation_ledger`, `coarsening_bound`, and
    [`disturbance_coarsening_bound`](@ref).

## Quick Start

```jldoctest
julia> using LandscapeDisturbance

julia> a1 = anderson_fuel_model(1);

julia> r = rothermel_spread(a1, 0.06, 1.0, 10.0 / 3.6, atand(0.15));

julia> round(r.ros; digits=2)
49.13

julia> round(scs_cn_runoff(60.0, 82.0); digits=2)
22.81

julia> g = green_ampt_infiltration(1.0, 6.5, 166.8, 0.30, 25.0);

julia> g.ponded
true
```
