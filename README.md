# LandscapeDisturbance.jl

[![CI](https://github.com/ecorecipes/LandscapeDisturbance.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/ecorecipes/LandscapeDisturbance.jl/actions/workflows/CI.yml)

Surface wildfire spread physics, catchment hydrology and topographic flow routing, and
land-use / land-cover change (LUCC) with ecological disturbance recovery metrics in Julia
1.13 for the `ecorecipes` ecosystem.

## Features

- **Wildfire physics & spatial spread**:
  - Standard Anderson (1982) 13 Fire Behavior Fuel Models (`anderson_fuel_model`) and
    custom `FuelModel` definitions in SI units.
  - Exact **Rothermel (1972)** surface fire rate of spread $R$, reaction intensity $I_R$,
    Byram fireline intensity $I_B$, flame length $L_f$, wind factor $\phi_w$, and slope
    factor $\phi_s$ (`rothermel_spread`), cross-validated directly against R `Rothermel` 1.4.1.
  - **Anderson (1983) / Finney (1998)** elliptical directional spread (`elliptical_fire_ros`)
    and **Finney (2002)** anisotropic minimum-travel-time (MTT) Dijkstra/Huygens fire
    propagation (`simulate_fire_arrival`), plus seeded cellular percolation with ember
    spotting (`simulate_stochastic_fire`).
  - Strategic `apply_fuel_break` and `apply_prescribed_burn` landscape interventions and
    **Johnson & Gutsell (1994)** Weibull fire-return-interval MLE (`fit_fire_regime_weibull`).
- **Catchment hydrology & topographic routing**:
  - `ElevationGrid` (`EcologicalInterfaces.AbstractSpatialDomain`) with **Horn (1981)**
    slope and aspect (`terrain_slope_aspect`, cross-validated against R `terra::terrain`).
  - **Barnes, Lehman & Mulla (2014)** $O(N \log N)$ Priority-Flood depression filling
    (`fill_depressions`).
  - **O'Callaghan & Mark (1984)** D8 (`flow_direction_d8`) and **Tarboton (1997)**
    continuous-angle $D_\infty$ (`flow_direction_dinf`) routing, exact topological
    `flow_accumulation`, and **Beven & Kirkby (1979)** `topographic_wetness_index`.
  - Horton–Strahler `strahler_order`, confluence-segmented `delineate_streams`, and
    `delineate_watershed`.
  - Exact USDA NRCS Curve Number runoff (`scs_cn_runoff`, `post_fire_curve_number`) and
    **Green & Ampt (1911)** ponding time & cumulative infiltration (`green_ampt_infiltration`).
- **Land-use / land-cover change (LUCC) & recovery**:
  - Empirical Markov chain estimation and multi-step projection (`fit_markov_lucc`,
    `project_markov_lucc`, cross-validated against R `markovchain` 1.2.3).
  - **Verburg et al. (2002)** CLUE-S demand-constrained spatial land-use allocation
    (`simulate_clues_lucc`).
  - Engineering resilience recovery time, resistance drop, latitude, and recovery debt
    (`disturbance_recovery_metrics`).
- **Ecosystem weak-dependency extensions (`ext/`)**:
  - `LandscapeConnectivity`: `hydrology_to_river_network` and `post_fire_resistance`.
  - `ConservationPlanning`: `disturbance_risk_scenarios` for multi-scenario robust reserve
    design (`ConservationPlanning.with_scenarios`).
  - `DecisionAnalysis`: `disturbance_decision_problem` wrapping fuel-break, prescribed-burn,
    and riparian-buffer actions into `DecisionAnalysis.DecisionProblem`.
  - `ResilienceCore`: `derivation_events`, `derivation_ledger`, and `coarsening_bound` /
    `disturbance_coarsening_bound` for wildfire arrival and DEM flow-accumulation coarsening.

## Quick Start

```julia
using LandscapeDisturbance

# Rothermel (1972) surface fire spread in Anderson Model 1 (short grass)
r = rothermel_spread(anderson_fuel_model(1), 0.06, 1.0, 10.0 / 3.6, atand(0.15))
println("ROS = ", round(r.ros; digits=2), " m/min, flame length = ", round(r.flame_length; digits=2), " m")

# Catchment Priority-Flood -> D-infinity -> TWI
dem = ElevationGrid([100.0 + 3.0 * (10 - r) + 2.5 * abs(c - 5.5) for r in 1:10, c in 1:10])
filled = fill_depressions(dem)
acc = flow_accumulation(flow_direction_dinf(filled))
twi = topographic_wetness_index(acc, terrain_slope_aspect(filled).slope; dx=30.0)
```

## Licence

MIT Licence — see [LICENSE](LICENSE).
