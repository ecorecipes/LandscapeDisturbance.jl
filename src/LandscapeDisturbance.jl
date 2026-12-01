"""
    LandscapeDisturbance

Surface wildfire spread physics, catchment hydrology and topographic flow routing, and
land-use / land-cover change (LUCC) with ecological recovery metrics in Julia 1.13 for the
`ecorecipes` ecosystem.

Provides:
- **Wildfire physics & spatial spread**: standard Anderson (1982) 13 fuel models
  ([`FuelModel`](@ref), [`anderson_fuel_model`](@ref), [`anderson_fuel_models`](@ref)),
  exact **Rothermel (1972)** surface spread ([`rothermel_spread`](@ref)),
  **Anderson (1983) / Finney (1998)** elliptical spread ([`elliptical_fire_ros`](@ref)),
  [`FireLandscape`](@ref), **Finney (2002)** anisotropic minimum-travel-time (MTT)
  Dijkstra/Huygens fire arrival ([`simulate_fire_arrival`](@ref)), seeded cellular
  percolation with spotting ([`simulate_stochastic_fire`](@ref)), fuel-treatment
  interventions ([`apply_fuel_break`](@ref), [`apply_prescribed_burn`](@ref)), and
  **Johnson & Gutsell (1994)** Weibull fire-return-interval MLE
  ([`fit_fire_regime_weibull`](@ref), [`fire_hazard`](@ref), [`fire_survival`](@ref),
  [`fire_burn_probability`](@ref)).
- **Catchment hydrology & topographic routing**: [`ElevationGrid`](@ref)
  (`EcologicalInterfaces.AbstractSpatialDomain`), **Horn (1981)** slope and aspect
  ([`terrain_slope_aspect`](@ref)), **Barnes, Lehman & Mulla (2014)** ``O(N \\log N)``
  Priority-Flood depression filling ([`fill_depressions`](@ref)), **O'Callaghan & Mark
  (1984)** D8 ([`flow_direction_d8`](@ref)) and **Tarboton (1997)** continuous-angle
  ``D_\\infty`` ([`flow_direction_dinf`](@ref)) routing, exact topological
  [`flow_accumulation`](@ref), **Beven & Kirkby (1979)** [`topographic_wetness_index`](@ref),
  Horton–Strahler [`strahler_order`](@ref), [`delineate_streams`](@ref),
  [`delineate_watershed`](@ref), USDA NRCS [`scs_cn_runoff`](@ref) /
  [`post_fire_curve_number`](@ref), exact **Green & Ampt (1911)** [`green_ampt_infiltration`](@ref), **Nash (1957)** linear
  reservoir unit hydrographs ([`NashUnitHydrograph`](@ref),
  [`unit_hydrograph_ordinates`](@ref)), and beaver / leaky-dam cascade storm routing
  ([`DamCascadeSpec`](@ref), [`StormHydrographResult`](@ref),
  [`simulate_storm_hydrograph`](@ref)).
- **Land-use / land-cover change & ecological recovery**: empirical Markov LUCC
  ([`fit_markov_lucc`](@ref), [`project_markov_lucc`](@ref),
  [`project_markov_trajectory`](@ref)), **Verburg et al. (2002)** CLUE-S demand-constrained
  spatial allocation ([`simulate_clues_lucc`](@ref)), and engineering resilience / recovery
  debt ([`disturbance_recovery_metrics`](@ref)).
- **Ecosystem adapters & weak-dependency extensions**:
  [`FuelBreakAction`](@ref), [`PrescribedBurnAction`](@ref),
  [`RiparianBufferAction`](@ref), [`WatershedRunoffProblem`](@ref), and
  [`DisturbanceManagementProblem`](@ref) implementing `EcologicalInterfaces`, plus optional
  extensions for `LandscapeConnectivity`, `ConservationPlanning`, `DecisionAnalysis`, and
  `ResilienceCore`.
"""
module LandscapeDisturbance

using Distributions: Distributions
using EcologicalInterfaces: EcologicalInterfaces, AbstractEcologicalAction,
                            AbstractSpatialDomain, NoIntervention, apply_action,
                            draw_weights, no_intervention, outcome, parameter_draws,
                            simulate, spatial_crs, spatial_extent, spatial_orientation,
                            spatial_resolution, with_parameters
using Graphs: Graphs
using LinearAlgebra: LinearAlgebra
using Logging: @warn
using Random: AbstractRNG, Xoshiro
using SparseArrays: SparseArrays
using SpecialFunctions: SpecialFunctions
using Statistics: mean
using Tables: Tables

# Exceptions
export DisturbanceError, FuelModelError, HydrologyError, LUCCError,
       MissingDisturbanceExtensionError

# Wildfire physics, spatial propagation, fuel treatments & Weibull regimes
export FuelModel, RothermelResult, FireLandscape, FireArrivalResult, StochasticFireResult,
       WeibullFireRegime
export anderson_fuel_model, anderson_fuel_models, rothermel_spread, elliptical_fire_ros,
       coarsen_fire_landscape, simulate_fire_arrival, simulate_stochastic_fire,
       apply_fuel_break, apply_prescribed_burn, fit_fire_regime_weibull, fire_hazard,
       fire_survival, fire_burn_probability

# Catchment hydrology, terrain routing, streams, SCS-CN, Green-Ampt & hydrographs
export ElevationGrid, TerrainAttributes, FlowDirectionD8, FlowDirectionDInf,
       StreamNetwork, GreenAmptResult, NashUnitHydrograph, DamCascadeSpec,
       StormHydrographResult
export coarsen_dem, terrain_slope_aspect, fill_depressions, flow_direction_d8,
       flow_direction_dinf, flow_accumulation, topographic_wetness_index,
       delineate_streams, strahler_order, delineate_watershed, scs_cn_retention,
       scs_cn_runoff, post_fire_curve_number, green_ampt_infiltration,
       unit_hydrograph_ordinates, simulate_storm_hydrograph

# LUCC & disturbance recovery metrics
export MarkovLUCCModel, CLUESResult, RecoveryMetricsResult
export fit_markov_lucc, project_markov_lucc, project_markov_trajectory,
       simulate_clues_lucc, disturbance_recovery_metrics

# Management interventions, EcologicalInterfaces & weak-dependency extension stubs
export FuelBreakAction, PrescribedBurnAction, RiparianBufferAction,
       WatershedRunoffProblem, DisturbanceManagementProblem
export hydrology_to_river_network, post_fire_resistance, disturbance_risk_scenarios,
       disturbance_decision_problem, disturbance_coarsening_bound

include("errors.jl")
include("utils.jl")
include("wildfire.jl")
include("hydrology.jl")
include("hydrograph.jl")
include("lucc.jl")
include("interfaces.jl")

end # module LandscapeDisturbance
