# Ecosystem Interfaces, Extensions and Exceptions

```@meta
CurrentModule = LandscapeDisturbance
```

## `EcologicalInterfaces` Interventions and Management Problems

```@docs
FuelBreakAction
PrescribedBurnAction
RiparianBufferAction
WatershedRunoffProblem
DisturbanceManagementProblem
```

## Weak-Dependency Extension Entry Points

```@docs
hydrology_to_river_network
post_fire_resistance
disturbance_risk_scenarios
disturbance_decision_problem
disturbance_coarsening_bound
```

## Typed Exception Hierarchy (ADR 0013)

```@docs
DisturbanceError
FuelModelError
HydrologyError
LUCCError
MissingDisturbanceExtensionError
```
