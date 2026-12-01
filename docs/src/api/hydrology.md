# Catchment Hydrology, Terrain Routing and Runoff

```@meta
CurrentModule = LandscapeDisturbance
```

## Digital Elevation Models and Terrain Attributes

```@docs
ElevationGrid
coarsen_dem
TerrainAttributes
terrain_slope_aspect
fill_depressions
```

## Flow Direction, Flow Accumulation and Wetness Index

```@docs
FlowDirectionD8
flow_direction_d8
FlowDirectionDInf
flow_direction_dinf
flow_accumulation
topographic_wetness_index
```

## Stream Networks, Strahler Ordering and Watershed Delineation

```@docs
StreamNetwork
delineate_streams
strahler_order
delineate_watershed
```

## Storm Runoff (USDA SCS-CN) and Green–Ampt Infiltration

```@docs
scs_cn_retention
scs_cn_runoff
post_fire_curve_number
GreenAmptResult
green_ampt_infiltration
```

## Storm Hydrograph Routing and Beaver / Leaky-Dam Cascades

```@docs
NashUnitHydrograph
unit_hydrograph_ordinates
DamCascadeSpec
StormHydrographResult
simulate_storm_hydrograph
```
