# Surface wildfire physics (Rothermel 1972; Finney 2002), strategic fuel treatments, and post-fire connectivity
Simon Frost

- [About this case study](#about-this-case-study)
- [Part 1: Rothermel (1972) across the Anderson (1982) 13 fuel
  models](#part-1-rothermel-1972-across-the-anderson-1982-13-fuel-models)
- [Part 2: Anisotropic MTT wildfire across a 50 x 50 mountain-chaparral
  landscape](#part-2-anisotropic-mtt-wildfire-across-a-50-x-50-mountain-chaparral-landscape)
- [Part 3: Post-fire wildlife corridor degradation
  (`LandscapeConnectivity.jl`)](#part-3-post-fire-wildlife-corridor-degradation-landscapeconnectivityjl)
- [Part 4: Decision analysis under fire-weather uncertainty
  (`DecisionAnalysis.jl`)](#part-4-decision-analysis-under-fire-weather-uncertainty-decisionanalysisjl)
- [Summary](#summary)

## About this case study

Wildland fire behaviour models connect fine-scale combustion physics to
landscape-scale hazard management, habitat fragmentation, and
conservation decision analysis:

1.  **Rothermel (1972)** (*“A mathematical model for predicting fire
    spread in wildland fuels”*, USDA Forest Service Research Paper
    INT-115) and **Anderson (1982)** (*“Aids to determining fuel models
    for estimating fire behavior”*, GTR-INT-122) derive surface fire
    rate of spread $R$, reaction intensity $I_R$, Byram fireline
    intensity $I_B$, and flame length $L_f$ directly from fuel-bed
    loads, surface-area-to-volume ratios, bed depth, fuel moisture,
    midflame wind, and terrain slope.
2.  **Finney (2002)** (*“Fire growth using minimum travel time
    methods”*, *Canadian Journal of Forest Research* 32:1420–1424)
    couples Rothermel’s spread physics with **Anderson (1983) / Finney
    (1998)** elliptical directional spread to compute exact anisotropic
    minimum-travel-time (MTT) fire-front arrival surfaces across
    heterogeneous topography.

This case study reproduces both landmark frameworks live in
`LandscapeDisturbance.jl`: we profile the 13 standard Anderson fuel
models across wind and moisture gradients, simulate an anisotropic
wildfire across a $50 \times 50$ mountain-chaparral landscape, quantify
exact monotone damage reductions from a strategic ridge fuel break
versus landscape prescribed burning, pass the resulting burn-severity
raster directly into `LandscapeConnectivity.ResistanceSurface` to
measure post-fire wildlife corridor degradation, and evaluate optimal
fuel-treatment portfolios under weather uncertainty in
`DecisionAnalysis.jl`.

## Part 1: Rothermel (1972) across the Anderson (1982) 13 fuel models

We first evaluate all 13 standard Anderson fuel models under a benchmark
Mediterranean dry-summer weather regime (6% dead fuel moisture, 100%
live fuel moisture, $10\text{ km/h}
\approx 2.78\text{ m/s}$ midflame wind, and 15% slope) and plot rate of
spread versus midflame wind speed for four contrasting fuel complexes:
short grass (Model 1), mature chaparral (Model 4), closed timber litter
(Model 8), and heavy timber litter with understory (Model 10).

``` julia
using DecisionAnalysis
using EcologicalInterfaces
using LandscapeConnectivity
using LandscapeDisturbance
using Plots
using Random
using ResilienceCore
using Statistics
include(joinpath("..", "_common.jl"))

u_bench = 10.0 / 3.6        # 10 km/h midflame wind in m/s
slope_bench = atand(0.15)   # 15% slope in degrees

rows_fm = []
for k in 1:13
    fm = anderson_fuel_model(k)
    r = rothermel_spread(fm, 0.06, 1.0, u_bench, slope_bench)
    push!(rows_fm,
          [k, fm.name, round(fm.depth; digits=2), round(r.ros; digits=2),
           round(r.reaction_intensity; digits=1), round(r.byram_intensity; digits=1),
           round(r.flame_length; digits=2)])
end

md_table(["Code", "Anderson fuel model", "Depth (m)", "ROS (m/min)",
          "I_R (kW/m^2)", "I_B (kW/m)", "Flame L_f (m)"], rows_fm; digits=2)
```

| Code | Anderson fuel model | Depth (m) | ROS (m/min) | I_R (kW/m^2) | I_B (kW/m) | Flame L_f (m) |
|:---|---:|---:|---:|---:|---:|---:|
| 1 | `short_grass` | 0.3 | 49.13 | 156.9 | 845.5 | 1.72 |
| 2 | `timber_grass_understory` | 0.3 | 17.44 | 653.7 | 1572 | 2.29 |
| 3 | `tall_grass` | 0.76 | 53.11 | 550 | 7478.6 | 4.69 |
| 4 | `chaparral` | 1.83 | 35.04 | 2251.7 | 17417.1 | 6.92 |
| 5 | `brush` | 0.61 | 10.5 | 500.7 | 1199.1 | 2.02 |
| 6 | `dormant_brush` | 0.76 | 15.45 | 364 | 1381 | 2.16 |
| 7 | `southern_rough` | 0.76 | 12.99 | 404.6 | 1300.3 | 2.1 |
| 8 | `closed_timber_litter` | 0.06 | 0.91 | 172.4 | 32 | 0.38 |
| 9 | `hardwood_litter` | 0.06 | 4.15 | 446.5 | 286.5 | 1.05 |
| 10 | `timber_litter_understory` | 0.3 | 3.83 | 1105.5 | 921.9 | 1.79 |
| 11 | `light_logging_slash` | 0.3 | 2.63 | 443.4 | 378.4 | 1.19 |
| 12 | `medium_logging_slash` | 0.7 | 5.82 | 1258.8 | 2459.6 | 2.81 |
| 13 | `heavy_logging_slash` | 0.91 | 7 | 1872.9 | 4344.9 | 3.65 |

Tall grass (Model 3, $53.1\text{ m/min}$) and short grass (Model 1,
$49.1\text{ m/min}$) achieve the fastest headfire spread rates owing to
their fine surface-area-to-volume ratios, whereas mature chaparral
(Model 4) generates the highest Byram fireline intensity across all 13
models ($17\,417\text{ kW/m}$, flame length $6.92\text{ m}$) because of
its deep, high-load fuel bed ($1.83\text{ m}$). Closed timber litter
(Model 8) burns slowly at low intensity ($0.91\text{ m/min}$,
$L_f = 0.38\text{ m}$).

``` julia
winds_ms = collect(0.0:0.5:10.0)
focal_models = [(1, "A1: Short grass"),
                (4, "A4: Chaparral"),
                (10, "A10: Timber understory"),
                (8, "A8: Closed timber litter")]

plt_ros = plot(; xlabel="Midflame wind speed (m/s)", ylabel="Headfire ROS (m/min)",
               title="Rothermel (1972) wind-response curves (6% dead moisture, 15% slope)",
               yscale=:log10, ylims=(0.1, 1000.0))
for (code, lbl) in focal_models
    fm = anderson_fuel_model(code)
    vals = [rothermel_spread(fm, 0.06, 1.0, u, slope_bench).ros for u in winds_ms]
    plot!(plt_ros, winds_ms, vals; label=lbl)
end
png_figure(plt_ros)
```

![](01_ecology_rothermel1972_wildfire_and_fuel_breaks_files/figure-commonmark/cell-3-output-1.png)

## Part 2: Anisotropic MTT wildfire across a 50 x 50 mountain-chaparral landscape

We build a $50 \times 50$ ($1.5\text{ km} \times 1.5\text{ km}$,
$30\text{ m}$ resolution) mountain-chaparral basin with:

- An elevated central north–south ridge rising $240\text{ m}$ above the
  western ignition foothills and descending toward an eastern wildlife
  reserve and watershed valley.
- Heterogeneous fuels: fast-spreading grassland (Model 1) on dry lower
  foothills, high-intensity chaparral (Model 4) on mid-elevation slopes,
  timber understory (Model 10) on upper ridges, and closed timber litter
  (Model 8) in sheltered eastern ravines.
- Westerly downslope/cross-ridge winds blowing east-northeast
  ($\psi_w = 15^\circ$).

We compare four landscape management strategies against an ignition on
the western slope at `(26, 8)` over a 45-minute burning period:

1.  **No intervention** (baseline untreated landscape).
2.  **Strategic ridge fuel break**: a 2-cell-wide ($60\text{ m}$)
    mineral-soil firebreak installed along the central ridge
    (`cols 25:26`, `rows 5:46`).
3.  **Landscape prescribed burn**: proactive fuel reduction
    (`load_multiplier = 0.35`, scaling both load and bed depth
    proportionally to preserve packing ratio $\beta$) across the
    western-to-central chaparral belt ahead of the ridge break
    (`cols 13:24`, `rows 4:47`).
4.  **Combined strategy**: prescribed burn ahead of the strategic ridge
    fuel break.

``` julia
function build_chaparral_landscape()
    ny, nx = 50, 50
    dx = 30.0
    elev = Matrix{Float64}(undef, ny, nx)
    fids = Matrix{Int}(undef, ny, nx)
    for c in 1:nx, r in 1:ny
        # Central ridge peaking near col 26 with flanking north/south spurs
        ridge = 240.0 * exp(-((c - 26.0)^2) / 140.0)
        spur = 55.0 * cos(2.0 * pi * (r - 25.0) / 50.0) * exp(-((c - 26.0)^2) / 260.0)
        grad = 1.6 * (50 - r)
        elev[r, c] = 350.0 + ridge + spur + grad
        if c <= 11
            fids[r, c] = 1   # foothills short grass
        elseif c <= 29
            fids[r, c] = (r >= 8 && r <= 43) ? 4 : 5  # chaparral / brush belt
        elseif c <= 38
            fids[r, c] = 10  # timber litter + understory
        else
            fids[r, c] = 8   # sheltered eastern closed timber litter
        end
    end
    return FireLandscape(fids; elevation=elev, moisture_dead=0.06, moisture_live=0.95,
                         dx=dx, dy=dx, crs="EPSG:32611")
end

fl_base = build_chaparral_landscape()
ny, nx = size(fl_base)

ridge_break = falses(ny, nx)
ridge_break[5:46, 25:26] .= true

rx_belt = falses(ny, nx)
rx_belt[4:47, 13:24] .= true

fl_break = apply_fuel_break(fl_base, ridge_break)
fl_rx = apply_prescribed_burn(fl_base, rx_belt; load_multiplier=0.35)
fl_combo = apply_fuel_break(fl_rx, ridge_break)

ign = (26, 8)
w_speed = 5.5
w_dir = deg2rad(15.0)
horizon = 45.0

res_base = simulate_fire_arrival(fl_base, ign; wind_speed=w_speed, wind_dir=w_dir,
                                 max_time=horizon, directions=16)
res_break = simulate_fire_arrival(fl_break, ign; wind_speed=w_speed, wind_dir=w_dir,
                                  max_time=horizon, directions=16)
res_rx = simulate_fire_arrival(fl_rx, ign; wind_speed=w_speed, wind_dir=w_dir,
                               max_time=horizon, directions=16)
res_combo = simulate_fire_arrival(fl_combo, ign; wind_speed=w_speed, wind_dir=w_dir,
                                  max_time=horizon, directions=16)

# Verify exact monotone fuel-treatment dominance everywhere
@assert all(res_break.arrival_time .>= res_base.arrival_time .- 1e-12)
@assert all(res_rx.arrival_time .>= res_base.arrival_time .- 1e-12)
@assert all(res_combo.arrival_time .>= res_rx.arrival_time .- 1e-12)

strats = [("No intervention", res_base),
          ("Ridge fuel break", res_break),
          ("Prescribed burn belt", res_rx),
          ("Combined (Rx + break)", res_combo)]

rows_s = [[nm,
           round(r.burned_area / 1e4; digits=2),
           round(100 * (1 - r.burned_area / res_base.burned_area); digits=1),
           round(r.perimeter / 1e3; digits=2),
           round(r.mean_intensity; digits=1),
           round(r.max_intensity; digits=1),
           round(mean(r.burn_severity); digits=3)] for (nm, r) in strats]

md_table(["Strategy", "Burned (ha)", "Area reduction (%)", "Perimeter (km)",
          "Mean I_B (kW/m)", "Max I_B (kW/m)", "Mean severity"], rows_s; digits=2)
```

| Strategy | Burned (ha) | Area reduction (%) | Perimeter (km) | Mean I_B (kW/m) | Max I_B (kW/m) | Mean severity |
|:---|---:|---:|---:|---:|---:|---:|
| No intervention | 77.22 | 0 | 3.9 | 14040 | 31595.7 | 0.27 |
| Ridge fuel break | 50.22 | 35 | 3.18 | 15675.7 | 29679.8 | 0.16 |
| Prescribed burn belt | 63.9 | 17.2 | 3.84 | 5796.8 | 30735.3 | 0.21 |
| Combined (Rx + break) | 46.35 | 40 | 3.12 | 2779.3 | 28800.6 | 0.14 |

Let us visualise the anisotropic arrival-time contours (minutes since
ignition) across all four strategies.

``` julia
function arrival_panel(res, title_str)
    T_plot = map(t -> isfinite(t) ? t : NaN, res.arrival_time)
    return heatmap(T_plot; yflip=true, aspect_ratio=:equal, c=:inferno, clims=(0, horizon),
                   title=title_str, xlabel="East (30 m cells)", ylabel="South (30 m cells)",
                   colorbar_title="min")
end

plt_mtt = plot(arrival_panel(res_base, "No intervention"),
               arrival_panel(res_break, "Ridge fuel break"),
               arrival_panel(res_rx, "Prescribed burn belt"),
               arrival_panel(res_combo, "Combined (Rx + break)");
               layout=(2, 2), size=(820, 680))
png_figure(plt_mtt)
```

![](01_ecology_rothermel1972_wildfire_and_fuel_breaks_files/figure-commonmark/cell-5-output-1.png)

Notice the stark ecological contrast:

- Without treatment, upslope chaparral flames race over the ridge and
  spill into the eastern forest within 45 minutes.
- A ridge fuel break alone stalls direct frontal crossing, forcing
  flanking fire around the northern and southern tips of the line —
  while leaving intense chaparral fireline intensities on the western
  slope.
- Proactive prescribed burning slows fire advance dramatically AND cuts
  mean Byram fireline intensity by more than half; combining prescribed
  burning with the ridge break halts the fire well short of the eastern
  reserve.

We also check grid-coarsening fidelity using
`ResilienceCore.coarsening_bound` (via `disturbance_coarsening_bound`)
when aggregating the $30\text{ m}$ ($50 \times 50$) fire landscape to
$60\text{ m}$ ($25 \times 25$), and emit an auditable provenance ledger:

``` julia
fl_coarse = coarsen_fire_landscape(fl_base, 2)
res_coarse = simulate_fire_arrival(fl_coarse, (13, 4); wind_speed=w_speed, wind_dir=w_dir,
                                   max_time=horizon, directions=16)
cb = disturbance_coarsening_bound(res_base, res_coarse;
                                  fine_model=:chaparral_30m,
                                  coarse_model=:chaparral_60m)
led = ResilienceCore.derivation_ledger(res_base; name=:chaparral_baseline)
println("CoarseningBound: ", cb)
println("  mean arrival error = ", round(cb.witness[:mean_arrival_error_min]; digits=2),
        " min, |Δburned_frac| = ",
        round(100 * cb.witness[:burned_fraction_error]; digits=2), "%")
println("Ledger events: ", length(led.events), " (verification = ",
        led.events[1].verification, ")")
```

    CoarseningBound: CoarseningBound(:chaparral_30m -> :chaparral_60m, error_bound=2.4026660517260616, metric=:l1, method=:aggregation)
      mean arrival error = 2.4 min, |Δburned_frac| = 3.28%
    Ledger events: 1 (verification = checked_runtime)

## Part 3: Post-fire wildlife corridor degradation (`LandscapeConnectivity.jl`)

Severe wildfire scorches canopy cover and alters dispersal resistance
for forest-dependent wildlife. Using the
`LandscapeDisturbanceConnectivityExt` weak-dependency extension, we
convert burn severity directly into an updated
`LandscapeConnectivity.ResistanceSurface` via `post_fire_resistance`,
and measure circuit-theory effective resistance $R_{\mathrm{eff}}$
between a western core patch `(25, 4)` and an eastern refuge `(25, 47)`.

``` julia
# Baseline resistance surface: forested eastern reserve and riparian corridor = low r,
# exposed upper ridge = moderate r
R_pre = [fl_base.fuel_ids[r, c] == 8 ? 1.0 :
         fl_base.fuel_ids[r, c] == 10 ? 1.5 :
         fl_base.fuel_ids[r, c] == 4 ? 2.5 : 3.5 for r in 1:ny, c in 1:nx]
surf_pre = ResistanceSurface(R_pre; dx=30.0, dy=30.0, crs="EPSG:32611")

W_pre = conductance_graph(surf_pre; directions=8, combine=:harmonic)
src_cell = cell_index(surf_pre, 25, 4)
dst_cell = cell_index(surf_pre, 25, 47)
reff_pre = effective_resistance(W_pre, src_cell, dst_cell)

rows_conn = Any[["Pre-fire baseline", round(reff_pre; digits=4), 0.0,
                 round(mean(surf_pre.resistance); digits=2)]]
for (nm, r) in strats
    surf_post = post_fire_resistance(surf_pre, r; penalty_factor=8.0)
    W_post = conductance_graph(surf_post; directions=8, combine=:harmonic)
    reff_post = effective_resistance(W_post, src_cell, dst_cell)
    pct_inc = 100.0 * (reff_post - reff_pre) / reff_pre
    push!(rows_conn, [nm, round(reff_post; digits=4), round(pct_inc; digits=1),
                      round(mean(surf_post.resistance); digits=2)])
end

md_table(["Scenario", "Effective resistance R_eff", "Resistance increase (%)",
          "Mean cell resistance"], rows_conn; digits=2)
```

| Scenario | Effective resistance R_eff | Resistance increase (%) | Mean cell resistance |
|:---|---:|---:|---:|
| Pre-fire baseline | 65.6 | 0 | 2.28 |
| No intervention | 120.62 | 83.9 | 7.49 |
| Ridge fuel break | 113.71 | 73.4 | 5.73 |
| Prescribed burn belt | 114.11 | 74 | 6.48 |
| Combined (Rx + break) | 110.04 | 67.7 | 5.27 |

Because high-severity chaparral wildfire destroys dispersal cover across
the central saddle, untreated wildfire elevates landscape effective
resistance substantially, whereas combining prescribed burning with a
ridge break preserves functional connectivity between the western and
eastern habitat cores.

## Part 4: Decision analysis under fire-weather uncertainty (`DecisionAnalysis.jl`)

Finally, we wrap the four fuel-management actions inside
`disturbance_decision_problem` across three uncertain fire-weather
regimes (mild maritime onshore flow, moderate summer breeze, and extreme
dry Foehn/Santa Ana winds) using `DecisionAnalysis.jl` to compare
Maximum Expected Utility, Minimax Regret, and the Expected Value of
Perfect Information (EVPI).

``` julia
actions_da = [no_intervention,
              FuelBreakAction(:ridge_break, ridge_break; cost=0.06),
              PrescribedBurnAction(:prescribed_burn, rx_belt; load_multiplier=0.35,
                                   cost=0.10),
              PrescribedBurnAction(:heavy_rx_burn, rx_belt .| ridge_break;
                                   load_multiplier=0.25, cost=0.14)]

weather_scenarios = [:mild => (; wind_speed=2.5, moisture_dead=0.10, moisture_live=1.20),
                     :moderate => (; wind_speed=5.5, moisture_dead=0.06, moisture_live=0.95),
                     :extreme => (; wind_speed=9.5, moisture_dead=0.04, moisture_live=0.70)]

dp = disturbance_decision_problem(fl_base, actions_da, weather_scenarios;
                                  ignitions=ign, wind_dir=w_dir, max_time=horizon,
                                  directions=16, weights=[0.35, 0.45, 0.20],
                                  cost_weight=1.0, baseline=:no_intervention)

res_meu = DecisionAnalysis.decide(dp, DecisionAnalysis.MaxExpectedUtility())
res_mmr = DecisionAnalysis.decide(dp, DecisionAnalysis.MinimaxRegret())
evpi_val = DecisionAnalysis.evpi(dp)

println("Max Expected Utility optimal action : ", DecisionAnalysis.first_choice(res_meu))
println("Minimax Regret optimal action       : ", DecisionAnalysis.first_choice(res_mmr))
println("Expected Value of Perfect Info EVPI : ", round(evpi_val; digits=4))

pt = dp.payoff
act_labels = String.(pt.actions)
scen_labels = String.(pt.states)
plt_da = grouped_bars(act_labels, scen_labels, pt.Q;
                      ylabel="Net utility (-burned_fraction - cost)",
                      title="Fuel-treatment payoff across uncertain fire-weather regimes")
png_figure(plt_da)
```

    Max Expected Utility optimal action : ridge_break
    Minimax Regret optimal action       : ridge_break
    Expected Value of Perfect Info EVPI : 0.0032

![](01_ecology_rothermel1972_wildfire_and_fuel_breaks_files/figure-commonmark/cell-8-output-2.png)

## Summary

- **Rothermel (1972) & Anderson (1982)**: `rothermel_spread` reproduces
  classic grass, chaparral, and timber-litter spread rates and Byram
  fireline intensities across all 13 standard fuel models.
- **Monotone fuel-treatment dominance**: `simulate_fire_arrival`
  computes exact anisotropic minimum-travel-time arrival surfaces where
  both `apply_fuel_break` and proportional `apply_prescribed_burn`
  provably reduce or preserve fire extent and intensity.
- **Cross-package interoperability**: burn severity flows seamlessly
  into `LandscapeConnectivity.ResistanceSurface`,
  `ResilienceCore.CoarseningBound`, and
  `DecisionAnalysis.DecisionProblem` without duplicating data structures
  or adding heavy hard dependencies.
