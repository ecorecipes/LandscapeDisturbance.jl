# Spatial land-use change (Verburg et al. 2002 CLUE-S), Weibull fire regimes, and robust conservation planning
Simon Frost

- [About this case study](#about-this-case-study)
- [Part 1: Empirical Markov LUCC transitions over 30
  years](#part-1-empirical-markov-lucc-transitions-over-30-years)
- [Part 2: Verburg et al. (2002) CLUE-S spatial land-use
  allocation](#part-2-verburg-et-al-2002-clue-s-spatial-land-use-allocation)
- [Part 3: Weibull fire-return-interval risk & ecosystem recovery
  debt](#part-3-weibull-fire-return-interval-risk--ecosystem-recovery-debt)
- [Part 4: Multi-scenario robust reserve selection
  (`ConservationPlanning.jl`)](#part-4-multi-scenario-robust-reserve-selection-conservationplanningjl)
- [Summary](#summary)

## About this case study

Long-term reserve networks face compound landscape disturbances —
gradual land-use / land-cover change (LUCC) driven by agricultural
expansion or forest recovery, overlaid with recurrent stochastic
wildfires:

1.  **Verburg et al. (2002)** (*“Modeling the spatial dynamics of
    regional land use: the CLUE-S model”*, *Environmental Management*
    30:391–405) couple non-spatial land-use demands (here projected by
    empirical Markov chains) with spatially explicit suitability layers,
    conversion elasticities, and transition restrictions via iterative
    competitive-advantage multipliers.
2.  **Johnson & Gutsell (1994)** (*“Fire frequency models, methods and
    interpretations”*, *Advances in Ecological Research* 25:239–287)
    model stand-level fire-return intervals with maximum-likelihood
    Weibull survival distributions, capturing age-dependent flammability
    ($c > 1$) and right-censored stand ages.
3.  **Moreno-Mateos et al. (2017)** and **Ingrisch & Bahn (2018)**
    summarise post-disturbance ecosystem trajectories through resistance
    drop, engineering recovery time, latitude, and cumulative recovery
    debt.

This case study couples all three frameworks live in
`LandscapeDisturbance.jl` over a 30-year horizon on a $20 \times 20$
conservation planning landscape ($400$ planning units), comparing an
**Agricultural Expansion** pathway against a **Reforestation** pathway
and flowing the resulting spatial persistence scenarios directly into
`ConservationPlanning.jl` (`with_scenarios`) for exact mixed-integer
linear programming (`HiGHS`) robust reserve design.

## Part 1: Empirical Markov LUCC transitions over 30 years

We consider a $20 \times 20$ mixed conservation region ($400$ planning
units) with four land-cover classes: `1 = Forest`, `2 = Shrubland`,
`3 = Agriculture`, and `4 = Urban`. From two historical decadal
land-cover surveys ($t_0 = 2000$, $t_1 = 2010$), we fit an empirical
Markov transition model via `fit_markov_lucc` and project class areas
across three decades (30 years, 3 decadal steps) under two contrasting
macroeconomic scenarios:

- **Agricultural expansion (BAU)**: empirical decadal transition matrix
  driven by active forest clearing and urban fringe growth.
- **Reforestation policy**: policy transition matrix curbing forest
  clearing and promoting marginal-agriculture succession back to
  shrubland and secondary forest.

``` julia
using ConservationPlanning
using HiGHS
using LandscapeDisturbance
using Plots
using Random
using ResilienceCore
using Statistics
include(joinpath("..", "_common.jl"))

ny, nx = 20, 20
N = ny * nx

# Historical 2000 land-cover map: western highland forest, central shrubland/ag, eastern urban edge
map_2000 = Matrix{Int}(undef, ny, nx)
for c in 1:nx, r in 1:ny
    if c <= 9
        map_2000[r, c] = 1        # Forest
    elseif c <= 14
        map_2000[r, c] = (r <= 12) ? 2 : 3   # Shrubland / Agriculture
    elseif c <= 18
        map_2000[r, c] = 3        # Agriculture
    else
        map_2000[r, c] = 4        # Urban
    end
end

# Synthetic 2010 observed map reflecting 10 years of agricultural & urban expansion
rng = Xoshiro(2026)
P_obs_gen = [0.80 0.08 0.10 0.02;
             0.06 0.72 0.18 0.04;
             0.03 0.05 0.84 0.08;
             0.00 0.00 0.01 0.99]
map_2010 = copy(map_2000)
for i in eachindex(map_2000)
    u = map_2000[i]
    p = P_obs_gen[u, :]
    r_draw = rand(rng)
    acc_p = 0.0
    for k in 1:4
        acc_p += p[k]
        if r_draw <= acc_p
            map_2010[i] = k
            break
        end
    end
end

mk_bau = fit_markov_lucc(map_2000, map_2010; classes=1:4,
                         class_names=[:forest, :shrub, :agriculture, :urban])

# Reforestation policy transition matrix (per decade)
P_reforest = [0.94 0.04 0.01 0.01;
              0.24 0.68 0.06 0.02;
              0.10 0.16 0.71 0.03;
              0.00 0.00 0.01 0.99]

s_2010 = Float64.(mk_bau.final_counts)
traj_bau = project_markov_trajectory(mk_bau, s_2010, 3)     # 2010 -> 2020 -> 2030 -> 2040
traj_ref = project_markov_trajectory(P_reforest, s_2010, 3)

# Verify exact Chapman-Kolmogorov semigroup identity & area conservation
@assert project_markov_lucc(mk_bau, project_markov_lucc(mk_bau, s_2010, 1), 2) ≈
        vec(traj_bau[4, :]) atol=1e-12
@assert sum(traj_bau[4, :]) ≈ N atol=1e-11
@assert sum(traj_ref[4, :]) ≈ N atol=1e-11

rows_mk = [[String(mk_bau.class_names[k]),
            round(s_2010[k]; digits=1),
            round(traj_bau[4, k]; digits=1),
            round(traj_ref[4, k]; digits=1)] for k in 1:4]
md_table(["Land-cover class", "2010 cells", "2040 Ag-expansion", "2040 Reforestation"],
         rows_mk; digits=1)
```

| Land-cover class | 2010 cells | 2040 Ag-expansion | 2040 Reforestation |
|:-----------------|-----------:|------------------:|-------------------:|
| forest           |        144 |              80.8 |              195.9 |
| shrub            |         64 |                55 |               68.4 |
| agriculture      |        136 |               156 |                 63 |
| urban            |         56 |             108.2 |               72.7 |

``` julia
decades = [2010, 2020, 2030, 2040]
p_bau = plot(decades, traj_bau; label=["Forest" "Shrub" "Agriculture" "Urban"],
             marker=:circle, xlabel="Year", ylabel="Landscape area (cells)",
             title="Markov 30-year trajectory: Ag expansion", ylims=(0, 240))
p_ref = plot(decades, traj_ref; label=["Forest" "Shrub" "Agriculture" "Urban"],
             marker=:circle, xlabel="Year", ylabel="Landscape area (cells)",
             title="Markov 30-year trajectory: Reforestation", ylims=(0, 240))
plt_mk = plot(p_bau, p_ref; layout=(1, 2), size=(880, 370))
png_figure(plt_mk)
```

![](03_ecology_verburg2002_clues_lucc_and_conservation_files/figure-commonmark/cell-3-output-1.png)

## Part 2: Verburg et al. (2002) CLUE-S spatial land-use allocation

We now translate the 2040 non-spatial Markov demands into explicit
$20 \times 20$ spatial land-cover maps using `simulate_clues_lucc`,
incorporating biophysical suitability maps (elevation/slope favour
upland forest; flatter central soils favour agriculture; eastern road
proximity favours urban expansion), conversion elasticities
(`[0.18, 0.08, 0.12, 0.55]`), and an irreversible urban conversion rule
(`transition_allowed[4, 1:3] = false`).

``` julia
suit_forest = [clamp(0.88 - 0.65 * (c / nx) + 0.10 * sin(0.4 * r) + 0.05 * cos(0.3 * c),
                     0.02, 0.98) for r in 1:ny, c in 1:nx]
suit_shrub = [clamp(0.55 + 0.25 * sin(pi * c / nx) - 0.15 * (r / ny) + 0.06 * cos(0.5 * r),
                    0.02, 0.98) for r in 1:ny, c in 1:nx]
suit_ag = [clamp(0.20 + 0.60 * sin(pi * (c - 1) / nx) + 0.20 * (r / ny) + 0.04 * sin(0.6 * c),
                 0.02, 0.98) for r in 1:ny, c in 1:nx]
suit_urban = [clamp(0.05 + 0.85 * ((c / nx)^2) + 0.06 * (r / ny), 0.01, 0.99)
              for r in 1:ny, c in 1:nx]

suits = [suit_forest, suit_shrub, suit_ag, suit_urban]
elas = [0.18, 0.08, 0.12, 0.55]
allowed = Bool[true true true true;
               true true true true;
               true true true true;
               false false false true]   # urban footprint cannot revert

dem_2040_bau = vec(traj_bau[4, :])
dem_2040_ref = vec(traj_ref[4, :])

clues_bau = simulate_clues_lucc(map_2010, suits, dem_2040_bau;
                                elasticity=elas, transition_allowed=allowed, tol=0.01)
clues_ref = simulate_clues_lucc(map_2010, suits, dem_2040_ref;
                                elasticity=elas, transition_allowed=allowed, tol=0.01)

println("CLUE-S Ag-expansion : converged=", clues_bau.converged,
        ", iters=", clues_bau.iterations,
        ", max rel err=", round(100 * maximum(abs.(clues_bau.relative_errors)); digits=2),
        "%, changed=", round(100 * clues_bau.change_fraction; digits=1), "%")
println("CLUE-S Reforestation: converged=", clues_ref.converged,
        ", iters=", clues_ref.iterations,
        ", max rel err=", round(100 * maximum(abs.(clues_ref.relative_errors)); digits=2),
        "%, changed=", round(100 * clues_ref.change_fraction; digits=1), "%")

cmap_lu = cgrad([:forestgreen, :yellowgreen, :gold, :slategray], 4; categorical=true)
p_m0 = heatmap(map_2010; yflip=true, aspect_ratio=:equal, c=cmap_lu, clims=(0.5, 4.5),
               title="2010 Baseline", xlabel="East", ylabel="South", colorbar=false)
p_mb = heatmap(clues_bau.allocated_map; yflip=true, aspect_ratio=:equal, c=cmap_lu,
               clims=(0.5, 4.5), title="2040 Ag expansion", xlabel="East", ylabel="South",
               colorbar=false)
p_mr = heatmap(clues_ref.allocated_map; yflip=true, aspect_ratio=:equal, c=cmap_lu,
               clims=(0.5, 4.5), title="2040 Reforestation", xlabel="East", ylabel="South",
               colorbar_title="1:For 2:Shr 3:Ag 4:Urb")
plt_clues = plot(p_m0, p_mb, p_mr; layout=(1, 3), size=(940, 320))
png_figure(plt_clues)
```

    CLUE-S Ag-expansion : converged=true, iters=13, max rel err=0.81%, changed=41.8%
    CLUE-S Reforestation: converged=true, iters=7, max rel err=0.97%, changed=25.2%

![](03_ecology_verburg2002_clues_lucc_and_conservation_files/figure-commonmark/cell-4-output-2.png)

## Part 3: Weibull fire-return-interval risk & ecosystem recovery debt

Land-use change is not the only threat to protected stands: historical
fire-scar records from the upland forest belt (14 complete fire-return
intervals plus 4 right-censored old-growth stands) obey an
age-increasing Weibull hazard (**Johnson & Gutsell 1994**). We fit the
exact right-censored Weibull MLE with `fit_fire_regime_weibull`, compute
30-year conditional burn probabilities for young vs. mature stands, and
evaluate post-fire canopy recovery metrics
(`disturbance_recovery_metrics`) contrasting a mild prescribed fire
against a severe crown-scorching wildfire.

``` julia
fri_obs = [16.0, 21.0, 24.5, 29.0, 33.0, 36.5, 40.0, 44.0, 49.0, 54.0, 61.0, 68.0, 74.0,
           85.0, 52.0, 65.0, 78.0, 92.0]
fri_cens = vcat(falses(14), trues(4))

regime = fit_fire_regime_weibull(fri_obs; censored=fri_cens)
p_burn_young = fire_burn_probability(regime, 30.0; age=5.0)
p_burn_old = fire_burn_probability(regime, 30.0; age=55.0)

# Post-fire canopy biomass recovery (years 0..25, disturbance at year 5 -> index 6)
yrs = collect(0:25)
ts_mild = [i <= 5 ? 100.0 : 100.0 - 28.0 * exp(-0.38 * (i - 6)) for i in 1:26]
ts_severe = [i <= 5 ? 100.0 : 100.0 - 78.0 * exp(-0.14 * (i - 6)) for i in 1:26]

rec_mild = disturbance_recovery_metrics(ts_mild, 6; recovery_fraction=0.95, dt=1.0)
rec_severe = disturbance_recovery_metrics(ts_severe, 6; recovery_fraction=0.95, dt=1.0)

rows_rec = [
    ["Weibull fire cycle (scale b, yr)", round(regime.scale; digits=2), "-"],
    ["Weibull shape c (>1 age-increasing)", round(regime.shape; digits=3), "-"],
    ["Mean / Median FRI (yr)", "$(round(regime.mean_interval; digits=1)) / $(round(regime.median_interval; digits=1))", "-"],
    ["30-yr burn prob (age 5 vs 55 yr)", "$(round(100 * p_burn_young; digits=1))% vs $(round(100 * p_burn_old; digits=1))%", "-"],
    ["Resistance drop (biomass units)", round(rec_mild.resistance_drop; digits=1),
     round(rec_severe.resistance_drop; digits=1)],
    ["95% recovery time (yr)", round(rec_mild.recovery_time; digits=1),
     rec_severe.recovered ? round(rec_severe.recovery_time; digits=1) : "> 20 (unrecovered)"],
    ["Recovery debt (Moreno-Mateos 2017)", round(rec_mild.recovery_debt; digits=1),
     round(rec_severe.recovery_debt; digits=1)],
]
md_table(["Metric", "Mild fire / Fire regime", "Severe wildfire"], rows_rec; digits=2)
```

| Metric | Mild fire / Fire regime | Severe wildfire |
|:---|---:|---:|
| Weibull fire cycle (scale b, yr) | 63.31 | \- |
| Weibull shape c (\>1 age-increasing) | 2.11 | \- |
| Mean / Median FRI (yr) | 56.1 / 53.2 | \- |
| 30-yr burn prob (age 5 vs 55 yr) | 24.5% vs 67.4% | \- |
| Resistance drop (biomass units) | 28 | 78 |
| 95% recovery time (yr) | 8 | \> 20 (unrecovered) |
| Recovery debt (Moreno-Mateos 2017) | 88.5 | 565.5 |

``` julia
plt_rec = plot(yrs, ts_mild; label="Mild surface fire (debt = $(round(rec_mild.recovery_debt; digits=0)))",
               xlabel="Years", ylabel="Canopy biomass (% of baseline)",
               title="Post-fire resistance, recovery time, and recovery debt")
plot!(plt_rec, yrs, ts_severe;
      label="Severe wildfire (debt = $(round(rec_severe.recovery_debt; digits=0)))")
hline!(plt_rec, [95.0]; linestyle=:dash, color=:gray, label="95% recovery reference")
png_figure(plt_rec)
```

![](03_ecology_verburg2002_clues_lucc_and_conservation_files/figure-commonmark/cell-6-output-1.png)

## Part 4: Multi-scenario robust reserve selection (`ConservationPlanning.jl`)

Finally, we connect our LUCC and wildfire forecasts live into
**`ConservationPlanning.jl`** for three threatened biodiversity features
across the $400$ planning units:

- **Feature 1 (`old_forest_owl`)**: strictly forest-dependent, highly
  sensitive to both deforestation and wildfire ($\alpha_1 = 0.95$).
- **Feature 2 (`chaparral_warbler`)**: inhabits forest and shrubland,
  moderately sensitive to fire ($\alpha_2 = 0.70$).
- **Feature 3 (`riparian_salamander`)**: concentrated along
  central-north upland streams, sensitive to habitat conversion
  ($\alpha_3 = 0.85$).

We construct four combined 2040 persistence scenarios via
`disturbance_risk_scenarios` (attaching them to `ConservationProblem`
via `ConservationPlanning.with_scenarios` with fixed scenario weights
`[0.30, 0.25, 0.25, 0.20]`):

1.  `ag_expansion`: 2040 CLUE-S Agricultural Expansion map (habitat
    classes `{1, 2}`).
2.  `reforestation`: 2040 CLUE-S Reforestation map (habitat classes
    `{1, 2}`).
3.  `upland_wildfire`: severe anisotropic MTT wildfire igniting in the
    northwest uplands.
4.  `compound_ag_fire`: simultaneous Agricultural Expansion plus upland
    wildfire.

We solve two exact MILPs via `HiGHS.Optimizer` under a fixed
conservation budget of $B = 90$ cost units: (a) a **Naive baseline**
plan ignoring future disturbance (`MinShortfallObjective`), and (b) a
**Disturbance-robust** plan minimising worst-case shortfall across all
four future scenarios (`RobustMinShortfallObjective`, which protects
against the worst-case scenario regardless of the scenario weights).

``` julia
# Baseline biodiversity representation across the 400 planning units
rep_base = zeros(Float64, N, 3)
costs_pu = zeros(Float64, N)
lin = LinearIndices((ny, nx))
for c in 1:nx, r in 1:ny
    i = lin[r, c]
    lu = map_2010[r, c]
    # Forest owl: western/northern intact forest
    rep_base[i, 1] = lu == 1 ? (0.4 + 0.6 * (1.0 - r / (ny + 1))) : 0.05
    # Shrubland/forest warbler: central & northern mosaic
    rep_base[i, 2] = (lu in (1, 2)) ? (0.3 + 0.7 * sin(pi * c / nx)) : 0.08
    # Riparian salamander: mid-west to north-east headwater corridor
    rep_base[i, 3] = (lu in (1, 2)) ? exp(-((r - 7.0)^2) / 36.0) : 0.10
    # Land acquisition cost increases sharply near eastern urban edge
    costs_pu[i] = 0.6 + 2.4 * ((c / nx)^2)
end

# Simulate an upland wildfire across the 20x20 landscape
fuel_lu = [map_2010[r, c] == 1 ? 10 :
           map_2010[r, c] == 2 ? 4 :
           map_2010[r, c] == 3 ? 1 : 0 for r in 1:ny, c in 1:nx]
fl_cons = FireLandscape(fuel_lu; dx=120.0, dy=120.0, moisture_dead=0.05, moisture_live=0.85)
fire_upland = simulate_fire_arrival(fl_cons, (5, 3); wind_speed=6.0, wind_dir=-0.25,
                                    max_time=40.0, directions=16)

# Compound Ag-expansion + wildfire severity risk vector in [0, 1]
ag_loss = Float64[clues_bau.allocated_map[i] in (1, 2) ? 0.0 : 1.0 for i in 1:N]
compound_sev = clamp.(max.(ag_loss, vec(fire_upland.burn_severity)), 0.0, 1.0)

prob_base = ConservationProblem(costs_pu, rep_base;
                                feature_names=[:old_forest_owl, :chaparral_warbler,
                                               :riparian_salamander],
                                targets=RelativeTarget(0.35))

# Attach multi-scenario LUCC + wildfire ensemble via LandscapeDisturbanceConservationPlanningExt
prob_scen = disturbance_risk_scenarios(prob_base,
                                       [clues_bau, clues_ref, fire_upland, compound_sev];
                                       sensitivity=[0.95, 0.70, 0.85],
                                       habitat_classes=[1, 2],
                                       scenario_names=[:ag_expansion, :reforestation,
                                                       :upland_wildfire, :compound_ag_fire],
                                       scenario_weights=[0.30, 0.25, 0.25, 0.20])

budget = 90.0
sol_naive = solve_plan(prob_base, MinShortfallObjective(budget); optimizer=HiGHS.Optimizer)
sol_robust = solve_plan(prob_scen, RobustMinShortfallObjective(budget);
                        optimizer=HiGHS.Optimizer)

# Evaluate worst-case and scenario-by-scenario target shortfalls of both reserve networks
t_abs = resolve_targets(prob_base)
function scenario_shortfall(R_mat, x, targets)
    achieved = vec(R_mat' * x)
    return sum(max.(0.0, targets .- achieved) ./ max.(1e-9, targets))
end

rows_cp = Any[]
sf_naive_map = Dict{Symbol, Float64}()
sf_robust_map = Dict{Symbol, Float64}()
for (s, nm) in enumerate(prob_scen.scenario_names)
    Rs = prob_scen.scenarios[s]
    sf_n = scenario_shortfall(Rs, sol_naive.selected, t_abs)
    sf_r = scenario_shortfall(Rs, sol_robust.selected, t_abs)
    sf_naive_map[nm] = sf_n
    sf_robust_map[nm] = sf_r
    red_str = sf_n < 1e-3 ? "-" : round(100 * (sf_n - sf_r) / sf_n; digits=1)
    push!(rows_cp, [nm, round(sf_n; digits=3), round(sf_r; digits=3), red_str])
end
max_n = maximum(scenario_shortfall(Rs, sol_naive.selected, t_abs)
                for Rs in prob_scen.scenarios)
max_r = maximum(scenario_shortfall(Rs, sol_robust.selected, t_abs)
                for Rs in prob_scen.scenarios)
push!(rows_cp, ["Worst-case across scenarios", round(max_n; digits=3),
                round(max_r; digits=3),
                round(100 * (max_n - max_r) / max(max_n, 1e-9); digits=1)])

md_table(["2040 Disturbance scenario", "Naive plan shortfall",
          "Robust plan shortfall", "Shortfall reduction (%)"], rows_cp; digits=3)
```

| 2040 Disturbance scenario | Naive plan shortfall | Robust plan shortfall | Shortfall reduction (%) |
|:---|---:|---:|---:|
| `ag_expansion` | 0.885 | 0 | 100 |
| `reforestation` | 0.001 | 0 | 100 |
| `upland_wildfire` | 0.019 | 0 | 100 |
| `compound_ag_fire` | 0.928 | 0 | 100 |
| Worst-case across scenarios | 0.928 | 0 | 100 |

``` julia
sel_n = reshape(sol_naive.selected, ny, nx)
sel_r = reshape(sol_robust.selected, ny, nx)

p_rn = heatmap(sel_n; yflip=true, aspect_ratio=:equal, c=:Greens, clims=(0, 1),
               title="Naive reserve (cost=$(round(sol_naive.cost; digits=1)))",
               xlabel="East", ylabel="South", colorbar=false)
p_rr = heatmap(sel_r; yflip=true, aspect_ratio=:equal, c=:Greens, clims=(0, 1),
               title="Robust reserve (cost=$(round(sol_robust.cost; digits=1)))",
               xlabel="East", ylabel="South", colorbar=false)
p_fs = heatmap(fire_upland.burn_severity; yflip=true, aspect_ratio=:equal, c=:inferno,
               clims=(0, 1), title="Upland wildfire burn severity",
               xlabel="East", ylabel="South")
plt_cp = plot(p_rn, p_rr, p_fs; layout=(1, 3), size=(940, 320))
png_figure(plt_cp)
```

![](03_ecology_verburg2002_clues_lucc_and_conservation_files/figure-commonmark/cell-8-output-1.png)

The naive reserve concentrates acquisition in low-cost central forest
and shrubland blocks that are cleared under the 2040
agricultural-expansion pathway, leaving large shortfalls under
`:ag_expansion` (0.885) and `:compound_ag_fire` (0.928). By contrast,
the localized northwestern `:upland_wildfire` footprint alone induces
only a small shortfall (0.019), and `:reforestation` incurs negligible
shortfall (0.001). Shifting acquisitions westward into persistent forest
blocks away from the agricultural-conversion frontier — while also
routing around the localized wildfire scar — allows the
disturbance-robust reserve to cut worst-case biodiversity shortfall from
0.928 to 0 at the exact same conservation budget ($B = 90$).

## Summary

- **Markov + CLUE-S**: `fit_markov_lucc`, `project_markov_lucc`, and
  `simulate_clues_lucc` reproduce Verburg et al. (2002)
  demand-constrained spatial land-use trajectories while strictly
  preserving landscape area and irreversible urban boundaries.
- **Weibull FRI & recovery debt**: `fit_fire_regime_weibull` and
  `disturbance_recovery_metrics` quantify age-increasing wildfire
  hazards and post-fire ecological recovery debt.
- **End-to-end conservation integration**: `disturbance_risk_scenarios`
  bridges wildfire and LUCC forecasts straight into
  `ConservationPlanning.with_scenarios` for exact scenario-robust
  spatial reserve optimisation.
