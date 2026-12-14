# Catchment hydrology (Barnes et al. 2014; Tarboton 1997), post-fire storm runoff, and dendritic river connectivity
Simon Frost

- [About this case study](#about-this-case-study)
- [Part 1: Priority-Flood depression filling and $D_\infty$ vs. D8 flow
  accumulation](#part-1-priority-flood-depression-filling-and-d_infty-vs-d8-flow-accumulation)
- [Part 2: Horton–Strahler stream hierarchy and export to
  `LandscapeConnectivity.RiverNetwork`](#part-2-hortonstrahler-stream-hierarchy-and-export-to-landscapeconnectivityrivernetwork)
- [Part 3: Pre-fire vs. post-fire SCS-CN and Green–Ampt storm
  runoff](#part-3-pre-fire-vs-post-fire-scs-cn-and-greenampt-storm-runoff)
- [Summary](#summary)

## About this case study

Hydrological routing turns a raw digital elevation model (DEM) into
physically grounded catchment structure, soil-moisture gradients, storm
hydrographs, and stream-network connectivity:

1.  **Barnes, Lehman & Mulla (2014)** (*“Priority-Flood: An optimal
    depression-filling and watershed-labeling algorithm for digital
    elevation models”*, *Computers & Geosciences* 62:117–127) remove
    artificial pits and sinks in $O(N \log N)$ time as an exact
    idempotent closure operator on DEM rasters.
2.  **O’Callaghan & Mark (1984)** (D8 steepest-descent) and **Tarboton
    (1997)** (*“A new method for the determination of flow directions
    and upslope areas in grid digital elevation models”*, *Water
    Resources Research* 33:309–319, continuous-angle $D_\infty$) route
    upslope drainage across terrain facets while conserving total
    catchment mass identically.
3.  **Beven & Kirkby (1979)** TOPMODEL Topographic Wetness Index
    ($\mathrm{TWI} = \ln(\alpha / \tan\beta)$), **Horton–Strahler**
    channel hierarchy, **USDA NRCS SCS Curve Number** runoff, and
    **Green & Ampt (1911)** infiltration couple topographic convergence
    to post-wildfire storm runoff and aquatic barrier connectivity.

This case study executes the entire hydrological pipeline live in
`LandscapeDisturbance.jl`: Priority-Flood conditioning on a
$50 \times 50$ mountain watershed with carved depressions, $D_\infty$
versus D8 flow accumulation and TWI, Horton–Strahler stream delineation,
pre-fire versus post-fire SCS-CN and Green–Ampt storm hydrographs with
riparian buffer mitigation, and direct export of the delineated channel
DAG into `LandscapeConnectivity.RiverNetwork` for fish-passage barrier
prioritisation.

## Part 1: Priority-Flood depression filling and $D_\infty$ vs. D8 flow accumulation

We construct a $50 \times 50$ ($1.5\text{ km} \times 1.5\text{ km}$,
$30\text{ m}$ cell size) branched mountain catchment draining southward
toward a single main valley outlet, and deliberately carve three
topographic depressions (an upper cirque tarn and two mid-valley pits)
to exercise `fill_depressions` (Barnes et al. 2014).

``` julia
using EcologicalInterfaces
using LandscapeConnectivity
using LandscapeDisturbance
using Plots
using ResilienceCore
using Statistics
include(joinpath("..", "_common.jl"))

function build_mountain_catchment()
    ny, nx = 50, 50
    Z = Matrix{Float64}(undef, ny, nx)
    for c in 1:nx, r in 1:ny
        # Regional southward tilt toward row 50
        base = 420.0 + 4.8 * (ny - r)
        # Main valley along col 25 + 4 branching tributary ravines (producing Strahler 1..3)
        d_main = abs(c - 25.0)
        d_w1 = r <= 38 ? abs((c - 13.0) - 0.55 * max(0.0, r - 16.0)) : 99.0
        d_e1 = r <= 38 ? abs((c - 37.0) + 0.55 * max(0.0, r - 16.0)) : 99.0
        d_w2 = r <= 24 ? abs((c - 6.0) - 0.55 * max(0.0, r - 6.0)) : 99.0
        d_e2 = r <= 24 ? abs((c - 44.0) + 0.55 * max(0.0, r - 6.0)) : 99.0
        valley = min(d_main, 0.88 * d_w1 + 1.2, 0.88 * d_e1 + 1.2,
                     0.92 * d_w2 + 2.4, 0.92 * d_e2 + 2.4)
        # Gentle ridge undulation + micro-relief
        ridge = 2.6 * valley + 0.045 * valley^2 + 3.0 * sin(0.22 * r) * cos(0.25 * c)
        Z[r, c] = base + ridge + 0.03 * c
    end
    # Carve three closed depressions (pits/tarns)
    Z[12:14, 15:17] .-= 18.0
    Z[24:26, 24:26] .-= 14.0
    Z[18:19, 34:35] .-= 12.0
    return ElevationGrid(Z; dx=30.0, dy=30.0, crs="EPSG:32610")
end

dem_raw = build_mountain_catchment()
dem_filled = fill_depressions(dem_raw; epsilon=0.0)
dem_filled_twice = fill_depressions(dem_filled; epsilon=0.0)

# Exact Barnes et al. (2014) closure-operator verification
fill_depth = dem_filled.elevation .- dem_raw.elevation
@assert all(fill_depth .>= 0.0)
@assert dem_filled_twice == dem_filled

fdir_d8 = flow_direction_d8(dem_filled)
fdir_dinf = flow_direction_dinf(dem_filled)
acc_d8 = flow_accumulation(fdir_d8)
acc_dinf = flow_accumulation(fdir_dinf)
terr = terrain_slope_aspect(dem_filled; units=:radians, border=:replicate)
twi_dinf = topographic_wetness_index(acc_dinf, terr.slope; dx=30.0)

# Verify exact outlet mass conservation for both D8 and D-infinity
out_d8 = findall(==(0), fdir_d8.target)
out_dinf = findall(i -> fdir_dinf.target1[i] == 0 && fdir_dinf.target2[i] == 0,
                   eachindex(fdir_dinf.target1))

rows_hyd = [
    ["Raw DEM pits filled (cells)", count(>(0.0), fill_depth)],
    ["Max depression fill depth (m)", round(maximum(fill_depth); digits=2)],
    ["Total catchment cells", length(dem_filled.elevation)],
    ["D8 outlet mass sum (cells)", round(sum(acc_d8[out_d8]); digits=6)],
    ["D-infinity outlet mass sum (cells)", round(sum(acc_dinf[out_dinf]); digits=6)],
    ["Peak D8 accumulation (cells)", round(maximum(acc_d8); digits=1)],
    ["Peak D-infinity accumulation (cells)", round(maximum(acc_dinf); digits=1)],
    ["Mean / Max TWI", "$(round(mean(twi_dinf); digits=2)) / $(round(maximum(twi_dinf); digits=2))"],
]
md_table(["Hydrological diagnostic", "Value"], rows_hyd; digits=2)
```

| Hydrological diagnostic              |        Value |
|:-------------------------------------|-------------:|
| Raw DEM pits filled (cells)          |           17 |
| Max depression fill depth (m)        |        11.28 |
| Total catchment cells                |         2500 |
| D8 outlet mass sum (cells)           |         2500 |
| D-infinity outlet mass sum (cells)   |         2500 |
| Peak D8 accumulation (cells)         |         2500 |
| Peak D-infinity accumulation (cells) |         2500 |
| Mean / Max TWI                       | 7.29 / 13.74 |

Let us compare log-transformed D8 versus Tarboton $D_\infty$ flow
accumulation, the Priority-Flood depression depth map, and the Beven &
Kirkby (1979) Topographic Wetness Index side by side.

``` julia
p1 = heatmap(dem_filled.elevation; yflip=true, aspect_ratio=:equal, c=:terrain,
             title="Conditioned DEM (m)", xlabel="East", ylabel="South")
p2 = heatmap(log10.(acc_d8); yflip=true, aspect_ratio=:equal, c=:Blues,
             title="D8 log10(Flow Acc)", xlabel="East", ylabel="South")
p3 = heatmap(log10.(acc_dinf); yflip=true, aspect_ratio=:equal, c=:Blues,
             title="Tarboton D-inf log10(Flow Acc)", xlabel="East", ylabel="South")
p4 = heatmap(twi_dinf; yflip=true, aspect_ratio=:equal, c=:viridis,
             title="Beven-Kirkby TWI", xlabel="East", ylabel="South")

plt_hyd = plot(p1, p2, p3, p4; layout=(2, 2), size=(820, 680))
png_figure(plt_hyd)
```

![](02_ecology_tarboton1997_catchment_hydrology_and_runoff_files/figure-commonmark/cell-3-output-1.png)

Notice Tarboton (1997)’s hallmark advantage: on divergent upper
hillslopes, D8 collapses flow onto rigid $45^\circ$ stripes, whereas
continuous-angle $D_\infty$ distributes upslope area smoothly across
curved hillslopes while converging into identical main channels and
preserving exact total catchment mass ($2500.0$ cells at the outlets).

## Part 2: Horton–Strahler stream hierarchy and export to `LandscapeConnectivity.RiverNetwork`

We delineate stream channels at a contributing-area threshold of $35$
cells ($3.15\text{ ha}$), compute exact Horton–Strahler orders,
delineate the contributing watershed above the main outlet, and export
the channel DAG directly into `LandscapeConnectivity.RiverNetwork` via
`hydrology_to_river_network`.

``` julia
sn = delineate_streams(fdir_d8, acc_d8; threshold=35.0)
_, main_out_idx = findmax(acc_d8)
ws_mask = delineate_watershed(fdir_d8, main_out_idx)

max_ord = maximum(sn.strahler)
ord_counts = [count(==(o), sn.reach_orders) for o in 1:max_ord]
ord_lens = [sum(sn.reach_lengths[i] for i in eachindex(sn.reach_lengths)
                if sn.reach_orders[i] == o; init=0.0) for o in 1:max_ord]

rows_st = [[o, ord_counts[o], round(ord_lens[o] / 1e3; digits=2)] for o in 1:max_ord]
md_table(["Strahler order", "Number of reaches", "Total reach length (km)"], rows_st;
         digits=2)
```

| Strahler order | Number of reaches | Total reach length (km) |
|:---------------|------------------:|------------------------:|
| 1              |                 9 |                    4.22 |
| 2              |                 4 |                    1.76 |
| 3              |                 2 |                    0.42 |

Now we convert `sn` live into a `LandscapeConnectivity.RiverNetwork`,
place four partial culverts / post-fire debris-flow barriers on directed
network edges `1:4` (with graded upstream fish passabilities
`0.20, 0.30, 0.40, 0.50`, downstream passability `0.75`, and removal
costs `2.0, 2.5, 3.0, 3.5`), and quantify the resulting drop in **Cote
et al. (2009)** Dendritic Connectivity Index ($\mathrm{DCI}_d$,
$\mathrm{DCI}_p$) alongside exact budget-constrained barrier removal
prioritisation.

``` julia
river_unblocked = hydrology_to_river_network(sn)
n_edges = length(river_unblocked.edges)

pup = ones(Float64, n_edges)
pdown = ones(Float64, n_edges)
bcosts = fill(1.0, n_edges)
# Simulate 4 partial barriers (road culverts / post-fire debris jams)
bar_edges = collect(1:min(4, n_edges))
for (idx, e) in enumerate(bar_edges)
    pup[e] = 0.20 + 0.10 * (idx - 1)
    pdown[e] = 0.75
    bcosts[e] = 1.5 + 0.5 * idx
end

river_bar = hydrology_to_river_network(sn; passability_up=pup, passability_down=pdown,
                                       barrier_costs=bcosts)

dci_d_free = dendritic_connectivity_index(river_unblocked; mode=:diadromous)
dci_d_bar = dendritic_connectivity_index(river_bar; mode=:diadromous)
dci_p_bar = dendritic_connectivity_index(river_bar; mode=:potamodromous)
prio = barrier_removal_priority(river_bar; mode=:diadromous, budget=5.0, method=:exact)

println("Exported RiverNetwork: ", length(river_bar.lengths), " reaches, ", n_edges,
        " directed edges, total length = ", round(sum(river_bar.lengths) / 1e3; digits=2),
        " km")
println("Unobstructed DCI_d = ", round(dci_d_free; digits=2),
        " -> Barrier-impacted DCI_d = ", round(dci_d_bar; digits=2),
        ", DCI_p = ", round(dci_p_bar; digits=2))
println("Optimal budget=5.0 removal achieves DCI_d = ", round(prio.achieved_dci; digits=2),
        " (selected edges: ", prio.selected_barriers, ")")

# Certify DEM grid-coarsening flow-accumulation error with ResilienceCore
dem_coarse = coarsen_dem(dem_filled, 2)
cb_dem = disturbance_coarsening_bound(dem_filled, dem_coarse;
                                      fine_model=:catchment_30m,
                                      coarse_model=:catchment_60m)
println("DEM coarsening bound (30 m -> 60 m): ", cb_dem)
```

    Exported RiverNetwork: 15 reaches, 14 directed edges, total length = 6.4 km
    Unobstructed DCI_d = 100.0 -> Barrier-impacted DCI_d = 81.4, DCI_p = 67.79
    Optimal budget=5.0 removal achieves DCI_d = 92.51 (selected edges: [1, 2])
    DEM coarsening bound (30 m -> 60 m): CoarseningBound(:catchment_30m -> :catchment_60m, error_bound=0.01088128, metric=:l1, method=:aggregation)

## Part 3: Pre-fire vs. post-fire SCS-CN and Green–Ampt storm runoff

Severe wildfire induces soil water repellency (hydrophobicity) and
strips forest litter, sharply inflating USDA NRCS Curve Numbers (by
$+15$ to $+20$ CN units under high burn severity) and depressing
saturated hydraulic conductivity $K$ in **Green & Ampt (1911)**
infiltration. We compare pre-fire forested hillslopes
($\mathrm{CN} = 66$, $K = 10.9\text{ mm/h}$) against moderate- and
high-severity burned watersheds ($\mathrm{CN} = 78, 86$;
$K = 5.0, 2.2\text{ mm/h}$), and test riparian buffer mitigation
(`RiparianBufferAction`) inside `DisturbanceManagementProblem`.

``` julia
precip_mm = collect(0.0:5.0:140.0)
cn_pre = 66.0
cn_mod = post_fire_curve_number(cn_pre, 0.6; delta_cn_max=20.0)
cn_high = post_fire_curve_number(cn_pre, 1.0; delta_cn_max=20.0)

q_pre = scs_cn_runoff(precip_mm, cn_pre)
q_mod = scs_cn_runoff(precip_mm, cn_mod)
q_high = scs_cn_runoff(precip_mm, cn_high)

p_scs = plot(precip_mm, q_pre; label="Pre-fire forest (CN = $(Int(cn_pre)))",
             xlabel="Storm precipitation P (mm)", ylabel="Direct storm runoff Q (mm)",
             title="USDA NRCS SCS-CN storm runoff response")
plot!(p_scs, precip_mm, q_mod; label="Moderate burn (CN = $(Int(cn_mod)))")
plot!(p_scs, precip_mm, q_high; label="High-severity burn (CN = $(Int(cn_high)))")

# Green-Ampt 3-hour storm hydrograph at rainfall intensity i = 30 mm/h
times_h = collect(0.0:0.1:3.0)
ga_pre = green_ampt_infiltration(times_h, 10.9, 110.1, 0.25, 30.0)
ga_mod = green_ampt_infiltration(times_h, 5.0, 140.0, 0.22, 30.0)
ga_high = green_ampt_infiltration(times_h, 2.2, 165.0, 0.18, 30.0)

p_ga = plot(times_h, [g.cumulative_runoff for g in ga_pre];
            label="Pre-fire (K=10.9 mm/h, t_p=$(round(ga_pre[end].ponding_time; digits=2)) h)",
            xlabel="Storm duration t (h)", ylabel="Cumulative runoff excess Q(t) (mm)",
            title="Green-Ampt (1911) cumulative runoff (i = 30 mm/h)")
plot!(p_ga, times_h, [g.cumulative_runoff for g in ga_mod];
      label="Moderate burn (K=5.0 mm/h, t_p=$(round(ga_mod[end].ponding_time; digits=2)) h)")
plot!(p_ga, times_h, [g.cumulative_runoff for g in ga_high];
      label="High burn (K=2.2 mm/h, t_p=$(round(ga_high[end].ponding_time; digits=2)) h)")

plt_runoff = plot(p_scs, p_ga; layout=(1, 2), size=(900, 390))
png_figure(plt_runoff)
```

![](02_ecology_tarboton1997_catchment_hydrology_and_runoff_files/figure-commonmark/cell-6-output-1.png)

Finally, we evaluate spatially distributed post-fire runoff over the
entire $50 \times 50$ catchment under an $80\text{ mm}$ design storm,
comparing an unmitigated burned basin against targeted riparian buffer
restoration (`RiparianBufferAction`) applied to high-TWI valley-bottom
cells (`twi_dinf >= 9.0`):

``` julia
# Spatially varying post-fire CN (higher on upper burned hillslopes)
ny_h, nx_h = size(dem_filled)
sev_grid = [clamp(0.95 - 0.012 * r, 0.2, 0.95) for r in 1:ny_h, c in 1:nx_h]
cn_post_grid = post_fire_curve_number(fill(66.0, ny_h, nx_h), sev_grid; delta_cn_max=20.0)

ws_prob = WatershedRunoffProblem(dem_filled, cn_post_grid; rainfall_mm=80.0)
dmp = DisturbanceManagementProblem(ws_prob)

riparian_mask = twi_dinf .>= 9.0
act_rip = RiparianBufferAction(:riparian_buffer, riparian_mask; cn_reduction=16.0,
                               cost=120.0)

out_unmit = outcome(dmp, simulate(dmp))
out_rip = outcome(apply_action(dmp, act_rip), simulate(apply_action(dmp, act_rip)))

rows_ws = [
    ["Post-fire unmitigated", round(out_unmit.mean_runoff_mm; digits=2),
     round(out_unmit.total_runoff_m3; digits=0), 0.0],
    ["Riparian buffer ($(count(riparian_mask)) high-TWI cells)",
     round(out_rip.mean_runoff_mm; digits=2),
     round(out_rip.total_runoff_m3; digits=0), out_rip.management_cost],
]
md_table(["Catchment strategy (80 mm storm)", "Mean runoff (mm)",
          "Total storm volume (m^3)", "Cost"], rows_ws; digits=2)
```

| Catchment strategy (80 mm storm) | Mean runoff (mm) | Total storm volume (m^3) | Cost |
|:---|---:|---:|---:|
| Post-fire unmitigated | 33.09 | 74442 | 0 |
| Riparian buffer (217 high-TWI cells) | 31.38 | 70615 | 120 |

## Summary

- **Priority-Flood + $D_\infty$**: `fill_depressions` acts as an exact
  idempotent closure operator, and both D8 and Tarboton (1997)
  $D_\infty$ conserve total catchment mass to machine precision while
  $D_\infty$ eliminates artificial rectilinear dispersion stripes.
- **Direct river-network export**: `hydrology_to_river_network` turns
  delineated D8 Strahler channels directly into
  `LandscapeConnectivity.RiverNetwork` for immediate dendritic
  connectivity and barrier-removal analysis.
- **Post-fire runoff coupling**: wildfire-driven CN inflation and
  hydraulic-conductivity loss multiply storm runoff and shorten
  Green–Ampt ponding times dramatically, while high-TWI riparian buffers
  attenuate total catchment runoff volume.
