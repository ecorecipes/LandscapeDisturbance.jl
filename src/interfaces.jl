# Ecosystem adapters (EcologicalInterfaces verbs, typed management interventions),
# zero-overwrite weak-dependency extension stubs (Base.get_extension), Tables.jl interfaces,
# and plain-text Base.show formatting.

# ==============================================================================
# 1. Typed Disturbance Management Interventions (EcologicalInterfaces)
# ==============================================================================

"""
    FuelBreakAction(name, cells; cost=0.0)

An `EcologicalInterfaces.AbstractEcologicalAction` installing a non-burnable fuel break on
the specified `cells` (boolean mask or collection of `(row, col)` / linear indices) of a
[`FireLandscape`](@ref).
"""
struct FuelBreakAction <: AbstractEcologicalAction
    name::Symbol
    cells::Any
    cost::Float64

    function FuelBreakAction(name::Union{Symbol, AbstractString}, cells; cost::Real = 0.0)
        cf = Float64(cost)
        (isfinite(cf) && cf >= 0.0) ||
            throw(ArgumentError("cost must be finite and nonnegative, got $cost"))
        stored = cells isa AbstractMatrix{Bool} ? BitMatrix(cells) : collect(Any, cells)
        return new(Symbol(name), stored, cf)
    end
end

"""
    PrescribedBurnAction(name, cells; fuel_id=nothing, target_fuel=nothing,
                         load_multiplier=0.4, depth_multiplier=load_multiplier, cost=0.0)

An `EcologicalInterfaces.AbstractEcologicalAction` applying prescribed-burn fuel reduction
to `cells` on a [`FireLandscape`](@ref) via [`apply_prescribed_burn`](@ref).
"""
struct PrescribedBurnAction <: AbstractEcologicalAction
    name::Symbol
    cells::Any
    fuel_id::Union{Nothing, Int}
    target_fuel::Union{Nothing, FuelModel}
    load_multiplier::Float64
    depth_multiplier::Float64
    cost::Float64

    function PrescribedBurnAction(
            name::Union{Symbol, AbstractString},
            cells;
            fuel_id::Union{Nothing, Integer} = nothing,
            target_fuel::Union{Nothing, FuelModel} = nothing,
            load_multiplier::Real = 0.4,
            depth_multiplier::Real = load_multiplier,
            cost::Real = 0.0
        )
        lm = Float64(load_multiplier)
        dm = Float64(depth_multiplier)
        (isfinite(lm) && 0.0 < lm <= 1.0) ||
            throw(ArgumentError("load_multiplier must lie in (0, 1], got $load_multiplier"))
        (isfinite(dm) && 0.0 < dm <= 1.0) ||
            throw(ArgumentError("depth_multiplier must lie in (0, 1], got $depth_multiplier"))
        cf = Float64(cost)
        (isfinite(cf) && cf >= 0.0) ||
            throw(ArgumentError("cost must be finite and nonnegative, got $cost"))
        stored = cells isa AbstractMatrix{Bool} ? BitMatrix(cells) : collect(Any, cells)
        fid = fuel_id === nothing ? nothing : Int(fuel_id)
        return new(Symbol(name), stored, fid, target_fuel, lm, dm, cf)
    end
end

"""
    RiparianBufferAction(name, cells; cn_reduction=10.0, min_cn=30.0, cost=0.0)

An `EcologicalInterfaces.AbstractEcologicalAction` representing riparian vegetation buffer
restoration on a [`WatershedRunoffProblem`](@ref) that reduces USDA SCS Curve Numbers on
`cells` by `cn_reduction` (floored at `min_cn`).
"""
struct RiparianBufferAction <: AbstractEcologicalAction
    name::Symbol
    cells::Any
    cn_reduction::Float64
    min_cn::Float64
    cost::Float64

    function RiparianBufferAction(
            name::Union{Symbol, AbstractString},
            cells;
            cn_reduction::Real = 10.0,
            min_cn::Real = 30.0,
            cost::Real = 0.0
        )
        red = Float64(cn_reduction)
        (isfinite(red) && red >= 0.0) ||
            throw(ArgumentError("cn_reduction must be finite and >= 0, got $cn_reduction"))
        mcn = Float64(min_cn)
        (isfinite(mcn) && 0.0 < mcn <= 100.0) ||
            throw(ArgumentError("min_cn must lie in (0, 100], got $min_cn"))
        cf = Float64(cost)
        (isfinite(cf) && cf >= 0.0) ||
            throw(ArgumentError("cost must be finite and nonnegative, got $cost"))
        stored = cells isa AbstractMatrix{Bool} ? BitMatrix(cells) : collect(Any, cells)
        return new(Symbol(name), stored, red, mcn, cf)
    end
end

# ==============================================================================
# 2. WatershedRunoffProblem & DisturbanceManagementProblem (EcologicalInterfaces)
# ==============================================================================

"""
    WatershedRunoffProblem(dem::ElevationGrid, curve_number;
                           rainfall_mm=75.0, Ia_ratio=0.2)

Immutable catchment storm-runoff specification pairing an [`ElevationGrid`](@ref) with a
spatially distributed USDA SCS Curve Number grid (`curve_number ∈ (0, 100]`) and design
storm precipitation `rainfall_mm >= 0`. Can be wrapped in
[`DisturbanceManagementProblem`](@ref) for evaluating [`RiparianBufferAction`](@ref)
interventions.
"""
struct WatershedRunoffProblem
    dem::ElevationGrid
    curve_number::Matrix{Float64}
    rainfall_mm::Float64
    Ia_ratio::Float64

    function WatershedRunoffProblem(
            dem::ElevationGrid,
            curve_number::Union{Real, AbstractMatrix{<:Real}};
            rainfall_mm::Real = 75.0,
            Ia_ratio::Real = 0.2
        )
        ny, nx = size(dem.elevation)
        CN = if curve_number isa Real
            v = Float64(curve_number)
            (isfinite(v) && 0.0 < v <= 100.0) ||
                throw(HydrologyError("curve_number must lie in (0, 100], got $curve_number"))
            fill(v, ny, nx)
        else
            size(curve_number) == (ny, nx) ||
                throw(HydrologyError("curve_number size $(size(curve_number)) != DEM ($ny, $nx)"))
            M = Matrix{Float64}(undef, ny, nx)
            @inbounds for i in eachindex(M)
                v = Float64(curve_number[i])
                (isfinite(v) && 0.0 < v <= 100.0) ||
                    throw(HydrologyError("curve_number[$i] must lie in (0, 100], got $v"))
                M[i] = v
            end
            M
        end
        p = Float64(rainfall_mm)
        (isfinite(p) && p >= 0.0) ||
            throw(HydrologyError("rainfall_mm must be finite and >= 0, got $rainfall_mm"))
        ia = Float64(Ia_ratio)
        (isfinite(ia) && ia >= 0.0) ||
            throw(HydrologyError("Ia_ratio must be finite and >= 0, got $Ia_ratio"))
        return new(dem, CN, p, ia)
    end
end

"""
    DisturbanceManagementProblem(target;
                                 ignitions=[(1, 1)], wind_speed=5.0, wind_dir=0.0,
                                 max_time=Inf, directions=8, wind_limit=:none,
                                 action=no_intervention, parameters=NamedTuple())

Immutable decision-ready landscape disturbance management problem wrapping a
[`FireLandscape`](@ref) or [`WatershedRunoffProblem`](@ref), implementing all six
`EcologicalInterfaces` adapter verbs (`with_parameters`, `apply_action`, `simulate`,
`outcome`, `parameter_draws`, `draw_weights`) without depending on `DecisionAnalysis.jl`.
"""
struct DisturbanceManagementProblem{T, A, P <: NamedTuple}
    target::T
    ignitions::Vector{Tuple{Int, Int}}
    wind_speed::Float64
    wind_dir::Float64
    max_time::Float64
    directions::Int
    wind_limit::Symbol
    action::A
    parameters::P

    function DisturbanceManagementProblem(
            target::T;
            ignitions = nothing,
            wind_speed::Real = 5.0,
            wind_dir::Real = 0.0,
            max_time::Real = Inf,
            directions::Int = 8,
            wind_limit::Symbol = :none,
            action::A = no_intervention,
            parameters::P = NamedTuple()
        ) where {
            T, A,
            P <: NamedTuple,
        }
        (target isa FireLandscape || target isa WatershedRunoffProblem) ||
            throw(ArgumentError("target must be FireLandscape or WatershedRunoffProblem, got $(typeof(target))"))
        ign_vec = if target isa FireLandscape
            ny, nx = size(target.fuel_ids)
            if ignitions === nothing
                Tuple{Int, Int}[(cld(ny, 2), cld(nx, 2))]
            elseif ignitions isa Tuple{Integer, Integer} || ignitions isa Integer ||
                    ignitions isa CartesianIndex{2}
                Tuple{Int, Int}[_resolve_cell_coord(ignitions, ny, nx, :ignitions)]
            else
                out = Tuple{Int, Int}[]
                for item in ignitions
                    push!(out, _resolve_cell_coord(item, ny, nx, :ignitions))
                end
                isempty(out) &&
                    throw(
                    FuelModelError(
                        :ignitions, ignitions,
                        "ignitions must be non-empty"
                    )
                )
                out
            end
        else
            Tuple{Int, Int}[]
        end
        ws = Float64(wind_speed)
        (isfinite(ws) && ws >= 0.0) ||
            throw(ArgumentError("wind_speed must be finite and >= 0, got $wind_speed"))
        wd = Float64(wind_dir)
        isfinite(wd) || throw(ArgumentError("wind_dir must be finite, got $wind_dir"))
        mt = Float64(max_time)
        (!isnan(mt) && mt >= 0.0) ||
            throw(ArgumentError("max_time must be >= 0 (or Inf), got $max_time"))
        directions in (8, 16) ||
            throw(ArgumentError("directions must be 8 or 16, got $directions"))
        return new{T, A, P}(
            target, ign_vec, ws, wd, mt, directions, wind_limit, action,
            parameters
        )
    end
end

function _apply_params_disturbance(fl::FireLandscape, θ::NamedTuple)
    md = haskey(θ, :moisture_dead) ? θ.moisture_dead : fl.moisture_dead
    ml = haskey(θ, :moisture_live) ? θ.moisture_live : fl.moisture_live
    if !haskey(θ, :moisture_dead) && !haskey(θ, :moisture_live)
        return fl
    end
    return FireLandscape(
        fl.fuel_ids; elevation = fl.elevation, moisture_dead = md,
        moisture_live = ml, fuel_break = fl.fuel_break,
        fuel_catalog = fl.fuel_catalog, dx = fl.dx, dy = fl.dy,
        origin = fl.origin, crs = fl.crs
    )
end

function _apply_params_disturbance(ws::WatershedRunoffProblem, θ::NamedTuple)
    rain = haskey(θ, :rainfall_mm) ? Float64(θ.rainfall_mm) : ws.rainfall_mm
    ia = haskey(θ, :Ia_ratio) ? Float64(θ.Ia_ratio) : ws.Ia_ratio
    cn = if haskey(θ, :curve_number)
        θ.curve_number
    elseif haskey(θ, :cn_shift)
        clamp.(ws.curve_number .+ Float64(θ.cn_shift), 1.0, 99.0)
    else
        ws.curve_number
    end
    return WatershedRunoffProblem(ws.dem, cn; rainfall_mm = rain, Ia_ratio = ia)
end

function EcologicalInterfaces.with_parameters(
        prob::DisturbanceManagementProblem,
        θ::NamedTuple
    )
    new_target = _apply_params_disturbance(prob.target, θ)
    new_ws = haskey(θ, :wind_speed) ? Float64(θ.wind_speed) : prob.wind_speed
    new_wd = haskey(θ, :wind_dir) ? Float64(θ.wind_dir) : prob.wind_dir
    new_mt = haskey(θ, :max_time) ? Float64(θ.max_time) : prob.max_time
    new_ign = haskey(θ, :ignitions) ? θ.ignitions : prob.ignitions
    return DisturbanceManagementProblem(
        new_target; ignitions = new_ign, wind_speed = new_ws,
        wind_dir = new_wd, max_time = new_mt,
        directions = prob.directions,
        wind_limit = prob.wind_limit, action = prob.action,
        parameters = merge(prob.parameters, θ)
    )
end

function EcologicalInterfaces.apply_action(
        prob::DisturbanceManagementProblem,
        ::NoIntervention
    )
    return prob
end

function EcologicalInterfaces.apply_action(
        prob::DisturbanceManagementProblem,
        action::AbstractEcologicalAction
    )
    return DisturbanceManagementProblem(
        prob.target; ignitions = prob.ignitions,
        wind_speed = prob.wind_speed, wind_dir = prob.wind_dir,
        max_time = prob.max_time, directions = prob.directions,
        wind_limit = prob.wind_limit, action = action,
        parameters = prob.parameters
    )
end

function EcologicalInterfaces.simulate(
        prob::DisturbanceManagementProblem{FireLandscape};
        rng::AbstractRNG = Xoshiro(1)
    )
    _ = rng # deterministic MTT solver
    fl = prob.target
    a = prob.action
    cost = 0.0
    fl_eff = if a isa NoIntervention
        fl
    elseif a isa FuelBreakAction
        cost = a.cost
        apply_fuel_break(fl, a.cells)
    elseif a isa PrescribedBurnAction
        cost = a.cost
        apply_prescribed_burn(
            fl, a.cells; fuel_id = a.fuel_id, target_fuel = a.target_fuel,
            load_multiplier = a.load_multiplier,
            depth_multiplier = a.depth_multiplier
        )
    else
        throw(ArgumentError("unsupported action type $(typeof(a)) for FireLandscape"))
    end
    res = simulate_fire_arrival(
        fl_eff, prob.ignitions; wind_speed = prob.wind_speed,
        wind_dir = prob.wind_dir, max_time = prob.max_time,
        directions = prob.directions, wind_limit = prob.wind_limit
    )
    tot_area = length(fl_eff.fuel_ids) * fl_eff.dx * fl_eff.dy
    burned_frac = res.burned_area / tot_area
    mean_sev = mean(res.burn_severity)
    return (;
        fire = res, burned_area = res.burned_area, burned_fraction = burned_frac,
        perimeter = res.perimeter, mean_intensity = res.mean_intensity,
        max_intensity = res.max_intensity, mean_severity = mean_sev,
        management_cost = cost,
    )
end

function EcologicalInterfaces.simulate(
        prob::DisturbanceManagementProblem{WatershedRunoffProblem};
        rng::AbstractRNG = Xoshiro(1)
    )
    _ = rng
    ws = prob.target
    a = prob.action
    cost = 0.0
    cn_eff = if a isa NoIntervention
        ws.curve_number
    elseif a isa RiparianBufferAction
        cost = a.cost
        ny, nx = size(ws.curve_number)
        bm = _resolve_cell_mask(a.cells, ny, nx, HydrologyError)
        CN = copy(ws.curve_number)
        @inbounds for i in eachindex(CN)
            bm[i] && (CN[i] = max(a.min_cn, CN[i] - a.cn_reduction))
        end
        CN
    else
        throw(ArgumentError("unsupported action type $(typeof(a)) for WatershedRunoffProblem"))
    end
    Q_mm = scs_cn_runoff(ws.rainfall_mm, cn_eff; Ia_ratio = ws.Ia_ratio)
    cell_area = ws.dem.dx * ws.dem.dy
    total_m3 = sum(Q_mm) * 1.0e-3 * cell_area
    return (;
        runoff_mm = Q_mm, mean_runoff_mm = mean(Q_mm), peak_runoff_mm = maximum(Q_mm),
        total_runoff_m3 = total_m3, management_cost = cost,
    )
end

function EcologicalInterfaces.outcome(
        ::DisturbanceManagementProblem{FireLandscape},
        sol::NamedTuple
    )
    return (;
        burned_area = sol.burned_area, burned_fraction = sol.burned_fraction,
        perimeter = sol.perimeter, mean_intensity = sol.mean_intensity,
        max_intensity = sol.max_intensity, mean_severity = sol.mean_severity,
        management_cost = sol.management_cost,
    )
end

function EcologicalInterfaces.outcome(
        ::DisturbanceManagementProblem{WatershedRunoffProblem},
        sol::NamedTuple
    )
    return (;
        mean_runoff_mm = sol.mean_runoff_mm, peak_runoff_mm = sol.peak_runoff_mm,
        total_runoff_m3 = sol.total_runoff_m3, management_cost = sol.management_cost,
    )
end

function EcologicalInterfaces.parameter_draws(
        regime::WeibullFireRegime;
        n_draws::Integer = 1000,
        rng::AbstractRNG = Xoshiro(1)
    )
    nd = Int(n_draws)
    nd >= 1 || throw(ArgumentError("n_draws must be >= 1, got $n_draws"))
    dist = Distributions.Weibull(regime.shape, regime.scale)
    draws = Float64[rand(rng, dist) for _ in 1:nd]
    return (; fire_interval = draws)
end

function EcologicalInterfaces.draw_weights(::WeibullFireRegime; n_draws::Integer = 1000)
    nd = Int(n_draws)
    nd >= 1 || throw(ArgumentError("n_draws must be >= 1, got $n_draws"))
    return fill(1.0 / nd, nd)
end

# ==============================================================================
# 3. Zero-Overwrite Weak-Dependency Extension Stubs (Base.get_extension)
# ==============================================================================

"""
    hydrology_to_river_network(stream_net::StreamNetwork; outlet=nothing,
                               passability_up=nothing, passability_down=nothing,
                               barrier_costs=nothing)

Convert a delineated D8 catchment [`StreamNetwork`](@ref) directly into a validated
`LandscapeConnectivity.RiverNetwork` dendritic river DAG.

Requires `using LandscapeConnectivity` (extension `LandscapeDisturbanceConnectivityExt`).
"""
function hydrology_to_river_network(args...; kwargs...)
    ext = Base.get_extension(LandscapeDisturbance, :LandscapeDisturbanceConnectivityExt)
    ext === nothing &&
        throw(
        MissingDisturbanceExtensionError(
            :hydrology_to_river_network,
            :LandscapeConnectivity
        )
    )
    return ext._hydrology_to_river_network(args...; kwargs...)
end

"""
    post_fire_resistance(base_surf, burn_severity; penalty_factor=5.0,
                         mode=:multiplicative, align=:auto,
                         burn_orientation=nothing)

Update a `LandscapeConnectivity.ResistanceSurface` after wildfire using a burn-severity
matrix (in `[0, 1]`) or a [`FireArrivalResult`](@ref). Preserves `Inf` barriers, resolution,
spatial origin, CRS, and raster orientation (`EcologicalInterfaces.spatial_orientation`).

Spatial orientation alignment:
- Resolves `surf_ori = EcologicalInterfaces.spatial_orientation(base_surf)` and
  `burn_ori = burn isa FireArrivalResult ? EcologicalInterfaces.spatial_orientation(burn) : burn_orientation`.
- When both orientations are known and differ (`:south_up` vs `:north_up`):
  - `align = :auto` (default): flips `burn_severity` along rows (`reverse(sev; dims=1)`) so
    North aligns with North on `base_surf`.
  - `align = :error`: throws `ArgumentError`.
  - `align = :none`: combines by raw matrix indices without reorienting.

Requires `using LandscapeConnectivity` (extension `LandscapeDisturbanceConnectivityExt`).
"""
function post_fire_resistance(args...; kwargs...)
    ext = Base.get_extension(LandscapeDisturbance, :LandscapeDisturbanceConnectivityExt)
    ext === nothing &&
        throw(
        MissingDisturbanceExtensionError(
            :post_fire_resistance,
            :LandscapeConnectivity
        )
    )
    return ext._post_fire_resistance(args...; kwargs...)
end

"""
    disturbance_risk_scenarios(prob_or_representation, disturbance_scenarios;
                               sensitivity=1.0, habitat_classes=nothing,
                               mode=:severity, scenario_names=nothing,
                               scenario_weights=nothing)

Build multi-scenario post-disturbance habitat persistence/representation matrices from
wildfire ([`FireArrivalResult`](@ref)), LUCC ([`CLUESResult`](@ref)), or custom per-unit
disturbance-severity / survival-probability maps. When given a
`ConservationPlanning.ConservationProblem`, attaches the scenario ensemble directly via
`ConservationPlanning.with_scenarios`.

Requires `using ConservationPlanning` (extension
`LandscapeDisturbanceConservationPlanningExt`).
"""
function disturbance_risk_scenarios(args...; kwargs...)
    ext = Base.get_extension(
        LandscapeDisturbance,
        :LandscapeDisturbanceConservationPlanningExt
    )
    ext === nothing &&
        throw(
        MissingDisturbanceExtensionError(
            :disturbance_risk_scenarios,
            :ConservationPlanning
        )
    )
    return ext._disturbance_risk_scenarios(args...; kwargs...)
end

"""
    disturbance_decision_problem(prob_or_model, actions, scenarios; kwargs...)

Wrap wildfire fuel-break / prescribed-burn or watershed riparian-buffer management
interventions across weather / hydrological uncertainty scenarios into a
`DecisionAnalysis.DecisionProblem`.

Requires `using DecisionAnalysis` (extension `LandscapeDisturbanceDecisionAnalysisExt`).
"""
function disturbance_decision_problem(args...; kwargs...)
    ext = Base.get_extension(
        LandscapeDisturbance,
        :LandscapeDisturbanceDecisionAnalysisExt
    )
    ext === nothing &&
        throw(
        MissingDisturbanceExtensionError(
            :disturbance_decision_problem,
            :DecisionAnalysis
        )
    )
    return ext._disturbance_decision_problem(args...; kwargs...)
end

"""
    disturbance_coarsening_bound(fine, coarse; kwargs...)

Construct a `ResilienceCore.CoarseningBound` certifying grid-coarsening error for either
wildfire arrival times (`fine::FireArrivalResult`, `coarse::FireArrivalResult`) or
catchment flow accumulation (`fine::ElevationGrid`, `coarse::ElevationGrid`).

Requires `using ResilienceCore` (extension `LandscapeDisturbanceResilienceCoreExt`).
"""
function disturbance_coarsening_bound(args...; kwargs...)
    ext = Base.get_extension(LandscapeDisturbance, :LandscapeDisturbanceResilienceCoreExt)
    ext === nothing &&
        throw(
        MissingDisturbanceExtensionError(
            :disturbance_coarsening_bound,
            :ResilienceCore
        )
    )
    return ext._disturbance_coarsening_bound(args...; kwargs...)
end

"""
    elevation_grid_from_raster(r; crs = nothing) -> ElevationGrid

Convert a 2D `Rasters.AbstractRaster` carrying `X` and `Y` dimensions into an immutable
[`ElevationGrid`](@ref), strictly preserving `LandscapeDisturbance`'s `:north_up`
orientation (`row 1 = North = ymax`, flipping ascending `Y` axes cleanly without silent
inversion) alongside grid spacing `(dx, dy)`, lower-left spatial `origin`, and CRS.

Requires `using Rasters` (extension `LandscapeDisturbanceRastersExt`).
"""
function elevation_grid_from_raster(args...; kwargs...)
    ext = Base.get_extension(LandscapeDisturbance, :LandscapeDisturbanceRastersExt)
    ext === nothing &&
        throw(
        MissingDisturbanceExtensionError(
            :elevation_grid_from_raster,
            :Rasters
        )
    )
    return ext._elevation_grid_from_raster(args...; kwargs...)
end

"""
    elevation_grid_to_raster(dem::ElevationGrid; name = :elevation,
                             descending_y = false) -> Rasters.Raster

Convert a `:north_up` [`ElevationGrid`](@ref) into a 2D `Rasters.Raster` with `X` and `Y`
cell-centre coordinates, preserving physical North–South alignment (`row 1` of `dem` maps
to `ymax` under ascending `Y` when `descending_y = false`, or to `ys[1] = ymax` under
descending GeoTIFF-style `Y` when `descending_y = true`).

Requires `using Rasters` (extension `LandscapeDisturbanceRastersExt`).
"""
function elevation_grid_to_raster(args...; kwargs...)
    ext = Base.get_extension(LandscapeDisturbance, :LandscapeDisturbanceRastersExt)
    ext === nothing &&
        throw(
        MissingDisturbanceExtensionError(
            :elevation_grid_to_raster,
            :Rasters
        )
    )
    return ext._elevation_grid_to_raster(args...; kwargs...)
end

"""
    fire_landscape_from_raster_stack(rs;
                                     fuel_layer = :fuel_ids,
                                     elevation_layer = :elevation,
                                     moisture_dead_layer = :moisture_dead,
                                     moisture_live_layer = :moisture_live,
                                     fuel_break_layer = :fuel_break,
                                     moisture_dead = 0.06,
                                     moisture_live = 1.0,
                                     fuel_catalog = anderson_fuel_models(),
                                     crs = nothing) -> FireLandscape

Convert a 2D `Rasters.AbstractRasterStack` into an immutable `:north_up`
[`FireLandscape`](@ref), strictly flipping ascending `Y` axes so that physical North maps
to row `1` across every layer (`fuel_ids` and optional `elevation`, `moisture_dead`,
`moisture_live`, and `fuel_break`). Missing or `NaN` entries in `fuel_layer` map to
non-burnable fuel code `0` (fuel break).

Requires `using Rasters` (extension `LandscapeDisturbanceRastersExt`).
"""
function fire_landscape_from_raster_stack(args...; kwargs...)
    ext = Base.get_extension(LandscapeDisturbance, :LandscapeDisturbanceRastersExt)
    ext === nothing &&
        throw(
        MissingDisturbanceExtensionError(
            :fire_landscape_from_raster_stack,
            :Rasters
        )
    )
    return ext._fire_landscape_from_raster_stack(args...; kwargs...)
end

# ==============================================================================
# 4. Tables.jl Interfaces
# ==============================================================================

Tables.istable(::Type{FireArrivalResult}) = true
Tables.rowaccess(::Type{FireArrivalResult}) = true
function Tables.rows(res::FireArrivalResult)
    ny, nx = size(res.arrival_time)
    rows = NamedTuple[]
    sizehint!(rows, ny * nx)
    for c in 1:nx, r in 1:ny
        push!(
            rows,
            (;
                row = r, col = c, arrival_time = res.arrival_time[r, c],
                burned = res.burned[r, c], fireline_intensity = res.fireline_intensity[r, c],
                flame_length = res.flame_length[r, c], burn_severity = res.burn_severity[r, c],
            )
        )
    end
    return rows
end

Tables.istable(::Type{StreamNetwork}) = true
Tables.rowaccess(::Type{StreamNetwork}) = true
function Tables.rows(sn::StreamNetwork)
    out_set = Set(sn.reach_outlets)
    return [
        (;
            reach_id = i, strahler_order = sn.reach_orders[i], length_m = sn.reach_lengths[i],
            n_cells = length(sn.reach_cells[i]), is_outlet = (i in out_set),
        )
            for i in eachindex(sn.reach_lengths)
    ]
end

Tables.istable(::Type{MarkovLUCCModel}) = true
Tables.rowaccess(::Type{MarkovLUCCModel}) = true
function Tables.rows(m::MarkovLUCCModel)
    K = length(m.classes)
    rows = NamedTuple[]
    sizehint!(rows, K * K)
    for i in 1:K, j in 1:K
        push!(
            rows,
            (;
                from_class = m.classes[i], to_class = m.classes[j],
                from_name = m.class_names[i], to_name = m.class_names[j],
                count = m.count_matrix[i, j], probability = m.transition_matrix[i, j],
            )
        )
    end
    return rows
end

Tables.istable(::Type{CLUESResult}) = true
Tables.rowaccess(::Type{CLUESResult}) = true
function Tables.rows(r::CLUESResult)
    return [
        (;
            class = r.classes[k], demand = r.demand_areas[k], allocated = r.allocated_areas[k],
            relative_error = r.relative_errors[k], iter_multiplier = r.iter_multipliers[k],
        )
            for k in eachindex(r.classes)
    ]
end

Tables.istable(::Type{WeibullFireRegime}) = true
Tables.rowaccess(::Type{WeibullFireRegime}) = true
function Tables.rows(w::WeibullFireRegime)
    return [
        (;
            shape = w.shape, scale = w.scale, mean_interval = w.mean_interval,
            median_interval = w.median_interval, loglik = w.loglik, n_obs = w.n_obs,
            n_censored = w.n_censored,
        ),
    ]
end

Tables.istable(::Type{StormHydrographResult}) = true
Tables.rowaccess(::Type{StormHydrographResult}) = true
function Tables.rows(r::StormHydrographResult)
    return [
        (;
            time_hr = r.times_hr[i], excess_mm = r.excess_mm[i],
            natural_discharge_m3s = r.natural_discharge_m3s[i],
            discharge_m3s = r.discharge_m3s[i],
        ) for i in eachindex(r.times_hr)
    ]
end

# ==============================================================================
# 5. Plain-Text Base.show Formatting (no emojis, <= 80 columns)
# ==============================================================================

function _fmt_num(x::Real; digits::Int = 4)
    isnan(x) && return "NaN"
    isinf(x) && return x > 0 ? "Inf" : "-Inf"
    return string(round(Float64(x); digits))
end

function _print_table(io::IO, headers::Vector{String}, rows::Vector{Vector{String}})
    ncol = length(headers)
    widths = [length(h) for h in headers]
    for r in rows, j in 1:ncol
        widths[j] = max(widths[j], length(r[j]))
    end
    print(io, "  ", rpad(headers[1], widths[1]))
    for j in 2:ncol
        print(io, "  ", lpad(headers[j], widths[j]))
    end
    println(io)
    print(io, "  ", repeat("-", widths[1]))
    for j in 2:ncol
        print(io, "  ", repeat("-", widths[j]))
    end
    for r in rows
        println(io)
        print(io, "  ", rpad(r[1], widths[1]))
        for j in 2:ncol
            print(io, "  ", lpad(r[j], widths[j]))
        end
    end
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", fm::FuelModel)
    println(io, "FuelModel(:", fm.name, ", code=", fm.code, ")")
    print(
        io, "  loads (kg/m^2): 1h=", _fmt_num(fm.load_1h; digits = 3), ", 10h=",
        _fmt_num(fm.load_10h; digits = 3), ", 100h=", _fmt_num(fm.load_100h; digits = 3),
        ", live=", _fmt_num(fm.load_live_herb + fm.load_live_woody; digits = 3),
        "; depth=", _fmt_num(fm.depth; digits = 2), " m, Mx=",
        _fmt_num(100 * fm.moisture_extinction; digits = 1), "%"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", r::RothermelResult)
    println(io, "RothermelResult")
    print(
        io, "  ROS=", _fmt_num(r.ros; digits = 2), " m/min, I_R=",
        _fmt_num(r.reaction_intensity; digits = 1), " kW/m^2, I_B=",
        _fmt_num(r.byram_intensity; digits = 1), " kW/m, L_f=",
        _fmt_num(r.flame_length; digits = 2), " m (phi_w=",
        _fmt_num(r.wind_factor; digits = 2), ", phi_s=",
        _fmt_num(r.slope_factor; digits = 2), ")"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", fl::FireLandscape)
    ny, nx = size(fl.fuel_ids)
    nb = count(fl.fuel_break)
    println(
        io, "FireLandscape (", ny, " x ", nx, " cells, ", nb, " fuel-break cells; dx=",
        _fmt_num(fl.dx; digits = 1), " m, dy=", _fmt_num(fl.dy; digits = 1), " m)"
    )
    print(
        io, "  elevation range: [", _fmt_num(minimum(fl.elevation); digits = 1), ", ",
        _fmt_num(maximum(fl.elevation); digits = 1), "] m, crs=",
        fl.crs === nothing ? "none" : fl.crs
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", r::FireArrivalResult)
    ny, nx = size(r.arrival_time)
    nb = count(r.burned)
    println(
        io, "FireArrivalResult (", ny, " x ", nx, ", ", nb, "/", ny * nx,
        " cells burned; max_time=", _fmt_num(r.max_time; digits = 1), " min)"
    )
    print(
        io, "  burned_area=", _fmt_num(r.burned_area / 1.0e4; digits = 2),
        " ha, perimeter=", _fmt_num(r.perimeter; digits = 1), " m, mean I_B=",
        _fmt_num(r.mean_intensity; digits = 1), " kW/m, max I_B=",
        _fmt_num(r.max_intensity; digits = 1), " kW/m"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", r::WeibullFireRegime)
    println(
        io, "WeibullFireRegime (n_obs=", r.n_obs, ", n_censored=", r.n_censored,
        ", logLik=", _fmt_num(r.loglik; digits = 3), ")"
    )
    print(
        io, "  shape c=", _fmt_num(r.shape; digits = 4), ", scale b=",
        _fmt_num(r.scale; digits = 2), ", mean FRI=", _fmt_num(r.mean_interval; digits = 2),
        ", median FRI=", _fmt_num(r.median_interval; digits = 2)
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", dem::ElevationGrid)
    ny, nx = size(dem.elevation)
    lo, hi = extrema(dem.elevation)
    println(
        io, "ElevationGrid (", ny, " x ", nx, " cells; dx=",
        _fmt_num(dem.dx; digits = 1), " m, dy=", _fmt_num(dem.dy; digits = 1), " m)"
    )
    print(
        io, "  elevation range: [", _fmt_num(lo; digits = 2), ", ", _fmt_num(hi; digits = 2),
        "] m, crs=", dem.crs === nothing ? "none" : dem.crs
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", sn::StreamNetwork)
    ny, nx = size(sn.stream_mask)
    max_ord = isempty(sn.reach_orders) ? 0 : maximum(sn.reach_orders)
    println(
        io, "StreamNetwork (", ny, " x ", nx, ", ", count(sn.stream_mask),
        " channel cells, ", length(sn.reach_lengths), " reaches, max Strahler=",
        max_ord, ")"
    )
    print(
        io, "  outlets=", length(sn.reach_outlets), ", total length=",
        _fmt_num(sum(sn.reach_lengths); digits = 1), " m, threshold=",
        _fmt_num(sn.threshold; digits = 1)
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", g::GreenAmptResult)
    print(
        io, "GreenAmptResult(t=", _fmt_num(g.t; digits = 3), ", t_p=",
        _fmt_num(g.ponding_time; digits = 3), ", F=",
        _fmt_num(g.cumulative_infiltration; digits = 3), ", f=",
        _fmt_num(g.infiltration_rate; digits = 3), ", Q=",
        _fmt_num(g.cumulative_runoff; digits = 3), ")"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", uh::NashUnitHydrograph)
    print(
        io, "NashUnitHydrograph(n=", _fmt_num(uh.n; digits = 3), ", k_hr=",
        _fmt_num(uh.k_hr; digits = 3), ", dt_hr=", _fmt_num(uh.dt_hr; digits = 3),
        ", mean_lag=", _fmt_num(uh.n * uh.k_hr; digits = 2), " hr)"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", d::DamCascadeSpec)
    print(
        io, "DamCascadeSpec(n_dams=", d.n_dams, ", storage=",
        _fmt_num(d.storage_per_dam_m3; digits = 1), " m^3/dam, Q_orif=",
        _fmt_num(d.orifice_discharge_m3s; digits = 3), " m^3/s, fill0=",
        _fmt_num(d.initial_fill_fraction; digits = 2), ")"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", r::StormHydrographResult)
    println(
        io, "StormHydrographResult (", length(r.times_hr), " steps, overtopped=",
        r.overtopped, ")"
    )
    print(
        io, "  peak_nat=", _fmt_num(r.peak_natural_m3s; digits = 3), " m^3/s, peak_att=",
        _fmt_num(r.peak_attenuated_m3s; digits = 3), " m^3/s (atten=",
        _fmt_num(100.0 * r.peak_attenuation_fraction; digits = 1), "%, lag=",
        _fmt_num(r.peak_lag_hr; digits = 2), " hr), runoff=",
        _fmt_num(r.total_runoff_m3; digits = 1), " m^3"
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", m::MarkovLUCCModel)
    K = length(m.classes)
    println(io, "MarkovLUCCModel (", K, " classes, ", sum(m.count_matrix), " cells)")
    rows = [
        [
            String(m.class_names[i]), string(m.initial_counts[i]),
            string(m.final_counts[i]), _fmt_num(m.transition_matrix[i, i]; digits = 3),
        ]
            for i in 1:K
    ]
    _print_table(io, ["class", "n_t0", "n_t1", "P_ii"], rows)
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", r::CLUESResult)
    println(
        io, "CLUESResult (", length(r.classes), " classes, iterations=", r.iterations,
        ", converged=", r.converged, ", changed=",
        _fmt_num(100 * r.change_fraction; digits = 2), "%)"
    )
    rows = [
        [
            string(r.classes[k]), _fmt_num(r.demand_areas[k]; digits = 1),
            string(r.allocated_areas[k]), _fmt_num(100 * r.relative_errors[k]; digits = 2),
        ]
            for k in eachindex(r.classes)
    ]
    _print_table(io, ["class", "demand", "alloc", "err%"], rows)
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", r::RecoveryMetricsResult)
    println(
        io, "RecoveryMetricsResult (recovered=", r.recovered, ", trough_idx=",
        r.trough_idx, ")"
    )
    print(
        io, "  baseline=", _fmt_num(r.baseline; digits = 3), ", drop=",
        _fmt_num(r.resistance_drop; digits = 3), ", recovery_time=",
        _fmt_num(r.recovery_time; digits = 2), ", latitude=",
        _fmt_num(r.latitude; digits = 3), ", debt=", _fmt_num(r.recovery_debt; digits = 3)
    )
    return nothing
end
