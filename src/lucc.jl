# Land-use / land-cover change (LUCC) and ecological disturbance recovery:
# - Empirical Markov chain LUCC estimation & Chapman-Kolmogorov projection
# - Verburg et al. (2002) CLUE-S demand-constrained spatial land-use allocation
# - Ecological engineering resilience, resistance, latitude, and recovery debt

# ==============================================================================
# 1. Empirical Markov LUCC Estimation & Projection
# ==============================================================================

"""
    MarkovLUCCModel

Immutable discrete-time Markov chain land-use / land-cover transition model estimated from
two categorical land-cover maps `map_t0` and `map_t1` via [`fit_markov_lucc`](@ref).

Fields:
- `classes::Vector{Int}`: sorted distinct land-cover class codes (`K`).
- `class_names::Vector{Symbol}`: distinct class names (`length == K`).
- `transition_matrix::Matrix{Float64}`: row-stochastic `K × K` empirical transition matrix
  `P[i, j] = Pr(X_{t+1} = classes[j] | X_t = classes[i])`.
- `count_matrix::Matrix{Int}`: `K × K` empirical cell-transition count matrix `C[i, j]`.
- `initial_counts::Vector{Int}`: cell counts per class at `t₀`.
- `final_counts::Vector{Int}`: cell counts per class at `t₁`.
- `initial_proportions::Vector{Float64}`: normalized class proportions at `t₀`.
- `final_proportions::Vector{Float64}`: normalized class proportions at `t₁`.
"""
struct MarkovLUCCModel
    classes::Vector{Int}
    class_names::Vector{Symbol}
    transition_matrix::Matrix{Float64}
    count_matrix::Matrix{Int}
    initial_counts::Vector{Int}
    final_counts::Vector{Int}
    initial_proportions::Vector{Float64}
    final_proportions::Vector{Float64}
end

"""
    fit_markov_lucc(map_t0, map_t1; classes=nothing, class_names=nothing,
                    ignore_zero=false) -> MarkovLUCCModel

Estimate the exact empirical row-stochastic Markov transition matrix `P` and area-change
count matrix `C` from two identically shaped integer land-cover maps `map_t0` and `map_t1`.

Classes with zero cells at `t₀` receive an absorbing self-transition `P[i, i] = 1.0` so
every row of `P` sums to `1.0`. Setting `ignore_zero=true` excludes cells coded `0` in
either map (mask/nodata).
"""
function fit_markov_lucc(map_t0::AbstractArray{<:Integer},
                         map_t1::AbstractArray{<:Integer};
                         classes::Union{Nothing,AbstractVector{<:Integer}}=nothing,
                         class_names::Union{Nothing,AbstractVector}=nothing,
                         ignore_zero::Bool=false)
    size(map_t0) == size(map_t1) ||
        throw(LUCCError("map_t0 size $(size(map_t0)) != map_t1 size $(size(map_t1))"))
    isempty(map_t0) && throw(LUCCError("land-cover maps must be non-empty"))

    cls = if classes === nothing
        s = Set{Int}()
        for i in eachindex(map_t0)
            a = Int(map_t0[i])
            b = Int(map_t1[i])
            if ignore_zero && (a == 0 || b == 0)
                continue
            end
            push!(s, a)
            push!(s, b)
        end
        sort!(collect(s))
    else
        v = Int[Int(x) for x in classes]
        allunique(v) || throw(LUCCError("classes must contain distinct integers"))
        v
    end
    K = length(cls)
    K >= 1 || throw(LUCCError("at least one land-cover class is required"))

    cnames = if class_names === nothing
        Symbol[Symbol(:class_, c) for c in cls]
    else
        length(class_names) == K ||
            throw(LUCCError("class_names length $(length(class_names)) != $K classes"))
        out = Symbol[Symbol(x) for x in class_names]
        allunique(out) || throw(LUCCError("class_names must be distinct"))
        out
    end

    c2idx = Dict{Int,Int}(c => i for (i, c) in enumerate(cls))
    C = zeros(Int, K, K)
    n_valid = 0
    for i in eachindex(map_t0)
        a = Int(map_t0[i])
        b = Int(map_t1[i])
        if ignore_zero && (a == 0 || b == 0)
            continue
        end
        ia = get(c2idx, a, 0)
        ib = get(c2idx, b, 0)
        (ia > 0 && ib > 0) ||
            throw(LUCCError("map contains class transition ($a -> $b) outside declared classes $cls"))
        C[ia, ib] += 1
        n_valid += 1
    end
    n_valid > 0 || throw(LUCCError("no valid land-cover transitions found"))

    init_cnt = vec(sum(C; dims=2))
    fin_cnt = vec(sum(C; dims=1))
    P = zeros(Float64, K, K)
    for i in 1:K
        if init_cnt[i] > 0
            inv_row = 1.0 / init_cnt[i]
            for j in 1:K
                P[i, j] = C[i, j] * inv_row
            end
        else
            P[i, i] = 1.0
        end
    end

    init_prop = init_cnt ./ n_valid
    fin_prop = fin_cnt ./ n_valid
    return MarkovLUCCModel(cls, cnames, P, C, init_cnt, fin_cnt, init_prop, fin_prop)
end

function _validate_stochastic_matrix(P::AbstractMatrix{<:Real})
    K, K2 = size(P)
    (K >= 1 && K == K2) ||
        throw(LUCCError("transition matrix P must be non-empty square, got $(size(P))"))
    Pm = Matrix{Float64}(undef, K, K)
    for i in 1:K
        rs = 0.0
        for j in 1:K
            v = Float64(P[i, j])
            (isfinite(v) && v >= -1e-12) ||
                throw(LUCCError("transition matrix entry P[$i, $j] = $v must be finite and >= 0"))
            v < 0.0 && (v = 0.0)
            Pm[i, j] = v
            rs += v
        end
        abs(rs - 1.0) <= 1e-8 ||
            throw(LUCCError("row $i of transition matrix P sums to $rs (expected 1.0)"))
    end
    return Pm
end

"""
    project_markov_lucc(P::AbstractMatrix{<:Real}, state0::AbstractVector{<:Real},
                        n_steps::Integer) -> Vector{Float64}
    project_markov_lucc(model::MarkovLUCCModel, state0::AbstractVector{<:Real},
                        n_steps::Integer) -> Vector{Float64}

Project a land-cover state vector `state0` (areas, cell counts, or proportions) forward by
`n_steps >= 0` discrete transitions under row-stochastic transition matrix `P`:

```math
s_{t + n}^\\top = s_t^\\top P^n.
```

Obeys the exact Chapman–Kolmogorov Markov semigroup law
`project_markov_lucc(P, s, t₁ + t₂) ≈ project_markov_lucc(P, project_markov_lucc(P, s, t₁), t₂)`
and exact total-area conservation `sum(s_n) == sum(state0)`.
"""
function project_markov_lucc(P::AbstractMatrix{<:Real}, state0::AbstractVector{<:Real},
                             n_steps::Integer)
    Pm = _validate_stochastic_matrix(P)
    K = size(Pm, 1)
    length(state0) == K ||
        throw(LUCCError("state0 length $(length(state0)) != $K classes"))
    ns = Int(n_steps)
    ns >= 0 || throw(ArgumentError("n_steps must be >= 0, got $n_steps"))
    s = Vector{Float64}(undef, K)
    for i in 1:K
        v = Float64(state0[i])
        (isfinite(v) && v >= 0.0) ||
            throw(LUCCError("state0[$i] must be finite and >= 0, got $(state0[i])"))
        s[i] = v
    end
    ns == 0 && return s
    buf = Vector{Float64}(undef, K)
    for _ in 1:ns
        fill!(buf, 0.0)
        @inbounds for j in 1:K
            acc = 0.0
            for i in 1:K
                acc += s[i] * Pm[i, j]
            end
            buf[j] = acc
        end
        s, buf = buf, s
    end
    return s
end

function project_markov_lucc(model::MarkovLUCCModel, state0::AbstractVector{<:Real},
                             n_steps::Integer)
    return project_markov_lucc(model.transition_matrix, state0, n_steps)
end

"""
    project_markov_trajectory(P_or_model, state0, n_steps::Integer) -> Matrix{Float64}

Return the `(n_steps + 1) × K` trajectory matrix whose row `t + 1` holds the projected
land-cover state vector after `t ∈ 0:n_steps` Markov transitions.
"""
function project_markov_trajectory(P::AbstractMatrix{<:Real},
                                   state0::AbstractVector{<:Real},
                                   n_steps::Integer)
    Pm = _validate_stochastic_matrix(P)
    K = size(Pm, 1)
    length(state0) == K ||
        throw(LUCCError("state0 length $(length(state0)) != $K classes"))
    ns = Int(n_steps)
    ns >= 0 || throw(ArgumentError("n_steps must be >= 0, got $n_steps"))
    traj = Matrix{Float64}(undef, ns + 1, K)
    s = Float64[Float64(x) for x in state0]
    all(x -> isfinite(x) && x >= 0.0, s) ||
        throw(LUCCError("state0 entries must be finite and >= 0"))
    @inbounds for j in 1:K
        traj[1, j] = s[j]
    end
    buf = Vector{Float64}(undef, K)
    for step in 1:ns
        @inbounds for j in 1:K
            acc = 0.0
            for i in 1:K
                acc += s[i] * Pm[i, j]
            end
            buf[j] = acc
            traj[step + 1, j] = acc
        end
        s, buf = buf, s
    end
    return traj
end

function project_markov_trajectory(model::MarkovLUCCModel, state0::AbstractVector{<:Real},
                                   n_steps::Integer)
    return project_markov_trajectory(model.transition_matrix, state0, n_steps)
end

# ==============================================================================
# 2. CLUE-S Iterative Demand-Constrained Spatial LUCC (Verburg et al. 2002)
# ==============================================================================

"""
    CLUESResult

Immutable output of [`simulate_clues_lucc`](@ref) (**Verburg et al. 2002**,
*Environmental Management* 30:391–405).

Fields:
- `allocated_map::Matrix{Int}`: allocated land-use map (`ny × nx`).
- `classes::Vector{Int}`: land-use class codes (`length == K`).
- `demand_areas::Vector{Float64}`: target cell counts per class.
- `allocated_areas::Vector{Int}`: achieved cell counts per class.
- `relative_errors::Vector{Float64}`: `(allocated_areas[k] - demand_areas[k]) / N_active`.
- `iter_multipliers::Vector{Float64}`: converged competitive advantage multipliers `ITER_k`.
- `iterations::Int`: number of CLUE-S outer iterations executed.
- `converged::Bool`: whether every class met the demand tolerance `tol`.
- `change_fraction::Float64`: fraction of active cells that changed land use.
"""
struct CLUESResult
    allocated_map::Matrix{Int}
    classes::Vector{Int}
    demand_areas::Vector{Float64}
    allocated_areas::Vector{Int}
    relative_errors::Vector{Float64}
    iter_multipliers::Vector{Float64}
    iterations::Int
    converged::Bool
    change_fraction::Float64
end

function _normalize_suitability(suitability_maps, ny::Int, nx::Int)
    if suitability_maps isa AbstractArray{<:Real,3}
        size(suitability_maps, 1) == ny && size(suitability_maps, 2) == nx ||
            throw(LUCCError("suitability_maps spatial dims $(size(suitability_maps)[1:2]) != ($ny, $nx)"))
        K = size(suitability_maps, 3)
        S = Array{Float64,3}(undef, ny, nx, K)
        @inbounds for i in eachindex(S)
            v = Float64(suitability_maps[i])
            isfinite(v) || throw(LUCCError("suitability_maps entries must be finite"))
            S[i] = v
        end
        return S
    elseif suitability_maps isa AbstractVector
        K = length(suitability_maps)
        K >= 1 || throw(LUCCError("suitability_maps must be non-empty"))
        S = Array{Float64,3}(undef, ny, nx, K)
        for k in 1:K
            M = suitability_maps[k]
            M isa AbstractMatrix{<:Real} ||
                throw(LUCCError("suitability_maps[$k] must be a real matrix"))
            size(M) == (ny, nx) ||
                throw(LUCCError("suitability_maps[$k] size $(size(M)) != ($ny, $nx)"))
            @inbounds for c in 1:nx, r in 1:ny
                v = Float64(M[r, c])
                isfinite(v) || throw(LUCCError("suitability_maps entries must be finite"))
                S[r, c, k] = v
            end
        end
        return S
    else
        throw(ArgumentError("suitability_maps must be a 3D array (ny, nx, K) or vector of K matrices"))
    end
end

"""
    simulate_clues_lucc(initial_map, suitability_maps, demand_areas;
                        classes=nothing, elasticity=nothing,
                        transition_allowed=nothing, max_iter=500,
                        tol=1e-2, step_scale=0.5) -> CLUESResult

Allocate spatial land-use change across a landscape grid using the **Verburg et al. (2002)**
**CLUE-S** (*Conversion of Land Use and its Effects at Small regional extent*) iterative
competitive-advantage algorithm.

Each active cell `i` is assigned to the permitted class `k` maximising total propensity:

```math
T_{\\mathrm{PROP}, i, k} = P_{i, k} + \\mathrm{ELAS}_k \\cdot \\mathbb{1}[u_i^{(0)} = k] + \\mathrm{ITER}_k,
```

where `P_{i, k}` is the suitability score, `ELAS_k >= 0` is conversion elasticity (resistance
to conversion out of class `k`), and `ITER_k` is adjusted iteratively until the allocated
cell count for every class matches `demand_areas` within `max(tol * N_active, 1.0)` cells.

Arguments:
- `initial_map::AbstractMatrix{<:Integer}`: current land-use codes (`0` = masked inactive
  cells preserved unchanged).
- `suitability_maps`: `ny × nx × K` array or vector of `K` suitability matrices.
- `demand_areas::AbstractVector{<:Real}`: target cell counts per class (summing to the
  number of active cells `N_active`; if values sum to `1.0 ± 1e-6` while `N_active > 1`,
  they are interpreted as proportions and scaled by `N_active`).
- `classes`: optional vector of `K` class codes (default `1:K`).
- `elasticity`: optional length-`K` vector of nonnegative conversion elasticities.
- `transition_allowed`: optional `K × K` boolean conversion matrix (`[from, to]`).
- `max_iter::Int`: maximum number of multiplier adjustment iterations (default `500`).
- `tol::Real`: maximum relative area error `|A_k - D_k| / N_active` (default `1e-2`).
- `step_scale::Real`: initial multiplier update step size (default `0.5`).
"""
function simulate_clues_lucc(initial_map::AbstractMatrix{<:Integer},
                             suitability_maps,
                             demand_areas::AbstractVector{<:Real};
                             classes::Union{Nothing,AbstractVector{<:Integer}}=nothing,
                             elasticity::Union{Nothing,AbstractVector{<:Real}}=nothing,
                             transition_allowed::Union{Nothing,AbstractMatrix{Bool}}=nothing,
                             max_iter::Int=500,
                             tol::Real=1e-2,
                             step_scale::Real=0.5)
    ny, nx = size(initial_map)
    (ny >= 1 && nx >= 1) || throw(LUCCError("initial_map must be non-empty"))
    S = _normalize_suitability(suitability_maps, ny, nx)
    K = size(S, 3)

    cls = if classes === nothing
        collect(1:K)
    else
        length(classes) == K ||
            throw(LUCCError("classes length $(length(classes)) != $K suitability layers"))
        v = Int[Int(x) for x in classes]
        allunique(v) || throw(LUCCError("classes must be distinct"))
        v
    end
    c2idx = Dict{Int,Int}(c => k for (k, c) in enumerate(cls))

    # Build active cell list and initial class indices (0 = masked inactive)
    init_idx = zeros(Int, ny, nx)
    active_r = Int[]
    active_c = Int[]
    for c in 1:nx, r in 1:ny
        v = Int(initial_map[r, c])
        if v == 0 && !haskey(c2idx, 0)
            continue
        end
        k = get(c2idx, v, 0)
        k > 0 || throw(LUCCError("initial_map[$r, $c] = $v not in classes $cls"))
        init_idx[r, c] = k
        push!(active_r, r)
        push!(active_c, c)
    end
    N_act = length(active_r)
    N_act > 0 || throw(LUCCError("initial_map has no active cells"))

    length(demand_areas) == K ||
        throw(LUCCError("demand_areas length $(length(demand_areas)) != $K classes"))
    dem = Float64[Float64(x) for x in demand_areas]
    all(x -> isfinite(x) && x >= 0.0, dem) ||
        throw(LUCCError("demand_areas entries must be finite and >= 0"))
    s_dem = sum(dem)
    s_dem > 0.0 || throw(LUCCError("demand_areas must sum to a positive value"))
    if N_act > 1 && abs(s_dem - 1.0) <= 1e-6
        dem .*= N_act
    elseif abs(s_dem - N_act) > max(1e-3 * N_act, 1.0)
        throw(LUCCError("demand_areas sum ($s_dem) must equal active cells ($N_act) or 1.0"))
    end

    elas = if elasticity === nothing
        zeros(Float64, K)
    else
        length(elasticity) == K ||
            throw(LUCCError("elasticity length $(length(elasticity)) != $K"))
        e = Float64[Float64(x) for x in elasticity]
        all(x -> isfinite(x) && x >= 0.0, e) ||
            throw(LUCCError("elasticity entries must be finite and >= 0"))
        e
    end

    allowed = if transition_allowed === nothing
        trues(K, K)
    else
        size(transition_allowed) == (K, K) ||
            throw(LUCCError("transition_allowed size $(size(transition_allowed)) != ($K, $K)"))
        BitMatrix(transition_allowed)
    end
    for k in 1:K
        allowed[k, k] ||
            throw(LUCCError("diagonal transition_allowed[$k, $k] must be true"))
    end

    max_iter >= 1 || throw(ArgumentError("max_iter must be >= 1, got $max_iter"))
    tol_f = Float64(tol)
    (isfinite(tol_f) && tol_f > 0.0) ||
        throw(ArgumentError("tol must be finite and > 0, got $tol"))
    lr = Float64(step_scale)
    (isfinite(lr) && lr > 0.0) ||
        throw(ArgumentError("step_scale must be finite and > 0, got $step_scale"))

    # Precompute base propensity matrix B[idx, k] = P[r, c, k] + ELAS[k] * I(u0 == k),
    # or -Inf when transition is forbidden.
    B = Matrix{Float64}(undef, N_act, K)
    @inbounds for idx in 1:N_act
        r = active_r[idx]
        c = active_c[idx]
        u0 = init_idx[r, c]
        for k in 1:K
            if allowed[u0, k]
                B[idx, k] = S[r, c, k] + (u0 == k ? elas[k] : 0.0)
            else
                B[idx, k] = -Inf
            end
        end
    end

    # Iterative competitive-advantage adjustment (Verburg et al. 2002) with adaptive step
    # damping and best-iterate tracking for robust discrete-cell convergence.
    delta = zeros(Float64, K)
    best_delta = copy(delta)
    alloc_idx = Vector{Int}(undef, N_act)
    best_alloc = Vector{Int}(undef, N_act)
    counts = zeros(Int, K)
    best_counts = zeros(Int, K)

    cell_tol = max(tol_f * N_act, 1.0)
    best_err = Inf
    prev_l1 = Inf
    converged = false
    iters_done = 0

    for it in 1:max_iter
        iters_done = it
        fill!(counts, 0)
        @inbounds for idx in 1:N_act
            best_k = 1
            best_v = -Inf
            for k in 1:K
                v = B[idx, k] + delta[k]
                if v > best_v
                    best_v = v
                    best_k = k
                end
            end
            alloc_idx[idx] = best_k
            counts[best_k] += 1
        end

        max_err = 0.0
        l1_err = 0.0
        @inbounds for k in 1:K
            e = abs(dem[k] - counts[k])
            e > max_err && (max_err = e)
            l1_err += e
        end

        if max_err < best_err || (max_err == best_err && l1_err < prev_l1)
            best_err = max_err
            copyto!(best_delta, delta)
            copyto!(best_alloc, alloc_idx)
            copyto!(best_counts, counts)
        end

        if max_err <= cell_tol
            converged = true
            break
        end

        # Adaptive damping if L1 error oscillates
        if l1_err >= prev_l1
            lr = max(1e-4, lr * 0.85)
        end
        prev_l1 = l1_err

        # Multiplicative / proportional competitive-advantage shift
        mean_d = 0.0
        @inbounds for k in 1:K
            delta[k] += lr * (dem[k] - counts[k]) / N_act
            mean_d += delta[k]
        end
        mean_d /= K
        @inbounds for k in 1:K
            delta[k] -= mean_d
        end
    end

    out_map = Int.(initial_map)
    n_changed = 0
    @inbounds for idx in 1:N_act
        r = active_r[idx]
        c = active_c[idx]
        new_cls = cls[best_alloc[idx]]
        out_map[r, c] = new_cls
        best_alloc[idx] != init_idx[r, c] && (n_changed += 1)
    end
    rel_err = Float64[(best_counts[k] - dem[k]) / N_act for k in 1:K]

    return CLUESResult(out_map, cls, dem, best_counts, rel_err, best_delta, iters_done,
                       converged, n_changed / N_act)
end

# ==============================================================================
# 3. Disturbance Recovery & Engineering Resilience Metrics
# ==============================================================================

"""
    RecoveryMetricsResult

Immutable ecological disturbance-recovery summary returned by
[`disturbance_recovery_metrics`](@ref) (Pimm 1984; Hodgson et al. 2015;
Moreno-Mateos et al. 2017; Ingrisch & Bahn 2018).

Fields:
- `baseline::Float64`: pre-disturbance reference state `y₀`.
- `minimum_value::Float64`: minimum post-disturbance state `y_min` (at `trough_idx`).
- `trough_idx::Int`: time-series index of maximum impact (`>= disturbance_idx`).
- `resistance_drop::Float64`: absolute disturbance drop `y₀ - y_min` (`>= 0`).
- `resistance_ratio::Float64`: retained proportion `y_min / y₀` (or `1.0` when `y₀ == 0`).
- `recovery_time::Float64`: elapsed time `(t_rec - disturbance_idx) * dt` after trough
  until `y_t >= y_min + recovery_fraction * (y₀ - y_min)` (`Inf` if unrecovered).
- `recovery_rate::Float64`: mean post-trough engineering resilience rate
  `(y(t_rec) - y_min) / ((t_rec - trough_idx) * dt)` (`0.0` if unrecovered or zero drop).
- `latitude::Float64`: dimensionless recovery latitude `(y_end - y_min) / (y₀ - y_min)`
  (fraction of the initial drop recovered by the end of the observation window; `1.0` if
  no drop occurred).
- `recovery_debt::Float64`: cumulative integrated post-disturbance deficit
  `∑_{t >= disturbance_idx} max(0, y₀ - y_t) * dt` (Moreno-Mateos et al. 2017).
- `recovered::Bool`: whether the system reached the recovery criterion within the window.
"""
struct RecoveryMetricsResult
    baseline::Float64
    minimum_value::Float64
    trough_idx::Int
    resistance_drop::Float64
    resistance_ratio::Float64
    recovery_time::Float64
    recovery_rate::Float64
    latitude::Float64
    recovery_debt::Float64
    recovered::Bool
end

"""
    disturbance_recovery_metrics(time_series::AbstractVector{<:Real},
                                 disturbance_idx::Integer;
                                 baseline=nothing, recovery_fraction=0.95,
                                 dt=1.0) -> RecoveryMetricsResult

Quantify ecosystem resistance, engineering resilience recovery time, recovery latitude, and
cumulative recovery debt (Moreno-Mateos et al. 2017; Ingrisch & Bahn 2018) following a
disturbance pulse beginning at index `disturbance_idx`.

Arguments:
- `time_series`: vector of finite ecosystem state measurements (e.g., NDVI, biomass, stream
  water quality, or species richness).
- `disturbance_idx::Integer`: 1-based index of the disturbance onset (`1 <= disturbance_idx <= length(time_series)`).
- `baseline`: optional reference state `y₀` (defaults to the mean of `time_series[1:disturbance_idx-1]`
  when `disturbance_idx > 1`, or `time_series[1]` otherwise).
- `recovery_fraction::Real`: fraction of the resistance drop that must be regained to count
  as recovered (in `(0, 1]`, default `0.95`).
- `dt::Real`: sampling time step (`> 0`, default `1.0`).
"""
function disturbance_recovery_metrics(time_series::AbstractVector{<:Real},
                                      disturbance_idx::Integer;
                                      baseline::Union{Nothing,Real}=nothing,
                                      recovery_fraction::Real=0.95,
                                      dt::Real=1.0)
    n = length(time_series)
    n >= 2 || throw(LUCCError("time_series must have at least 2 observations"))
    d_idx = Int(disturbance_idx)
    (1 <= d_idx <= n) ||
        throw(LUCCError("disturbance_idx=$disturbance_idx out of bounds 1:$n"))
    rf = Float64(recovery_fraction)
    (isfinite(rf) && 0.0 < rf <= 1.0) ||
        throw(ArgumentError("recovery_fraction must lie in (0, 1], got $recovery_fraction"))
    dt_f = Float64(dt)
    (isfinite(dt_f) && dt_f > 0.0) ||
        throw(ArgumentError("dt must be finite and positive, got $dt"))

    y = Vector{Float64}(undef, n)
    for i in 1:n
        v = Float64(time_series[i])
        isfinite(v) || throw(LUCCError("time_series[$i] must be finite, got $v"))
        y[i] = v
    end

    y0 = if baseline === nothing
        d_idx > 1 ? mean(@view y[1:(d_idx - 1)]) : y[1]
    else
        b = Float64(baseline)
        isfinite(b) || throw(ArgumentError("baseline must be finite, got $baseline"))
        b
    end

    # Post-disturbance trough (minimum value at or after disturbance_idx)
    y_min = y[d_idx]
    trough_idx = d_idx
    for i in (d_idx + 1):n
        if y[i] < y_min
            y_min = y[i]
            trough_idx = i
        end
    end

    drop = max(0.0, y0 - y_min)
    res_ratio = y0 != 0.0 ? (y_min / y0) : (drop == 0.0 ? 1.0 : 0.0)

    # Cumulative recovery debt (Moreno-Mateos et al. 2017)
    debt = 0.0
    for i in d_idx:n
        def = y0 - y[i]
        def > 0.0 && (debt += def * dt_f)
    end

    if drop == 0.0
        return RecoveryMetricsResult(y0, y_min, trough_idx, 0.0, res_ratio, 0.0, 0.0, 1.0,
                                     debt, true)
    end

    threshold = y_min + rf * drop
    rec_idx = 0
    for i in (trough_idx + 1):n
        if y[i] >= threshold
            rec_idx = i
            break
        end
    end

    recovered = rec_idx > 0
    rec_time = recovered ? ((rec_idx - d_idx) * dt_f) : Inf
    rec_rate = if recovered && rec_idx > trough_idx
        (y[rec_idx] - y_min) / ((rec_idx - trough_idx) * dt_f)
    else
        0.0
    end
    lat = (y[n] - y_min) / drop

    return RecoveryMetricsResult(y0, y_min, trough_idx, drop, res_ratio, rec_time,
                                 rec_rate, lat, debt, recovered)
end
