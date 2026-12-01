# Catchment hydrology and topographic flow routing:
# - ElevationGrid (AbstractSpatialDomain) & Horn (1981) 3x3 slope/aspect
# - Barnes, Lehman & Mulla (2014) Priority-Flood depression filling (O(N log N))
# - O'Callaghan & Mark (1984) D8 and Tarboton (1997) D-infinity flow direction
# - Exact topological-order flow accumulation & Beven & Kirkby (1979) TWI
# - Horton-Strahler stream ordering, reach-network & watershed delineation
# - USDA NRCS SCS-CN storm runoff & Green & Ampt (1911) ponding/infiltration

# ==============================================================================
# 1. ElevationGrid (AbstractSpatialDomain)
# ==============================================================================

"""
    ElevationGrid(elevation; cell_size=30.0, dx=cell_size, dy=cell_size,
                  origin=(0.0, 0.0), crs=nothing)

Immutable 2D digital elevation model (DEM) implementing
`EcologicalInterfaces.AbstractSpatialDomain`.

Fields:
- `elevation::Matrix{Float64}`: `ny × nx` finite elevation raster (`m`), with row `1` at
  North, row `ny` at South, column `1` at West, and column `nx` at East.
- `dx::Float64`, `dy::Float64`: horizontal and vertical grid spacing (`m`, `> 0`).
- `origin::Tuple{Float64,Float64}`: `(xmin, ymin)` lower-left spatial origin.
- `crs::Union{Nothing,String}`: optional coordinate reference system identifier.

Implements `EcologicalInterfaces.spatial_crs`, `spatial_extent`, `spatial_resolution`, and
`spatial_orientation` (always `:north_up`).
"""
struct ElevationGrid <: EcologicalInterfaces.AbstractSpatialDomain
    elevation::Matrix{Float64}
    dx::Float64
    dy::Float64
    origin::Tuple{Float64,Float64}
    crs::Union{Nothing,String}

    function ElevationGrid(elevation::AbstractMatrix{<:Real};
                           cell_size::Real=30.0,
                           dx::Real=cell_size,
                           dy::Real=cell_size,
                           origin::Tuple{<:Real,<:Real}=(0.0, 0.0),
                           crs::Union{Nothing,AbstractString}=nothing)
        ny, nx = size(elevation)
        (ny >= 1 && nx >= 1) ||
            throw(HydrologyError("elevation matrix must be non-empty, got $(size(elevation))"))
        Z = Matrix{Float64}(undef, ny, nx)
        @inbounds for i in eachindex(Z)
            v = Float64(elevation[i])
            isfinite(v) ||
                throw(HydrologyError("elevation entries must be finite, got $v"))
            Z[i] = v
        end
        dx_f = Float64(dx)
        dy_f = Float64(dy)
        (isfinite(dx_f) && dx_f > 0.0) ||
            throw(HydrologyError("dx must be finite and positive, got $dx"))
        (isfinite(dy_f) && dy_f > 0.0) ||
            throw(HydrologyError("dy must be finite and positive, got $dy"))
        ox = Float64(origin[1])
        oy = Float64(origin[2])
        (isfinite(ox) && isfinite(oy)) ||
            throw(HydrologyError("origin coordinates must be finite, got $origin"))
        crs_s = crs === nothing ? nothing : String(crs)
        return new(Z, dx_f, dy_f, (ox, oy), crs_s)
    end
end

Base.size(dem::ElevationGrid) = size(dem.elevation)
Base.size(dem::ElevationGrid, d::Integer) = size(dem.elevation, d)

EcologicalInterfaces.spatial_crs(dem::ElevationGrid) = dem.crs
EcologicalInterfaces.spatial_resolution(dem::ElevationGrid) = (; dx=dem.dx, dy=dem.dy)
function EcologicalInterfaces.spatial_extent(dem::ElevationGrid)
    ny, nx = size(dem.elevation)
    ox, oy = dem.origin
    return (; xmin=ox, xmax=ox + nx * dem.dx, ymin=oy, ymax=oy + ny * dem.dy)
end

EcologicalInterfaces.spatial_orientation(::ElevationGrid) = :north_up

function Base.:(==)(a::ElevationGrid, b::ElevationGrid)
    return a.elevation == b.elevation && a.dx == b.dx && a.dy == b.dy &&
           a.origin == b.origin && a.crs == b.crs
end

"""
    coarsen_dem(dem::ElevationGrid, factor::Integer) -> ElevationGrid

Aggregate an [`ElevationGrid`](@ref) by an integer block factor `factor >= 1` using exact
block arithmetic averaging, scaling `(dx, dy)` by `factor` while preserving spatial origin
and CRS.
"""
function coarsen_dem(dem::ElevationGrid, factor::Integer)
    f = Int(factor)
    f >= 1 || throw(ArgumentError("coarsen factor must be >= 1, got $factor"))
    f == 1 && return dem
    ny, nx = size(dem.elevation)
    ny_c = cld(ny, f)
    nx_c = cld(nx, f)
    Z_c = Matrix{Float64}(undef, ny_c, nx_c)
    @inbounds for cc in 1:nx_c, rc in 1:ny_c
        r1 = (rc - 1) * f + 1
        r2 = min(ny, rc * f)
        c1 = (cc - 1) * f + 1
        c2 = min(nx, cc * f)
        s = 0.0
        cnt = 0
        for c in c1:c2, r in r1:r2
            s += dem.elevation[r, c]
            cnt += 1
        end
        Z_c[rc, cc] = s / cnt
    end
    return ElevationGrid(Z_c; dx=dem.dx * f, dy=dem.dy * f, origin=dem.origin, crs=dem.crs)
end

# ==============================================================================
# 2. Horn (1981) 3x3 Terrain Slope & Aspect (matching R terra::terrain)
# ==============================================================================

"""
    TerrainAttributes

Immutable output of [`terrain_slope_aspect`](@ref).

Fields:
- `slope::Matrix{Float64}`: terrain slope angle in `units` (`:radians` or `:degrees`).
- `aspect::Matrix{Float64}`: downslope azimuth clockwise from North in `[0, 2π)` (or
  `[0, 360)` for `:degrees`; `NaN` on flat cells or NaN-masked borders).
- `dzdx::Matrix{Float64}`: Horn (1981) east-west elevation gradient `∂z/∂x`.
- `dzdy::Matrix{Float64}`: Horn (1981) south-north elevation gradient `∂z/∂y`.
- `units::Symbol`: `:radians` or `:degrees`.
"""
struct TerrainAttributes
    slope::Matrix{Float64}
    aspect::Matrix{Float64}
    dzdx::Matrix{Float64}
    dzdy::Matrix{Float64}
    units::Symbol
end

"""
    terrain_slope_aspect(dem::ElevationGrid; units=:radians, border=:replicate) -> TerrainAttributes

Compute exact **Horn (1981)** 3×3 finite-difference terrain slope and downslope aspect
(matching `terra::terrain(..., neighbors=8)` on every interior cell).

Arguments:
- `units::Symbol`: `:radians` (default) or `:degrees`.
- `border::Symbol`: `:replicate` (default, replicates boundary rows/columns so every cell
  receives a finite slope) or `:nan` (marks the 1-cell outer border as `NaN`, matching
  `terra::terrain` border semantics).
"""
function terrain_slope_aspect(dem::ElevationGrid;
                              units::Symbol=:radians,
                              border::Symbol=:replicate)
    units in (:radians, :degrees) ||
        throw(ArgumentError("units must be :radians or :degrees, got :$units"))
    border in (:replicate, :nan) ||
        throw(ArgumentError("border must be :replicate or :nan, got :$border"))

    Z = dem.elevation
    ny, nx = size(Z)
    sl = fill(NaN, ny, nx)
    asp = fill(NaN, ny, nx)
    dzdx = fill(NaN, ny, nx)
    dzdy = fill(NaN, ny, nx)
    inv8x = 1.0 / (8.0 * dem.dx)
    inv8y = 1.0 / (8.0 * dem.dy)
    two_pi = 2.0 * pi
    to_deg = 180.0 / pi

    @inbounds for c in 1:nx, r in 1:ny
        if border === :nan && (r == 1 || r == ny || c == 1 || c == nx)
            continue
        end
        rm = r > 1 ? r - 1 : 1
        rp = r < ny ? r + 1 : ny
        cm = c > 1 ? c - 1 : 1
        cp = c < nx ? c + 1 : nx

        a = Z[rm, cm]
        b = Z[rm, c]
        cc = Z[rm, cp]
        d = Z[r, cm]
        f = Z[r, cp]
        g = Z[rp, cm]
        h = Z[rp, c]
        ii = Z[rp, cp]

        gx = ((cc + 2.0 * f + ii) - (a + 2.0 * d + g)) * inv8x
        gy = ((a + 2.0 * b + cc) - (g + 2.0 * h + ii)) * inv8y
        dzdx[r, c] = gx
        dzdy[r, c] = gy

        grad = hypot(gx, gy)
        s_rad = atan(grad)
        a_rad = grad > 0.0 ? mod(atan(-gx, -gy), two_pi) : NaN
        if units === :degrees
            sl[r, c] = s_rad * to_deg
            asp[r, c] = isnan(a_rad) ? NaN : a_rad * to_deg
        else
            sl[r, c] = s_rad
            asp[r, c] = a_rad
        end
    end

    return TerrainAttributes(sl, asp, dzdx, dzdy, units)
end

# ==============================================================================
# 3. Priority-Flood Depression Filling (Barnes, Lehman & Mulla 2014)
# ==============================================================================

"""
    fill_depressions(dem::ElevationGrid; epsilon=0.0) -> ElevationGrid

Hydrologically condition a DEM by filling all topographic depressions using the exact
**Barnes, Lehman & Mulla (2014)** Priority-Flood algorithm (*Computers & Geosciences*
62:117–127) in ``O(N \\log N)`` time with a pure-Julia binary min-heap and pit FIFO queue.

When `epsilon == 0.0` (default), `fill_depressions` is an exact mathematical closure
operator on DEMs:
1. **Extensive**: `fill_depressions(dem).elevation .>= dem.elevation` everywhere.
2. **Idempotent**: `fill_depressions(fill_depressions(dem)) == fill_depressions(dem)`.
3. **Order-preserving**: `Z₁ .<= Z₂` implies `fill(Z₁) .<= fill(Z₂)`.

Setting a small positive `epsilon > 0` (for example `1e-5`) additionally applies a minimal
strict downhill slope across filled flats to guarantee strictly positive drainage gradients
without flat-resolution ties.
"""
function fill_depressions(dem::ElevationGrid; epsilon::Real=0.0)
    eps_f = Float64(epsilon)
    (isfinite(eps_f) && eps_f >= 0.0) ||
        throw(HydrologyError("epsilon must be finite and >= 0, got $epsilon"))

    ny, nx = size(dem.elevation)
    Z = copy(dem.elevation)
    (ny <= 2 || nx <= 2) &&
        return ElevationGrid(Z; dx=dem.dx, dy=dem.dy, origin=dem.origin, crs=dem.crs)

    closed = falses(ny, nx)
    open_heap = _MinHeap{Float64,Int}()
    pit_queue = Int[]
    pit_head = 1
    lin = LinearIndices((ny, nx))
    cart = CartesianIndices((ny, nx))

    # Seed open priority queue with all perimeter cells
    @inbounds for c in 1:nx, r in 1:ny
        if r == 1 || r == ny || c == 1 || c == nx
            closed[r, c] = true
            _heap_push!(open_heap, Z[r, c], lin[r, c])
        end
    end

    @inbounds while pit_head <= length(pit_queue) || !isempty(open_heap)
        if pit_head <= length(pit_queue)
            u_idx = pit_queue[pit_head]
            pit_head += 1
            zu = Z[u_idx]
        else
            zu, u_idx = _heap_pop!(open_heap)
        end
        cu = cart[u_idx]
        ru, cu_col = cu[1], cu[2]

        for (dr, dc) in _OFFSETS_8
            rv = ru + dr
            cv = cu_col + dc
            (1 <= rv <= ny && 1 <= cv <= nx) || continue
            closed[rv, cv] && continue
            closed[rv, cv] = true
            v_idx = lin[rv, cv]
            zv = Z[rv, cv]
            threshold = eps_f > 0.0 ? (zu + eps_f) : zu
            if zv <= threshold
                Z[rv, cv] = threshold
                push!(pit_queue, v_idx)
            else
                _heap_push!(open_heap, zv, v_idx)
            end
        end
    end

    return ElevationGrid(Z; dx=dem.dx, dy=dem.dy, origin=dem.origin, crs=dem.crs)
end

# ==============================================================================
# 4. D8 (O'Callaghan & Mark 1984) & D-Infinity (Tarboton 1997) Flow Routing
# ==============================================================================

"""
    FlowDirectionD8

Immutable D8 steepest-descent flow-direction grid (**O'Callaghan & Mark 1984**).

Fields:
- `direction::Matrix{Int8}`: direction code in `1..8` (`1=E, 2=NE, 3=N, 4=NW, 5=W, 6=SW,
  7=S, 8=SE`, matching internal 8-neighbor offsets) or `0` for an outlet / sink cell.
- `target::Matrix{Int}`: column-major linear index of the unique downstream neighbor, or
  `0` for an outlet / sink cell.
- `slope::Matrix{Float64}`: steepest-descent D8 slope `(z_u - z_v) / d_uv` (`>= 0`).
- `dx::Float64`, `dy::Float64`: cell spacing (`m`).
- `origin::Tuple{Float64,Float64}`: spatial origin.
- `crs::Union{Nothing,String}`: coordinate reference system.
"""
struct FlowDirectionD8
    direction::Matrix{Int8}
    target::Matrix{Int}
    slope::Matrix{Float64}
    dx::Float64
    dy::Float64
    origin::Tuple{Float64,Float64}
    crs::Union{Nothing,String}
end

# Multi-source BFS flat resolver: assigns strictly acyclic targets on equal-elevation flats
# pointing toward the nearest flat-edge cell that already drains downhill or sits on the
# raster boundary.
function _resolve_flats_bfs!(target::Matrix{Int}, dir::Matrix{Int8}, Z::Matrix{Float64})
    ny, nx = size(Z)
    lin = LinearIndices((ny, nx))
    cart = CartesianIndices((ny, nx))
    visited = falses(ny, nx)
    queue = Int[]

    # Seed BFS with all cells that already have a downhill target OR lie on the raster border
    @inbounds for c in 1:nx, r in 1:ny
        if target[r, c] != 0 || r == 1 || r == ny || c == 1 || c == nx
            visited[r, c] = true
            push!(queue, lin[r, c])
        end
    end

    head = 1
    @inbounds while head <= length(queue)
        u_idx = queue[head]
        head += 1
        cu = cart[u_idx]
        ru, cu_col = cu[1], cu[2]
        zu = Z[ru, cu_col]
        for k in 1:8
            dr, dc = _OFFSETS_8[k]
            rv = ru + dr
            cv = cu_col + dc
            (1 <= rv <= ny && 1 <= cv <= nx) || continue
            visited[rv, cv] && continue
            if Z[rv, cv] == zu
                visited[rv, cv] = true
                target[rv, cv] = u_idx
                # Reverse direction from v -> u: opposite offset index in 1..8
                dir[rv, cv] = Int8(mod1(k + 4, 8))
                push!(queue, lin[rv, cv])
            end
        end
    end
    return nothing
end

"""
    flow_direction_d8(dem::ElevationGrid; resolve_flats=true) -> FlowDirectionD8

Compute **O'Callaghan & Mark (1984)** steepest-descent D8 flow directions on `dem`.

For each cell, selects the 8-neighbor maximising `(z_u - z_v) / d_uv > 0`. When
`resolve_flats=true` (default), interior flat regions (such as lakes produced by
`fill_depressions(dem; epsilon=0.0)`) are resolved by exact multi-source BFS toward flat
outlets, guaranteeing an acyclic drainage DAG on every hydrologically conditioned DEM.
"""
function flow_direction_d8(dem::ElevationGrid; resolve_flats::Bool=true)
    Z = dem.elevation
    ny, nx = size(Z)
    dir = zeros(Int8, ny, nx)
    target = zeros(Int, ny, nx)
    sl = zeros(Float64, ny, nx)
    lin = LinearIndices((ny, nx))
    dists = ntuple(k -> hypot(_OFFSETS_8[k][2] * dem.dx, _OFFSETS_8[k][1] * dem.dy), 8)

    @inbounds for c in 1:nx, r in 1:ny
        zu = Z[r, c]
        best_s = 0.0
        best_k = Int8(0)
        best_t = 0
        for k in 1:8
            dr, dc = _OFFSETS_8[k]
            rv = r + dr
            cv = c + dc
            (1 <= rv <= ny && 1 <= cv <= nx) || continue
            drop = zu - Z[rv, cv]
            if drop > 0.0
                s = drop / dists[k]
                if s > best_s
                    best_s = s
                    best_k = Int8(k)
                    best_t = lin[rv, cv]
                end
            end
        end
        dir[r, c] = best_k
        target[r, c] = best_t
        sl[r, c] = best_s
    end

    resolve_flats && _resolve_flats_bfs!(target, dir, Z)
    return FlowDirectionD8(dir, target, sl, dem.dx, dem.dy, dem.origin, dem.crs)
end

"""
    FlowDirectionDInf

Immutable **Tarboton (1997)** continuous-angle ``D_\\infty`` triangular-facet flow-direction
grid (*Water Resources Research* 33:309–319).

Fields:
- `angle::Matrix{Float64}`: continuous flow angle in `[0, 2π)` radians counter-clockwise
  from East (`NaN` for sinks/outlets).
- `slope::Matrix{Float64}`: steepest triangular-facet slope (`>= 0`).
- `target1::Matrix{Int}`, `target2::Matrix{Int}`: column-major linear indices of up to two
  downstream receiving neighbors (`0` if absent).
- `weight1::Matrix{Float64}`, `weight2::Matrix{Float64}`: flow split proportions summing
  to `1.0` for draining cells (and `0.0` for outlets/sinks).
- `dx::Float64`, `dy::Float64`: cell spacing (`m`).
- `origin::Tuple{Float64,Float64}`: spatial origin.
- `crs::Union{Nothing,String}`: coordinate reference system.
"""
struct FlowDirectionDInf
    angle::Matrix{Float64}
    slope::Matrix{Float64}
    target1::Matrix{Int}
    target2::Matrix{Int}
    weight1::Matrix{Float64}
    weight2::Matrix{Float64}
    dx::Float64
    dy::Float64
    origin::Tuple{Float64,Float64}
    crs::Union{Nothing,String}
end

# Tarboton (1997) Table 1: 8 triangular facets around cell e0 in (dr, dc) matrix coordinates
# (row 1 = North => dr = -1 is North, dc = +1 is East).
# Tuple: (dr1, dc1, dr2, dc2, d1_is_dx, ac_quarter_pi2, af_sign)
# Global angle theta = ac * (pi/2) + af * r, where r in [0, atan(d2/d1)].
const _TARBOTON_FACETS = ((0, 1, -1, 1, true, 0.0, 1.0),     # 1: E  -> NE (0 .. pi/4)
                          (-1, 0, -1, 1, false, 1.0, -1.0),  # 2: N  -> NE (pi/2 .. pi/4)
                          (-1, 0, -1, -1, false, 1.0, 1.0),  # 3: N  -> NW (pi/2 .. 3pi/4)
                          (0, -1, -1, -1, true, 2.0, -1.0),  # 4: W  -> NW (pi .. 3pi/4)
                          (0, -1, 1, -1, true, 2.0, 1.0),    # 5: W  -> SW (pi .. 5pi/4)
                          (1, 0, 1, -1, false, 3.0, -1.0),   # 6: S  -> SW (3pi/2 .. 5pi/4)
                          (1, 0, 1, 1, false, 3.0, 1.0),     # 7: S  -> SE (3pi/2 .. 7pi/4)
                          (0, 1, 1, 1, true, 4.0, -1.0))     # 8: E  -> SE (2pi .. 7pi/4)

"""
    flow_direction_dinf(dem::ElevationGrid; resolve_flats=true) -> FlowDirectionDInf

Compute exact **Tarboton (1997)** continuous-angle ``D_\\infty`` flow directions and
proportional downslope flow splits on `dem`.

Each cell examines all valid triangular facets formed by a cardinal neighbor `e₁` and an
adjacent diagonal neighbor `e₂`, choosing the facet with maximum positive downslope
gradient and splitting outflow proportionally between `e₁` and `e₂` according to the exact
facet angle `r ∈ [0, atan(d₂ / d₁)]`. Because strictly positive weights are assigned only
to strictly lower neighbors (with optional acyclic BFS flat resolution when
`resolve_flats=true`), the resulting flow graph is strictly acyclic and conserves mass
exactly.
"""
function flow_direction_dinf(dem::ElevationGrid; resolve_flats::Bool=true)
    Z = dem.elevation
    ny, nx = size(Z)
    dx, dy = dem.dx, dem.dy
    d_diag = hypot(dx, dy)
    ang = fill(NaN, ny, nx)
    sl = zeros(Float64, ny, nx)
    t1 = zeros(Int, ny, nx)
    t2 = zeros(Int, ny, nx)
    w1 = zeros(Float64, ny, nx)
    w2 = zeros(Float64, ny, nx)
    lin = LinearIndices((ny, nx))
    half_pi = 0.5 * pi
    two_pi = 2.0 * pi

    @inbounds for c in 1:nx, r in 1:ny
        e0 = Z[r, c]
        best_s = 0.0
        best_ang = NaN
        best_t1 = 0
        best_t2 = 0
        best_w1 = 0.0
        best_w2 = 0.0

        for f in 1:8
            dr1, dc1, dr2, dc2, d1_is_dx, ac, af = _TARBOTON_FACETS[f]
            r1, c1 = r + dr1, c + dc1
            r2, c2 = r + dr2, c + dc2
            (1 <= r1 <= ny && 1 <= c1 <= nx && 1 <= r2 <= ny && 1 <= c2 <= nx) || continue

            d1 = d1_is_dx ? dx : dy
            d2 = d1_is_dx ? dy : dx
            amax = atan(d2, d1)
            e1 = Z[r1, c1]
            e2 = Z[r2, c2]

            s1 = (e0 - e1) / d1
            s2 = (e1 - e2) / d2
            s_diag = (e0 - e2) / d_diag

            if s1 > 0.0 && s2 > 0.0
                r_fac = atan(s2, s1)
                if r_fac >= amax
                    r_fac = amax
                    s_fac = s_diag
                else
                    s_fac = hypot(s1, s2)
                end
            else
                if s1 >= s_diag
                    r_fac = 0.0
                    s_fac = s1
                else
                    r_fac = amax
                    s_fac = s_diag
                end
            end

            if s_fac > best_s
                best_s = s_fac
                best_ang = mod(ac * half_pi + af * r_fac, two_pi)
                if r_fac <= 0.0
                    best_t1 = lin[r1, c1]
                    best_t2 = 0
                    best_w1 = 1.0
                    best_w2 = 0.0
                elseif r_fac >= amax
                    best_t1 = lin[r2, c2]
                    best_t2 = 0
                    best_w1 = 1.0
                    best_w2 = 0.0
                else
                    p2 = r_fac / amax
                    best_t1 = lin[r1, c1]
                    best_t2 = lin[r2, c2]
                    best_w1 = 1.0 - p2
                    best_w2 = p2
                end
            end
        end

        # For raster edge cells where a cardinal neighbor along the boundary may be steeper
        # than any interior triangular facet, check single 8-neighbors on boundary cells.
        if r == 1 || r == ny || c == 1 || c == nx
            for k in 1:8
                dr, dc = _OFFSETS_8[k]
                rv, cv = r + dr, c + dc
                (1 <= rv <= ny && 1 <= cv <= nx) || continue
                drop = e0 - Z[rv, cv]
                if drop > 0.0
                    s_edge = drop / hypot(dc * dx, dr * dy)
                    if s_edge > best_s
                        best_s = s_edge
                        best_ang = mod(atan(-dr * dy, dc * dx), two_pi)
                        best_t1 = lin[rv, cv]
                        best_t2 = 0
                        best_w1 = 1.0
                        best_w2 = 0.0
                    end
                end
            end
        end

        ang[r, c] = best_ang
        sl[r, c] = best_s
        t1[r, c] = best_t1
        t2[r, c] = best_t2
        w1[r, c] = best_w1
        w2[r, c] = best_w2
    end

    if resolve_flats
        # Resolve interior flats via exact acyclic multi-source BFS
        dir_tmp = zeros(Int8, ny, nx)
        _resolve_flats_bfs!(t1, dir_tmp, Z)
        cart = CartesianIndices((ny, nx))
        @inbounds for i in eachindex(t1)
            if t1[i] != 0 && w1[i] == 0.0
                w1[i] = 1.0
                w2[i] = 0.0
                t2[i] = 0
                cu = cart[i]
                cv = cart[t1[i]]
                ang[i] = mod(atan(-(cv[1] - cu[1]) * dy, (cv[2] - cu[2]) * dx), two_pi)
            end
        end
    end

    return FlowDirectionDInf(ang, sl, t1, t2, w1, w2, dx, dy, dem.origin, dem.crs)
end

# ==============================================================================
# 5. Exact Topological Flow Accumulation & Topographic Wetness Index (TWI)
# ==============================================================================

"""
    flow_accumulation(fdir::Union{FlowDirectionD8,FlowDirectionDInf};
                      weights=nothing, area=false) -> Matrix{Float64}

Compute exact upstream contributing flow accumulation by Kahn's topological sort over the
drainage DAG for either [`FlowDirectionD8`](@ref) or [`FlowDirectionDInf`](@ref).

Each cell starts with unit weight `1.0` (inclusive of itself, or `weights[r, c]` if
provided) and passes its accumulated flow downstream along its outgoing edge(s). Setting
`area=true` multiplies accumulation by cell area `dx * dy` (`m^2`).

**Exact Mass Conservation**: the sum of accumulation over all outlet / sink cells equals
the total catchment weight (`ny * nx` for unit weights) to machine precision (`< 1e-11`).
"""
function flow_accumulation(fdir::FlowDirectionD8;
                           weights::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
                           area::Bool=false)
    ny, nx = size(fdir.target)
    N = ny * nx
    acc = if weights === nothing
        ones(Float64, ny, nx)
    else
        size(weights) == (ny, nx) ||
            throw(HydrologyError("weights size $(size(weights)) != ($ny, $nx)"))
        W = Matrix{Float64}(undef, ny, nx)
        @inbounds for i in eachindex(W)
            v = Float64(weights[i])
            (isfinite(v) && v >= 0.0) ||
                throw(HydrologyError("weights entries must be finite and >= 0, got $v"))
            W[i] = v
        end
        W
    end
    indeg = zeros(Int, N)
    targ = fdir.target
    @inbounds for i in 1:N
        ti = targ[i]
        ti > 0 && (indeg[ti] += 1)
    end
    queue = Int[]
    sizehint!(queue, N)
    @inbounds for i in 1:N
        indeg[i] == 0 && push!(queue, i)
    end
    head = 1
    @inbounds while head <= length(queue)
        u = queue[head]
        head += 1
        v = targ[u]
        if v > 0
            acc[v] += acc[u]
            indeg[v] -= 1
            indeg[v] == 0 && push!(queue, v)
        end
    end
    length(queue) == N ||
        throw(HydrologyError("D8 flow-direction graph contains a cycle ($(N - length(queue)) cells unvisited)"))
    area && (acc .*= (fdir.dx * fdir.dy))
    return acc
end

function flow_accumulation(fdir::FlowDirectionDInf;
                           weights::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
                           area::Bool=false)
    ny, nx = size(fdir.target1)
    N = ny * nx
    acc = if weights === nothing
        ones(Float64, ny, nx)
    else
        size(weights) == (ny, nx) ||
            throw(HydrologyError("weights size $(size(weights)) != ($ny, $nx)"))
        W = Matrix{Float64}(undef, ny, nx)
        @inbounds for i in eachindex(W)
            v = Float64(weights[i])
            (isfinite(v) && v >= 0.0) ||
                throw(HydrologyError("weights entries must be finite and >= 0, got $v"))
            W[i] = v
        end
        W
    end
    indeg = zeros(Int, N)
    t1 = fdir.target1
    t2 = fdir.target2
    w1 = fdir.weight1
    w2 = fdir.weight2
    @inbounds for i in 1:N
        u1 = t1[i]
        u2 = t2[i]
        (u1 > 0 && w1[i] > 0.0) && (indeg[u1] += 1)
        (u2 > 0 && w2[i] > 0.0) && (indeg[u2] += 1)
    end
    queue = Int[]
    sizehint!(queue, N)
    @inbounds for i in 1:N
        indeg[i] == 0 && push!(queue, i)
    end
    head = 1
    @inbounds while head <= length(queue)
        u = queue[head]
        head += 1
        au = acc[u]
        u1 = t1[u]
        if u1 > 0 && w1[u] > 0.0
            acc[u1] += w1[u] * au
            indeg[u1] -= 1
            indeg[u1] == 0 && push!(queue, u1)
        end
        u2 = t2[u]
        if u2 > 0 && w2[u] > 0.0
            acc[u2] += w2[u] * au
            indeg[u2] -= 1
            indeg[u2] == 0 && push!(queue, u2)
        end
    end
    length(queue) == N ||
        throw(HydrologyError("D-infinity flow-direction graph contains a cycle ($(N - length(queue)) cells unvisited)"))
    area && (acc .*= (fdir.dx * fdir.dy))
    return acc
end

"""
    topographic_wetness_index(acc::AbstractMatrix{<:Real}, slope::AbstractMatrix{<:Real};
                              dx=30.0, min_slope=1e-4) -> Matrix{Float64}
    topographic_wetness_index(dem::ElevationGrid, acc::AbstractMatrix{<:Real};
                              border=:replicate, dx=dem.dx, min_slope=1e-4) -> Matrix{Float64}

Compute the **Beven & Kirkby (1979)** TOPMODEL Topographic Wetness Index:

```math
\\mathrm{TWI} = \\ln\\!\\left(\\frac{\\alpha}{\\tan \\beta}\\right), \\qquad
\\alpha = \\mathrm{acc} \\cdot \\mathrm{dx},
```

where `acc` is upstream contributing flow accumulation in cell counts, `dx` is the cell
spacing (`m`), and `slope` is the terrain slope angle `β` in radians (clamped below by
`min_slope > 0` to avoid division by zero on flat valley bottoms).

When called with an [`ElevationGrid`](@ref) `dem` and flow-accumulation matrix `acc`,
Horn (1981) cell slopes in radians are computed directly from `dem` (using `dem.dx` and
`dem.dy` via [`terrain_slope_aspect`](@ref)) and forwarded to
`topographic_wetness_index(acc, slope; dx=dx, min_slope=min_slope)`.
"""
function topographic_wetness_index(acc::AbstractMatrix{<:Real},
                                   slope::AbstractMatrix{<:Real};
                                   dx::Real=30.0,
                                   min_slope::Real=1e-4)
    size(acc) == size(slope) ||
        throw(HydrologyError("acc size $(size(acc)) != slope size $(size(slope))"))
    dx_f = Float64(dx)
    (isfinite(dx_f) && dx_f > 0.0) ||
        throw(HydrologyError("dx must be finite and positive, got $dx"))
    ms = Float64(min_slope)
    (isfinite(ms) && 0.0 < ms < 0.5 * pi) ||
        throw(HydrologyError("min_slope must lie in (0, π/2), got $min_slope"))

    ny, nx = size(acc)
    twi = Matrix{Float64}(undef, ny, nx)
    @inbounds for i in eachindex(twi)
        a = Float64(acc[i])
        b = Float64(slope[i])
        if isnan(a) || isnan(b)
            twi[i] = NaN
        else
            a > 0.0 || throw(HydrologyError("flow accumulation must be > 0, got $a"))
            beta = max(b, ms)
            twi[i] = log((a * dx_f) / tan(beta))
        end
    end
    return twi
end

function topographic_wetness_index(dem::ElevationGrid,
                                   acc::AbstractMatrix{<:Real};
                                   border::Symbol=:replicate,
                                   dx::Real=dem.dx,
                                   min_slope::Real=1e-4)
    size(dem.elevation) == size(acc) ||
        throw(HydrologyError("dem size $(size(dem.elevation)) != acc size $(size(acc))"))
    terr = terrain_slope_aspect(dem; units=:radians, border=border)
    return topographic_wetness_index(acc, terr.slope; dx=dx, min_slope=min_slope)
end

# ==============================================================================
# 6. Stream Delineation, Horton-Strahler Ordering & Watershed Delineation
# ==============================================================================

"""
    strahler_order(fdir::FlowDirectionD8, stream_mask::AbstractMatrix{Bool}) -> Matrix{Int}

Compute exact **Horton–Strahler** stream order for every stream cell in `stream_mask` under
a D8 flow-direction grid `fdir`. Non-stream cells receive `0`; headwater stream cells
receive `1`; at a confluence whose highest upstream order `m` enters from two or more
tributaries the order increments to `m + 1`, otherwise it remains `m`.
"""
function strahler_order(fdir::FlowDirectionD8, stream_mask::AbstractMatrix{Bool})
    ny, nx = size(fdir.target)
    size(stream_mask) == (ny, nx) ||
        throw(HydrologyError("stream_mask size $(size(stream_mask)) != ($ny, $nx)"))
    N = ny * nx
    targ = fdir.target
    indeg = zeros(Int, N)
    @inbounds for u in 1:N
        stream_mask[u] || continue
        v = targ[u]
        (v > 0 && stream_mask[v]) && (indeg[v] += 1)
    end
    queue = Int[]
    @inbounds for u in 1:N
        (stream_mask[u] && indeg[u] == 0) && push!(queue, u)
    end
    max_in = zeros(Int, N)
    cnt_max = zeros(Int, N)
    order = zeros(Int, ny, nx)
    head = 1
    @inbounds while head <= length(queue)
        u = queue[head]
        head += 1
        ord_u = if max_in[u] == 0
            1
        elseif cnt_max[u] >= 2
            max_in[u] + 1
        else
            max_in[u]
        end
        order[u] = ord_u
        v = targ[u]
        if v > 0 && stream_mask[v]
            if ord_u > max_in[v]
                max_in[v] = ord_u
                cnt_max[v] = 1
            elseif ord_u == max_in[v]
                cnt_max[v] += 1
            end
            indeg[v] -= 1
            indeg[v] == 0 && push!(queue, v)
        end
    end
    return order
end

"""
    StreamNetwork

Immutable delineated D8 stream channel network with Horton–Strahler ordering and
confluence-segmented reaches, directly exportable to `LandscapeConnectivity.RiverNetwork`
via [`hydrology_to_river_network`](@ref).

Fields:
- `stream_mask::BitMatrix`: delineated channel cells (`acc >= threshold`).
- `strahler::Matrix{Int}`: cell-level Horton–Strahler order (`0` outside channels).
- `reach_id::Matrix{Int}`: cell-level reach segment identifier (`1..R`, `0` outside channels).
- `reach_lengths::Vector{Float64}`: physical length (`m`, strictly `> 0`) of each reach.
- `reach_edges::Vector{Tuple{Int,Int}}`: directed `(upstream_reach, downstream_reach)` DAG
  edges.
- `reach_orders::Vector{Int}`: Horton–Strahler order of each reach.
- `reach_outlets::Vector{Int}`: sink/outlet reach indices (out-degree `0`).
- `reach_cells::Vector{Vector{Tuple{Int,Int}}}`: ordered `(row, col)` cells comprising each
  reach (upstream to downstream).
- `threshold::Float64`: flow-accumulation threshold used for channel initiation.
- `dx::Float64`, `dy::Float64`: cell spacing (`m`).
"""
struct StreamNetwork
    stream_mask::BitMatrix
    strahler::Matrix{Int}
    reach_id::Matrix{Int}
    reach_lengths::Vector{Float64}
    reach_edges::Vector{Tuple{Int,Int}}
    reach_orders::Vector{Int}
    reach_outlets::Vector{Int}
    reach_cells::Vector{Vector{Tuple{Int,Int}}}
    threshold::Float64
    dx::Float64
    dy::Float64
end

"""
    delineate_streams(fdir::FlowDirectionD8, acc::AbstractMatrix{<:Real};
                      threshold::Real) -> StreamNetwork

Delineate stream channels where `acc >= threshold`, compute exact Horton–Strahler orders,
and segment channels at every confluence into a directed reach DAG ([`StreamNetwork`](@ref)).
"""
function delineate_streams(fdir::FlowDirectionD8, acc::AbstractMatrix{<:Real};
                           threshold::Real)
    ny, nx = size(fdir.target)
    size(acc) == (ny, nx) ||
        throw(HydrologyError("acc size $(size(acc)) != ($ny, $nx)"))
    th = Float64(threshold)
    (isfinite(th) && th > 0.0) ||
        throw(HydrologyError("stream threshold must be finite and positive, got $threshold"))

    mask = BitMatrix(undef, ny, nx)
    n_stream = 0
    @inbounds for i in eachindex(mask)
        s = Float64(acc[i]) >= th
        mask[i] = s
        s && (n_stream += 1)
    end
    n_stream > 0 ||
        throw(HydrologyError("no stream cells exceed threshold=$threshold (max acc=$(maximum(acc)))"))

    ord = strahler_order(fdir, mask)
    N = ny * nx
    targ = fdir.target
    cart = CartesianIndices((ny, nx))

    # Stream in-degree of every stream cell
    in_deg = zeros(Int, N)
    @inbounds for u in 1:N
        mask[u] || continue
        v = targ[u]
        (v > 0 && mask[v]) && (in_deg[v] += 1)
    end

    # Reach starts at every headwater (in_deg == 0) and every confluence (in_deg >= 2)
    starts = Int[]
    @inbounds for u in 1:N
        (mask[u] && (in_deg[u] == 0 || in_deg[u] >= 2)) && push!(starts, u)
    end

    R = length(starts)
    reach_id = zeros(Int, ny, nx)
    reach_lengths = Vector{Float64}(undef, R)
    reach_orders = Vector{Int}(undef, R)
    reach_cells = Vector{Vector{Tuple{Int,Int}}}(undef, R)
    reach_down_cell = zeros(Int, R)
    unit_len = 0.5 * (fdir.dx + fdir.dy)

    for rid in 1:R
        u = starts[rid]
        cells = Tuple{Int,Int}[]
        len_m = 0.0
        reach_orders[rid] = ord[u]
        while true
            reach_id[u] = rid
            cu = cart[u]
            push!(cells, (cu[1], cu[2]))
            v = targ[u]
            if v > 0 && mask[v]
                cv = cart[v]
                step_m = hypot((cv[2] - cu[2]) * fdir.dx, (cv[1] - cu[1]) * fdir.dy)
                len_m += step_m
                if in_deg[v] >= 2
                    # Reached downstream confluence; record link target and stop this reach
                    reach_down_cell[rid] = v
                    break
                else
                    u = v
                end
            else
                # Reached basin outlet; add one cell-width terminal length
                len_m += unit_len
                reach_down_cell[rid] = 0
                break
            end
        end
        reach_lengths[rid] = max(len_m, unit_len)
        reach_cells[rid] = cells
    end

    edges = Tuple{Int,Int}[]
    outlets = Int[]
    for rid in 1:R
        dc = reach_down_cell[rid]
        if dc > 0
            dst_rid = reach_id[dc]
            dst_rid > 0 && push!(edges, (rid, dst_rid))
        else
            push!(outlets, rid)
        end
    end

    return StreamNetwork(mask, ord, reach_id, reach_lengths, edges, reach_orders, outlets,
                         reach_cells, th, fdir.dx, fdir.dy)
end

"""
    delineate_watershed(fdir::FlowDirectionD8, outlets) -> Matrix{Int}

Delineate contributing upstream catchment(s) draining to one or more `outlets` (a single
`(row, col)` tuple / linear index, or a vector of outlet cells). Returns an `Int` matrix
where cell `(r, c)` holds `k` if it drains to the `k`-th outlet (or `0` if it drains
elsewhere).
"""
function delineate_watershed(fdir::FlowDirectionD8, outlets)
    ny, nx = size(fdir.target)
    N = ny * nx
    lin = LinearIndices((ny, nx))
    out_list = if outlets isa Tuple{Integer,Integer} || outlets isa Integer ||
                  outlets isa CartesianIndex{2}
        Int[let rc = _resolve_cell_coord(outlets, ny, nx, :outlets)
                lin[rc[1], rc[2]]
            end]
    else
        ids = Int[]
        for item in outlets
            rc = _resolve_cell_coord(item, ny, nx, :outlets)
            push!(ids, lin[rc[1], rc[2]])
        end
        ids
    end
    isempty(out_list) && throw(HydrologyError("at least one watershed outlet is required"))

    # Build reverse adjacency list (downstream -> upstream children)
    children = [Int[] for _ in 1:N]
    targ = fdir.target
    @inbounds for u in 1:N
        v = targ[u]
        v > 0 && push!(children[v], u)
    end

    ws = zeros(Int, ny, nx)
    queue = Int[]
    for (k, o_idx) in enumerate(out_list)
        ws[o_idx] == 0 || continue
        ws[o_idx] = k
        push!(queue, o_idx)
    end
    head = 1
    @inbounds while head <= length(queue)
        v = queue[head]
        head += 1
        lbl = ws[v]
        for u in children[v]
            if ws[u] == 0
                ws[u] = lbl
                push!(queue, u)
            end
        end
    end
    return ws
end

# ==============================================================================
# 7. USDA NRCS SCS Curve Number Storm Runoff & Green-Ampt Infiltration
# ==============================================================================

"""
    scs_cn_retention(CN::Real) -> Float64

Maximum potential soil-moisture retention `S = 25400 / CN - 254` (`mm`) for USDA NRCS
Curve Number `CN ∈ (0, 100]`.
"""
function scs_cn_retention(CN::Real)
    cn = Float64(CN)
    (isfinite(cn) && 0.0 < cn <= 100.0) ||
        throw(HydrologyError("Curve Number CN must lie in (0, 100], got $CN"))
    return 25400.0 / cn - 254.0
end

"""
    scs_cn_runoff(P::Real, CN::Real; Ia_ratio=0.2) -> Float64
    scs_cn_runoff(P::AbstractArray{<:Real}, CN; Ia_ratio=0.2) -> Array{Float64}
    scs_cn_runoff(P::Real, CN::AbstractArray{<:Real}; Ia_ratio=0.2) -> Array{Float64}

Compute exact **USDA NRCS Soil Conservation Service Curve Number** direct storm runoff
`Q` (`mm`) from storm precipitation `P` (`mm`, `>= 0`) and Curve Number `CN ∈ (0, 100]`:

```math
S = \\frac{25400}{\\mathrm{CN}} - 254, \\qquad I_a = \\lambda S, \\qquad
Q = \\begin{cases}
0, & P \\le I_a, \\\\
\\dfrac{(P - I_a)^2}{P - I_a + S}, & P > I_a,
\\end{cases}
```

with initial-abstraction ratio `Ia_ratio` ``\\lambda`` (default `0.2`, USDA NEH-4 / TR-55).
"""
function scs_cn_runoff(P::Real, CN::Real; Ia_ratio::Real=0.2)
    p = Float64(P)
    (isfinite(p) && p >= 0.0) ||
        throw(HydrologyError("precipitation P must be finite and >= 0, got $P"))
    lam = Float64(Ia_ratio)
    (isfinite(lam) && lam >= 0.0) ||
        throw(HydrologyError("Ia_ratio must be finite and >= 0, got $Ia_ratio"))
    S = scs_cn_retention(CN)
    Ia = lam * S
    p <= Ia && return 0.0
    pe = p - Ia
    return (pe * pe) / (pe + S)
end

function scs_cn_runoff(P::AbstractArray{<:Real}, CN::Real; Ia_ratio::Real=0.2)
    return map(p -> scs_cn_runoff(p, CN; Ia_ratio), P)
end

function scs_cn_runoff(P::Real, CN::AbstractArray{<:Real}; Ia_ratio::Real=0.2)
    return map(cn -> scs_cn_runoff(P, cn; Ia_ratio), CN)
end

function scs_cn_runoff(P::AbstractArray{<:Real}, CN::AbstractArray{<:Real};
                       Ia_ratio::Real=0.2)
    size(P) == size(CN) ||
        throw(HydrologyError("P size $(size(P)) != CN size $(size(CN))"))
    return map((p, cn) -> scs_cn_runoff(p, cn; Ia_ratio), P, CN)
end

"""
    post_fire_curve_number(base_cn, burn_severity; delta_cn_max=20.0) -> Float64 / Array{Float64}

Model post-wildfire soil water repellency and canopy loss as Curve Number inflation
`min(98.0, base_cn + delta_cn_max * clamp(burn_severity, 0, 1))`, following USDA BAER
post-fire hydrologic response guidelines (Moody & Martin 2001; Foltz et al. 2009).
"""
function post_fire_curve_number(base_cn::Real, burn_severity::Real;
                                delta_cn_max::Real=20.0)
    cn = Float64(base_cn)
    (isfinite(cn) && 0.0 < cn <= 100.0) ||
        throw(HydrologyError("base_cn must lie in (0, 100], got $base_cn"))
    sev = Float64(burn_severity)
    (isfinite(sev) && 0.0 <= sev <= 1.0) ||
        throw(HydrologyError("burn_severity must lie in [0, 1], got $burn_severity"))
    dmax = Float64(delta_cn_max)
    (isfinite(dmax) && dmax >= 0.0) ||
        throw(HydrologyError("delta_cn_max must be finite and >= 0, got $delta_cn_max"))
    return min(98.0, cn + dmax * sev)
end

function post_fire_curve_number(base_cn::AbstractArray{<:Real},
                                burn_severity::AbstractArray{<:Real};
                                delta_cn_max::Real=20.0)
    size(base_cn) == size(burn_severity) ||
        throw(HydrologyError("base_cn size $(size(base_cn)) != burn_severity size $(size(burn_severity))"))
    return map((cn, s) -> post_fire_curve_number(cn, s; delta_cn_max), base_cn,
               burn_severity)
end

"""
    GreenAmptResult

Immutable output of [`green_ampt_infiltration`](@ref) (**Green & Ampt 1911**;
**Mein & Larson 1973**).

Fields:
- `t::Float64`: elapsed storm duration (`h` or consistent time unit).
- `ponding_time::Float64`: time to surface ponding `t_p` (`Inf` if `rainfall_rate <= K`).
- `ponding_infiltration::Float64`: cumulative infiltration at ponding `F_p` (`Inf` if no
  ponding).
- `cumulative_infiltration::Float64`: cumulative infiltration `F(t)` (`mm` or consistent
  length unit).
- `infiltration_rate::Float64`: instantaneous infiltration rate `f(t)` (`mm/h`).
- `cumulative_runoff::Float64`: cumulative rainfall excess `Q(t) = max(0, i*t - F(t))`.
- `ponded::Bool`: whether surface ponding has occurred by time `t`.
"""
struct GreenAmptResult
    t::Float64
    ponding_time::Float64
    ponding_infiltration::Float64
    cumulative_infiltration::Float64
    infiltration_rate::Float64
    cumulative_runoff::Float64
    ponded::Bool
end

"""
    green_ampt_infiltration(t::Real, K::Real, psi::Real, delta_theta::Real,
                            rainfall_rate::Real; max_iter=100, tol=1e-12) -> GreenAmptResult
    green_ampt_infiltration(times::AbstractVector{<:Real}, K, psi, delta_theta,
                            rainfall_rate; kwargs...) -> Vector{GreenAmptResult}

Solve the exact **Green & Ampt (1911) / Mein & Larson (1973)** infiltration and ponding
equations by Newton–Raphson iteration:

- Saturated hydraulic conductivity `K > 0` (e.g. `mm/h`),
- Wetting-front capillary suction head `psi > 0` (e.g. `mm`),
- Initial soil-moisture deficit `delta_theta = θ_s - θ_i ∈ (0, 1]`,
- Constant storm rainfall intensity `rainfall_rate >= 0` (e.g. `mm/h`).

When `rainfall_rate <= K`, no ponding occurs (`t_p = Inf`, `F(t) = i*t`, `Q(t) = 0`).
When `rainfall_rate > K`, ponding occurs at `F_p = K ψ Δθ / (i - K)`, `t_p = F_p / i`,
and for `t > t_p` cumulative infiltration `F(t) > F_p` satisfies

```math
F - F_p - \\psi \\Delta\\theta \\ln\\!\\left(\\frac{F + \\psi \\Delta\\theta}{F_p + \\psi \\Delta\\theta}\\right) = K (t - t_p).
```
"""
function green_ampt_infiltration(t::Real, K::Real, psi::Real, delta_theta::Real,
                                 rainfall_rate::Real;
                                 max_iter::Int=100,
                                 tol::Real=1e-13)
    tf = Float64(t)
    Kf = Float64(K)
    psif = Float64(psi)
    dtf = Float64(delta_theta)
    ir = Float64(rainfall_rate)
    (isfinite(tf) && tf >= 0.0) ||
        throw(HydrologyError("time t must be finite and >= 0, got $t"))
    (isfinite(Kf) && Kf > 0.0) ||
        throw(HydrologyError("saturated hydraulic conductivity K must be > 0, got $K"))
    (isfinite(psif) && psif > 0.0) ||
        throw(HydrologyError("capillary suction head psi must be > 0, got $psi"))
    (isfinite(dtf) && 0.0 < dtf <= 1.0) ||
        throw(HydrologyError("moisture deficit delta_theta must lie in (0, 1], got $delta_theta"))
    (isfinite(ir) && ir >= 0.0) ||
        throw(HydrologyError("rainfall_rate must be finite and >= 0, got $rainfall_rate"))

    if ir <= Kf
        F = ir * tf
        return GreenAmptResult(tf, Inf, Inf, F, ir, 0.0, false)
    end

    psi_dt = psif * dtf
    Fp = Kf * psi_dt / (ir - Kf)
    tp = Fp / ir

    if tf <= tp
        F = ir * tf
        return GreenAmptResult(tf, tp, Fp, F, ir, 0.0, tf == tp)
    end

    rhs = Kf * (tf - tp)
    # Tight upper-asymptotic initial guess strictly > Fp
    F = Fp + rhs + psi_dt * log(1.0 + rhs / (Fp + psi_dt))
    tol_f = Float64(tol)
    denom_ref = Fp + psi_dt
    for _ in 1:max_iter
        g = F - Fp - psi_dt * log((F + psi_dt) / denom_ref) - rhs
        gp = F / (F + psi_dt)
        step = g / gp
        F_new = F - step
        F_new <= Fp && (F_new = 0.5 * (F + Fp))
        if abs(F_new - F) <= tol_f * max(1.0, F_new) && abs(g) <= tol_f * max(1.0, F_new)
            F = F_new
            break
        end
        F = F_new
    end

    f_rate = Kf * (1.0 + psi_dt / F)
    runoff = max(0.0, ir * tf - F)
    return GreenAmptResult(tf, tp, Fp, F, f_rate, runoff, true)
end

function green_ampt_infiltration(times::AbstractVector{<:Real}, K::Real, psi::Real,
                                 delta_theta::Real, rainfall_rate::Real; kwargs...)
    return GreenAmptResult[green_ampt_infiltration(t, K, psi, delta_theta, rainfall_rate;
                                                   kwargs...) for t in times]
end
