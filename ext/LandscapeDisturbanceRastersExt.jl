"""
    LandscapeDisturbanceRastersExt

Weak-dependency extension converting between `Rasters.jl` (`AbstractRaster`,
`AbstractRasterStack`) and `LandscapeDisturbance.jl` (`ElevationGrid`, `FireLandscape`)
while strictly preserving `:north_up` (`row 1 = North`) orientation.
"""
module LandscapeDisturbanceRastersExt

using LandscapeDisturbance: ElevationGrid, FireLandscape, FuelModel, FuelModelError,
    HydrologyError, anderson_fuel_models
using Rasters: Rasters
using Statistics: mean

function _crs_from_raster(obj)
    c = Rasters.crs(obj)
    c === nothing && return nothing
    if c isa Rasters.EPSG
        vals = c.val
        if length(vals) == 1
            return "EPSG:" * string(vals[1])
        end
    end
    return string(c)
end

function _crs_to_raster(crs::Union{Nothing, String})
    crs === nothing && return nothing
    m = match(r"^EPSG:(\d+)$"i, strip(crs))
    if m !== nothing
        return Rasters.EPSG(parse(Int, m.captures[1]))
    end
    return nothing
end

function _extract_xy_axes(r::Rasters.AbstractRaster, err_fn)
    xdim = Rasters.dims(r, Rasters.X)
    ydim = Rasters.dims(r, Rasters.Y)
    (xdim === nothing || ydim === nothing || ndims(r) != 2) &&
        throw(err_fn("Raster must be 2D and carry both X and Y dimensions"))
    ix_dim = Rasters.dimnum(r, Rasters.X)
    iy_dim = Rasters.dimnum(r, Rasters.Y)
    xs = Float64.(collect(Rasters.lookup(xdim)))
    ys = Float64.(collect(Rasters.lookup(ydim)))
    (isempty(xs) || isempty(ys)) &&
        throw(err_fn("Raster X and Y axes must be non-empty"))
    (all(isfinite, xs) && all(isfinite, ys)) ||
        throw(err_fn("Raster X and Y coordinates must be finite"))
    return xs, ys, ix_dim, iy_dim
end

function _axis_spacing(coords_asc::Vector{Float64}, axis_name::String, err_fn)
    length(coords_asc) == 1 && return 1.0
    diffs = diff(coords_asc)
    all(>(0.0), diffs) ||
        throw(err_fn("Raster $axis_name coordinates must be strictly monotonic"))
    return mean(diffs)
end

# Extract a 2D Float64 matrix oriented strictly :north_up (row 1 = North = ymax,
# col 1 = West = xmin), mapping missing / missingval entries to NaN.
function _raster_to_north_up_matrix(r::Rasters.AbstractRaster, err_fn)
    xs0, ys0, ix_dim, iy_dim = _extract_xy_axes(r, err_fn)
    raw = Array(r)
    raw_yx = (iy_dim == 1 && ix_dim == 2) ? raw : permutedims(raw, (2, 1))
    ny, nx = size(raw_yx)
    (ny == length(ys0) && nx == length(xs0)) ||
        throw(err_fn("Raster array size $(size(raw_yx)) does not match ($(length(ys0)), $(length(xs0)))"))

    mv = Rasters.missingval(r)
    has_mv = mv !== nothing && !ismissing(mv)
    mat = Matrix{Float64}(undef, ny, nx)
    @inbounds for j in 1:nx, i in 1:ny
        v = raw_yx[i, j]
        if ismissing(v) || (has_mv && isequal(v, mv))
            mat[i, j] = NaN
        else
            mat[i, j] = Float64(v)
        end
    end

    # Strictly ascending X (West -> East)
    x_ascending = length(xs0) <= 1 || xs0[1] < xs0[end]
    xs_asc = x_ascending ? xs0 : reverse(xs0)
    if !x_ascending
        mat = reverse(mat; dims = 2)
    end

    # Strictly :north_up Y (row 1 = North = ymax, row ny = South = ymin)
    y_ascending = length(ys0) <= 1 || ys0[1] < ys0[end]
    ys_asc = y_ascending ? ys0 : reverse(ys0)
    if y_ascending && ny > 1
        mat = reverse(mat; dims = 1)
    end

    dx = _axis_spacing(xs_asc, "X", err_fn)
    dy = _axis_spacing(ys_asc, "Y", err_fn)
    ox = xs_asc[1] - 0.5 * dx
    oy = ys_asc[1] - 0.5 * dy
    return mat, dx, dy, (ox, oy)
end

function _elevation_grid_from_raster(
        r::Rasters.AbstractRaster;
        crs::Union{Nothing, AbstractString} = nothing
    )
    mat, dx, dy, origin = _raster_to_north_up_matrix(r, HydrologyError)
    crs_val = crs !== nothing ? String(crs) : _crs_from_raster(r)
    return ElevationGrid(mat; dx = dx, dy = dy, origin = origin, crs = crs_val)
end

function _elevation_grid_to_raster(
        dem::ElevationGrid;
        name::Symbol = :elevation,
        descending_y::Bool = false
    )
    ny, nx = size(dem.elevation)
    ox, oy = dem.origin
    xs = range(ox + 0.5 * dem.dx; step = dem.dx, length = nx)
    ys_asc = range(oy + 0.5 * dem.dy; step = dem.dy, length = ny)
    # ElevationGrid is strictly :north_up (row 1 = North = ymax).
    if descending_y
        ys = reverse(ys_asc)
        data_xy = permutedims(dem.elevation, (2, 1))
    else
        ys = ys_asc
        data_xy = permutedims(reverse(dem.elevation; dims = 1), (2, 1))
    end
    dims = (Rasters.X(xs), Rasters.Y(ys))
    crs_obj = _crs_to_raster(dem.crs)
    return Rasters.Raster(data_xy, dims; name = name, crs = crs_obj)
end

function _fuel_err(msg::AbstractString)
    return FuelModelError(:raster_stack, nothing, msg)
end

function _fire_landscape_from_raster_stack(
        rs::Rasters.AbstractRasterStack;
        fuel_layer::Symbol = :fuel_ids,
        elevation_layer::Symbol = :elevation,
        moisture_dead_layer::Symbol = :moisture_dead,
        moisture_live_layer::Symbol = :moisture_live,
        fuel_break_layer::Symbol = :fuel_break,
        moisture_dead::Real = 0.06,
        moisture_live::Real = 1.0,
        fuel_catalog::AbstractDict{<:Integer, FuelModel} = anderson_fuel_models(),
        crs::Union{Nothing, AbstractString} = nothing
    )
    haskey(rs, fuel_layer) ||
        throw(
        FuelModelError(
            :fuel_ids, keys(rs),
            "RasterStack does not contain required fuel layer :$fuel_layer"
        )
    )
    fuel_raw, dx, dy, origin = _raster_to_north_up_matrix(rs[fuel_layer], _fuel_err)
    ny, nx = size(fuel_raw)
    fuel_ids = Matrix{Int}(undef, ny, nx)
    @inbounds for j in 1:nx, i in 1:ny
        v = fuel_raw[i, j]
        if isnan(v)
            fuel_ids[i, j] = 0
        else
            iv = round(Int, v)
            (isfinite(v) && abs(v - iv) <= 1.0e-9 && iv >= 0) ||
                throw(
                FuelModelError(
                    :fuel_ids, v,
                    "fuel layer entry at ($i, $j) must be a nonnegative integer or missing, got $v"
                )
            )
            fuel_ids[i, j] = iv
        end
    end

    elev = if haskey(rs, elevation_layer)
        E, _, _, _ = _raster_to_north_up_matrix(rs[elevation_layer], _fuel_err)
        size(E) == (ny, nx) ||
            throw(FuelModelError(:elevation, size(E), "elevation layer size $(size(E)) != ($ny, $nx)"))
        E
    else
        nothing
    end

    md = if haskey(rs, moisture_dead_layer)
        M_d, _, _, _ = _raster_to_north_up_matrix(rs[moisture_dead_layer], _fuel_err)
        size(M_d) == (ny, nx) ||
            throw(FuelModelError(:moisture_dead, size(M_d), "moisture_dead layer size $(size(M_d)) != ($ny, $nx)"))
        M_d
    else
        Float64(moisture_dead)
    end

    ml = if haskey(rs, moisture_live_layer)
        M_l, _, _, _ = _raster_to_north_up_matrix(rs[moisture_live_layer], _fuel_err)
        size(M_l) == (ny, nx) ||
            throw(FuelModelError(:moisture_live, size(M_l), "moisture_live layer size $(size(M_l)) != ($ny, $nx)"))
        M_l
    else
        Float64(moisture_live)
    end

    fb = if haskey(rs, fuel_break_layer)
        F_b, _, _, _ = _raster_to_north_up_matrix(rs[fuel_break_layer], _fuel_err)
        size(F_b) == (ny, nx) ||
            throw(FuelModelError(:fuel_break, size(F_b), "fuel_break layer size $(size(F_b)) != ($ny, $nx)"))
        BitMatrix([isnan(F_b[i, j]) || F_b[i, j] != 0.0 for i in 1:ny, j in 1:nx])
    else
        nothing
    end

    crs_val = crs !== nothing ? String(crs) : _crs_from_raster(rs[fuel_layer])
    return FireLandscape(
        fuel_ids; elevation = elev, moisture_dead = md, moisture_live = ml,
        fuel_break = fb, fuel_catalog = fuel_catalog, dx = dx, dy = dy,
        origin = origin, crs = crs_val
    )
end

end # module LandscapeDisturbanceRastersExt
