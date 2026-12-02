# Internal type-stable binary min-heap and spatial raster utilities.
# Zero external dependencies and zero Core.Box closures.

struct _MinHeap{K, V}
    keys::Vector{K}
    vals::Vector{V}
end

_MinHeap{K, V}() where {K, V} = _MinHeap{K, V}(K[], V[])

@inline Base.isempty(h::_MinHeap) = isempty(h.keys)
@inline Base.length(h::_MinHeap) = length(h.keys)

function _heap_push!(h::_MinHeap{K, V}, k::K, v::V) where {K, V}
    ks = h.keys
    vs = h.vals
    push!(ks, k)
    push!(vs, v)
    i = length(ks)
    @inbounds while i > 1
        p = i >>> 1
        if ks[i] < ks[p]
            ks[i], ks[p] = ks[p], ks[i]
            vs[i], vs[p] = vs[p], vs[i]
            i = p
        else
            break
        end
    end
    return h
end

function _heap_pop!(h::_MinHeap{K, V}) where {K, V}
    ks = h.keys
    vs = h.vals
    k_min = @inbounds ks[1]
    v_min = @inbounds vs[1]
    k_last = pop!(ks)
    v_last = pop!(vs)
    n = length(ks)
    if n > 0
        @inbounds ks[1] = k_last
        @inbounds vs[1] = v_last
        i = 1
        @inbounds while true
            l = i << 1
            l > n && break
            r = l + 1
            best = (r <= n && ks[r] < ks[l]) ? r : l
            if ks[best] < ks[i]
                ks[i], ks[best] = ks[best], ks[i]
                vs[i], vs[best] = vs[best], vs[i]
                i = best
            else
                break
            end
        end
    end
    return k_min, v_min
end

# Compute external perimeter (in metres) of a boolean cell mask on a (ny, nx) grid
# with cell dimensions (dx, dy).
function _mask_perimeter(mask::AbstractMatrix{Bool}, dx::Float64, dy::Float64)
    ny, nx = size(mask)
    perim = 0.0
    @inbounds for c in 1:nx, r in 1:ny
        mask[r, c] || continue
        (r == 1 || !mask[r - 1, c]) && (perim += dx)
        (r == ny || !mask[r + 1, c]) && (perim += dx)
        (c == 1 || !mask[r, c - 1]) && (perim += dy)
        (c == nx || !mask[r, c + 1]) && (perim += dy)
    end
    return perim
end

# Resolve a cell mask specified as either a BitMatrix/AbstractMatrix{Bool} or a vector of
# `(row, col)` tuples / `CartesianIndex{2}` / column-major linear indices.
function _resolve_cell_mask(mask_or_cells, ny::Int, nx::Int, err_type)
    if mask_or_cells isa AbstractMatrix{Bool}
        size(mask_or_cells) == (ny, nx) ||
            throw(err_type("cell mask size $(size(mask_or_cells)) does not match grid ($ny, $nx)"))
        return BitMatrix(mask_or_cells)
    end
    bm = falses(ny, nx)
    N = ny * nx
    for item in mask_or_cells
        if item isa Integer
            idx = Int(item)
            (1 <= idx <= N) || throw(err_type("linear cell index $idx out of bounds 1:$N"))
            ci = CartesianIndices((ny, nx))[idx]
            bm[ci[1], ci[2]] = true
        elseif item isa CartesianIndex{2}
            r, c = item[1], item[2]
            (1 <= r <= ny && 1 <= c <= nx) ||
                throw(err_type("cell ($r, $c) out of bounds for ($ny, $nx) grid"))
            bm[r, c] = true
        elseif item isa Tuple{Integer, Integer}
            r, c = Int(item[1]), Int(item[2])
            (1 <= r <= ny && 1 <= c <= nx) ||
                throw(err_type("cell ($r, $c) out of bounds for ($ny, $nx) grid"))
            bm[r, c] = true
        else
            throw(ArgumentError("unsupported cell specification $(typeof(item)); expected Bool matrix, (row, col) tuple, CartesianIndex{2}, or linear index"))
        end
    end
    return bm
end

function _resolve_cell_coord(item, ny::Int, nx::Int, field::Symbol)
    N = ny * nx
    if item isa Integer
        idx = Int(item)
        (1 <= idx <= N) ||
            throw(FuelModelError(field, idx, "linear cell index $idx out of bounds 1:$N"))
        ci = CartesianIndices((ny, nx))[idx]
        return (Int(ci[1]), Int(ci[2]))
    elseif item isa CartesianIndex{2}
        r, c = Int(item[1]), Int(item[2])
        (1 <= r <= ny && 1 <= c <= nx) ||
            throw(
            FuelModelError(
                field, (r, c),
                "cell ($r, $c) out of bounds for ($ny, $nx) grid"
            )
        )
        return (r, c)
    elseif item isa Tuple{Integer, Integer}
        r, c = Int(item[1]), Int(item[2])
        (1 <= r <= ny && 1 <= c <= nx) ||
            throw(
            FuelModelError(
                field, (r, c),
                "cell ($r, $c) out of bounds for ($ny, $nx) grid"
            )
        )
        return (r, c)
    else
        throw(ArgumentError("cell must be a (row, col) tuple, CartesianIndex{2}, or linear index, got $(typeof(item))"))
    end
end
