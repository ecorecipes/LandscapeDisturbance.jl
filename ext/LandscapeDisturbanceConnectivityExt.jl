module LandscapeDisturbanceConnectivityExt

using EcologicalInterfaces: EcologicalInterfaces
using LandscapeConnectivity: LandscapeConnectivity, ResistanceSurface, RiverNetwork
using LandscapeDisturbance: FireArrivalResult, HydrologyError, StreamNetwork

function _hydrology_to_river_network(stream_net::StreamNetwork;
                                     outlet::Union{Nothing,Integer}=nothing,
                                     passability_up::Union{Nothing,AbstractVector{<:Real}}=nothing,
                                     passability_down::Union{Nothing,
                                                             AbstractVector{<:Real}}=nothing,
                                     barrier_costs::Union{Nothing,AbstractVector{<:Real}}=nothing)
    R = length(stream_net.reach_lengths)
    R >= 1 || throw(HydrologyError("StreamNetwork contains no reaches"))
    isempty(stream_net.reach_outlets) &&
        throw(HydrologyError("StreamNetwork has no outlet reach"))

    # Build reverse adjacency (downstream reach -> upstream reaches) to extract the
    # single connected basin draining to the chosen outlet reach.
    rev_adj = [Int[] for _ in 1:R]
    for (u, v) in stream_net.reach_edges
        push!(rev_adj[v], u)
    end

    function _basin_reaches(out_r::Int)
        visited = falses(R)
        q = Int[out_r]
        visited[out_r] = true
        head = 1
        while head <= length(q)
            v = q[head]
            head += 1
            for u in rev_adj[v]
                if !visited[u]
                    visited[u] = true
                    push!(q, u)
                end
            end
        end
        sort!(q)
        return q
    end

    chosen_outlet = if outlet === nothing
        if length(stream_net.reach_outlets) == 1
            stream_net.reach_outlets[1]
        else
            # Pick the main basin with largest total stream length
            best_o = stream_net.reach_outlets[1]
            best_len = -1.0
            for o in stream_net.reach_outlets
                rs = _basin_reaches(o)
                tot_l = sum(stream_net.reach_lengths[r] for r in rs)
                if tot_l > best_len
                    best_len = tot_l
                    best_o = o
                end
            end
            best_o
        end
    else
        oi = Int(outlet)
        oi in stream_net.reach_outlets ||
            throw(HydrologyError("outlet reach $oi is not among stream_net.reach_outlets=$(stream_net.reach_outlets)"))
        oi
    end

    kept = _basin_reaches(chosen_outlet)
    old_to_new = Dict{Int,Int}(r => i for (i, r) in enumerate(kept))
    N_sub = length(kept)
    lens = Float64[stream_net.reach_lengths[r] for r in kept]
    rnames = Symbol[Symbol(:reach_, r, :_ord, stream_net.reach_orders[r]) for r in kept]
    sub_edges = Tuple{Int,Int}[]
    for (u, v) in stream_net.reach_edges
        if haskey(old_to_new, u) && haskey(old_to_new, v)
            push!(sub_edges, (old_to_new[u], old_to_new[v]))
        end
    end

    return RiverNetwork(lens, sub_edges; reach_names=rnames,
                        outlet=old_to_new[chosen_outlet],
                        passability_up=passability_up,
                        passability_down=passability_down,
                        barrier_costs=barrier_costs)
end

function _post_fire_resistance(base_surf::ResistanceSurface,
                               burn::Union{FireArrivalResult,AbstractMatrix{<:Real}};
                               penalty_factor::Real=5.0,
                               mode::Symbol=:multiplicative,
                               align::Symbol=:auto,
                               burn_orientation::Union{Nothing,Symbol}=nothing)
    sev = burn isa FireArrivalResult ? burn.burn_severity : burn
    size(sev) == size(base_surf.resistance) ||
        throw(ArgumentError("burn_severity size $(size(sev)) != ResistanceSurface size $(size(base_surf.resistance))"))
    pf = Float64(penalty_factor)
    (isfinite(pf) && pf >= 0.0) ||
        throw(ArgumentError("penalty_factor must be finite and >= 0, got $penalty_factor"))
    mode in (:multiplicative, :additive, :exponential) ||
        throw(ArgumentError("mode must be :multiplicative, :additive, or :exponential, got :$mode"))
    align in (:auto, :error, :none) ||
        throw(ArgumentError("align must be :auto, :error, or :none, got :$align"))
    burn_orientation in (nothing, :south_up, :north_up) ||
        throw(ArgumentError("burn_orientation must be nothing, :south_up, or :north_up, got $(repr(burn_orientation))"))

    surf_ori = EcologicalInterfaces.spatial_orientation(base_surf)
    burn_ori = burn isa FireArrivalResult ? EcologicalInterfaces.spatial_orientation(burn) :
               burn_orientation
    if surf_ori !== nothing && burn_ori !== nothing && surf_ori !== burn_ori
        if align === :auto
            sev = reverse(sev; dims=1)
        elseif align === :error
            throw(ArgumentError("spatial orientation mismatch: ResistanceSurface is :$surf_ori " *
                                "while burn severity is :$burn_ori (pass align=:auto to align " *
                                "or align=:none to combine by raw indices)"))
        end
    end

    ny, nx = size(base_surf.resistance)
    R_new = Matrix{Float64}(undef, ny, nx)
    @inbounds for i in eachindex(R_new)
        r0 = base_surf.resistance[i]
        s = Float64(sev[i])
        (isfinite(s) && s >= 0.0) ||
            throw(ArgumentError("burn_severity[$i] must be finite and >= 0, got $s"))
        if isinf(r0)
            R_new[i] = Inf
        elseif mode === :multiplicative
            R_new[i] = r0 * (1.0 + pf * s)
        elseif mode === :additive
            R_new[i] = r0 + pf * s
        else
            R_new[i] = r0 * exp(pf * s)
        end
    end

    return ResistanceSurface(R_new; dx=base_surf.dx, dy=base_surf.dy,
                             origin=base_surf.origin, crs=base_surf.crs,
                             orientation=surf_ori)
end

end # module LandscapeDisturbanceConnectivityExt
