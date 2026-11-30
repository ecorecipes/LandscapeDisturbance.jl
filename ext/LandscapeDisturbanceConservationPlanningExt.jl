module LandscapeDisturbanceConservationPlanningExt

using ConservationPlanning: ConservationPlanning, ConservationProblem
using LandscapeDisturbance: CLUESResult, FireArrivalResult

function _extract_survival_vector(scen, N::Int, habitat_classes, mode::Symbol)
    if scen isa FireArrivalResult
        length(scen.burn_severity) == N ||
            throw(ArgumentError("FireArrivalResult cell count $(length(scen.burn_severity)) != $N planning units"))
        return Float64[clamp(1.0 - scen.burn_severity[i], 0.0, 1.0) for i in 1:N]
    elseif scen isa CLUESResult
        length(scen.allocated_map) == N ||
            throw(ArgumentError("CLUESResult cell count $(length(scen.allocated_map)) != $N planning units"))
        hab_set = habitat_classes === nothing ? Set{Int}([first(scen.classes)]) :
                  Set{Int}(Int.(collect(habitat_classes)))
        return Float64[scen.allocated_map[i] in hab_set ? 1.0 : 0.0 for i in 1:N]
    elseif scen isa AbstractArray{<:Real}
        length(scen) == N ||
            throw(ArgumentError("scenario array length $(length(scen)) != $N planning units"))
        out = Vector{Float64}(undef, N)
        @inbounds for i in 1:N
            v = Float64(scen[i])
            (isfinite(v) && 0.0 <= v <= 1.0) ||
                throw(ArgumentError("scenario value[$i] = $v must lie in [0, 1]"))
            out[i] = mode === :survival ? v : (1.0 - v)
        end
        return out
    else
        throw(ArgumentError("unsupported disturbance scenario type $(typeof(scen)); expected FireArrivalResult, CLUESResult, or [0, 1] array"))
    end
end

function _build_risk_matrices(R_base::Matrix{Float64},
                              disturbance_scenarios::AbstractVector,
                              sensitivity,
                              habitat_classes,
                              mode::Symbol)
    isempty(disturbance_scenarios) &&
        throw(ArgumentError("disturbance_scenarios must be non-empty"))
    mode in (:severity, :survival) ||
        throw(ArgumentError("mode must be :severity or :survival, got :$mode"))
    N, M = size(R_base)
    sens = if sensitivity isa Real
        s = Float64(sensitivity)
        (isfinite(s) && 0.0 <= s <= 1.0) ||
            throw(ArgumentError("sensitivity must lie in [0, 1], got $sensitivity"))
        fill(s, M)
    else
        length(sensitivity) == M ||
            throw(ArgumentError("sensitivity length $(length(sensitivity)) != $M features"))
        out = Vector{Float64}(undef, M)
        for j in 1:M
            s = Float64(sensitivity[j])
            (isfinite(s) && 0.0 <= s <= 1.0) ||
                throw(ArgumentError("sensitivity[$j] must lie in [0, 1], got $(sensitivity[j])"))
            out[j] = s
        end
        out
    end

    S = length(disturbance_scenarios)
    mats = Vector{Matrix{Float64}}(undef, S)
    for k in 1:S
        surv = _extract_survival_vector(disturbance_scenarios[k], N, habitat_classes, mode)
        Rk = Matrix{Float64}(undef, N, M)
        @inbounds for j in 1:M
            sj = sens[j]
            for i in 1:N
                loss = 1.0 - surv[i]
                Rk[i, j] = R_base[i, j] * max(0.0, 1.0 - sj * loss)
            end
        end
        mats[k] = Rk
    end
    return mats
end

function _disturbance_risk_scenarios(base_rep::AbstractMatrix{<:Real},
                                     disturbance_scenarios::AbstractVector;
                                     sensitivity::Union{Real,AbstractVector{<:Real}}=1.0,
                                     habitat_classes=nothing,
                                     mode::Symbol=:severity,
                                     scenario_names::Union{Nothing,AbstractVector}=nothing,
                                     scenario_weights::Union{Nothing,
                                                             AbstractVector{<:Real}}=nothing)
    R_base = Matrix{Float64}(base_rep)
    mats = _build_risk_matrices(R_base, disturbance_scenarios, sensitivity, habitat_classes,
                                mode)
    S = length(mats)
    snames = scenario_names === nothing ?
             Symbol[Symbol(:disturbance_, k) for k in 1:S] :
             Symbol[Symbol(x) for x in scenario_names]
    length(snames) == S ||
        throw(ArgumentError("scenario_names length $(length(snames)) != $S"))
    sweights = if scenario_weights === nothing
        fill(1.0 / S, S)
    else
        length(scenario_weights) == S ||
            throw(ArgumentError("scenario_weights length $(length(scenario_weights)) != $S"))
        w = Float64[Float64(x) for x in scenario_weights]
        (all(x -> isfinite(x) && x >= 0.0, w) && sum(w) > 0.0) ||
            throw(ArgumentError("scenario_weights must be finite, >= 0, and sum > 0"))
        w ./ sum(w)
    end
    return (; scenarios=mats, scenario_names=snames, scenario_weights=sweights)
end

function _disturbance_risk_scenarios(prob::ConservationProblem,
                                     disturbance_scenarios::AbstractVector;
                                     sensitivity::Union{Real,AbstractVector{<:Real}}=1.0,
                                     habitat_classes=nothing,
                                     mode::Symbol=:severity,
                                     scenario_names::Union{Nothing,AbstractVector}=nothing,
                                     scenario_weights::Union{Nothing,
                                                             AbstractVector{<:Real}}=nothing)
    R_base = Matrix{Float64}(prob.representation)
    mats = _build_risk_matrices(R_base, disturbance_scenarios, sensitivity, habitat_classes,
                                mode)
    return ConservationPlanning.with_scenarios(prob, mats; scenario_names=scenario_names,
                                               scenario_weights=scenario_weights)
end

end # module LandscapeDisturbanceConservationPlanningExt
