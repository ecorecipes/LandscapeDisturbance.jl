module LandscapeDisturbanceDecisionAnalysisExt

using DecisionAnalysis: DecisionAnalysis
using EcologicalInterfaces: NoIntervention, apply_action, outcome, simulate, with_parameters
using LandscapeDisturbance: DisturbanceManagementProblem, FireLandscape,
                            WatershedRunoffProblem
using Random: AbstractRNG, Xoshiro

function _normalise_actions(actions)
    if actions isa NamedTuple
        return Pair{Symbol,Any}[Symbol(k) => v for (k, v) in pairs(actions)]
    end
    out = Pair{Symbol,Any}[]
    for (idx, item) in enumerate(actions)
        if item isa Pair
            push!(out, Symbol(first(item)) => last(item))
        elseif item isa NoIntervention
            push!(out, :no_intervention => item)
        elseif hasproperty(item, :name)
            push!(out, Symbol(getproperty(item, :name)) => item)
        else
            push!(out, Symbol(:action_, idx) => item)
        end
    end
    return out
end

function _normalise_scenarios(scenarios, scenario_names)
    if scenarios isa NamedTuple &&
       !isempty(scenarios) &&
       all(v -> v isa AbstractVector, values(scenarios))
        ks = keys(scenarios)
        S = length(first(values(scenarios)))
        snames = scenario_names === nothing ?
                 Symbol[Symbol(:state_, s) for s in 1:S] :
                 Symbol[Symbol(x) for x in scenario_names]
        length(snames) == S ||
            throw(ArgumentError("scenario_names length $(length(snames)) != $S"))
        draws = [NamedTuple{ks}(Tuple(getproperty(scenarios, k)[s] for k in ks))
                 for s in 1:S]
        return Pair{Symbol,NamedTuple}[snames[s] => draws[s] for s in 1:S]
    end
    out = Pair{Symbol,NamedTuple}[]
    for (idx, item) in enumerate(scenarios)
        if item isa Pair
            push!(out, Symbol(first(item)) => last(item))
        elseif item isa NamedTuple
            nm = scenario_names === nothing ? Symbol(:state_, idx) :
                 Symbol(scenario_names[idx])
            push!(out, nm => item)
        else
            throw(ArgumentError("each scenario must be a NamedTuple or `name => NamedTuple` pair"))
        end
    end
    return out
end

function _default_disturbance_utility(target, cost_weight::Float64)
    if target isa FireLandscape
        return o -> -o.burned_fraction - cost_weight * o.management_cost
    elseif target isa WatershedRunoffProblem
        return o -> -o.mean_runoff_mm - cost_weight * o.management_cost
    else
        throw(ArgumentError("unsupported disturbance target $(typeof(target))"))
    end
end

function _disturbance_decision_problem(prob_or_model,
                                       actions,
                                       scenarios;
                                       weights::Union{Nothing,AbstractVector{<:Real}}=nothing,
                                       scenario_names::Union{Nothing,AbstractVector}=nothing,
                                       utility::Union{Symbol,Function}=:auto,
                                       cost_weight::Real=0.0,
                                       baseline::Union{Nothing,Symbol,AbstractString}=nothing,
                                       ignitions=nothing,
                                       wind_speed::Real=5.0,
                                       wind_dir::Real=0.0,
                                       max_time::Real=Inf,
                                       directions::Int=8,
                                       rng::AbstractRNG=Xoshiro(1))
    prob = if prob_or_model isa DisturbanceManagementProblem
        prob_or_model
    else
        DisturbanceManagementProblem(prob_or_model; ignitions, wind_speed, wind_dir,
                                     max_time, directions)
    end

    act_pairs = _normalise_actions(actions)
    isempty(act_pairs) && throw(ArgumentError("actions must be non-empty"))
    scen_pairs = _normalise_scenarios(scenarios, scenario_names)
    isempty(scen_pairs) && throw(ArgumentError("scenarios must be non-empty"))

    act_names = Symbol[first(p) for p in act_pairs]
    allunique(act_names) ||
        throw(ArgumentError("action names must be distinct: $act_names"))
    st_names = Symbol[first(p) for p in scen_pairs]
    allunique(st_names) ||
        throw(ArgumentError("scenario names must be distinct: $st_names"))

    cw = Float64(cost_weight)
    (isfinite(cw) && cw >= 0.0) ||
        throw(ArgumentError("cost_weight must be finite and nonnegative, got $cost_weight"))

    u_fn = if utility === :auto
        _default_disturbance_utility(prob.target, cw)
    elseif utility isa Function
        utility
    elseif utility isa Symbol
        o -> -Float64(getproperty(o, utility)) - cw * o.management_cost
    else
        throw(ArgumentError("utility must be :auto, an outcome field Symbol, or a callable f(outcome) -> Real"))
    end

    A = length(act_pairs)
    S = length(scen_pairs)
    Q = Matrix{Float64}(undef, A, S)

    for s in 1:S
        p_s = with_parameters(prob, last(scen_pairs[s]))
        for a in 1:A
            p_sa = apply_action(p_s, last(act_pairs[a]))
            sol = simulate(p_sa; rng)
            out = outcome(p_sa, sol)
            Q[a, s] = Float64(u_fn(out))
        end
    end

    w_vec = if weights === nothing
        fill(1.0 / S, S)
    else
        length(weights) == S ||
            throw(ArgumentError("weights length $(length(weights)) != $S scenarios"))
        wv = Float64[Float64(x) for x in weights]
        (all(x -> isfinite(x) && x >= 0.0, wv) && sum(wv) > 0.0) ||
            throw(ArgumentError("weights must be finite, nonnegative, and sum > 0"))
        wv ./ sum(wv)
    end

    pt = DecisionAnalysis.PayoffTable(act_names, st_names, Q)
    bel = DecisionAnalysis.FiniteBelief(st_names, w_vec)
    base_sym = baseline === nothing ? nothing : Symbol(baseline)
    return DecisionAnalysis.DecisionProblem(pt, bel; baseline=base_sym)
end

end # module LandscapeDisturbanceDecisionAnalysisExt
