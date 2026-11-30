module LandscapeDisturbanceResilienceCoreExt

using LandscapeDisturbance: CLUESResult, ElevationGrid, FireArrivalResult, MarkovLUCCModel,
                            RecoveryMetricsResult, StreamNetwork, WeibullFireRegime,
                            fill_depressions, flow_accumulation, flow_direction_d8
using ResilienceCore: ResilienceCore, CoarseningBound, DerivationEvent, ModelLedger

# ==============================================================================
# 1. Derivation Events & ModelLedger Provenance Bridges
# ==============================================================================

function ResilienceCore.derivation_events(fire::FireArrivalResult;
                                          name::Symbol=:wildfire_arrival,
                                          note::AbstractString="")
    ny, nx = size(fire.arrival_time)
    n_burn = count(fire.burned)
    witness = Dict{Symbol,Any}(:size => (ny, nx),
                               :n_ignitions => length(fire.ignitions),
                               :n_burned_cells => n_burn,
                               :burned_area_m2 => fire.burned_area,
                               :perimeter_m => fire.perimeter,
                               :mean_intensity_kwm => fire.mean_intensity,
                               :max_intensity_kwm => fire.max_intensity)
    summary = isempty(note) ?
              "anisotropic MTT wildfire ($ny x $nx, $n_burn burned cells, " *
              "area=$(round(fire.burned_area / 1e4; digits=2)) ha, " *
              "max I_B=$(round(fire.max_intensity; digits=1)) kW/m)" : String(note)
    ev = DerivationEvent(:derive, name; inputs=Symbol[], witness=witness,
                         verification=:checked_runtime, error_bound=0.0, note=summary)
    return DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(fire::FireArrivalResult;
                                          name::Symbol=:wildfire_arrival,
                                          note::AbstractString="")
    evs = ResilienceCore.derivation_events(fire; name, note)
    meta = Dict{Symbol,Any}(:source => :fire_arrival_result,
                            :size => size(fire.arrival_time))
    return ModelLedger(name, evs, meta)
end

function ResilienceCore.derivation_events(sn::StreamNetwork;
                                          name::Symbol=:stream_network,
                                          note::AbstractString="")
    max_ord = isempty(sn.reach_orders) ? 0 : maximum(sn.reach_orders)
    witness = Dict{Symbol,Any}(:size => size(sn.stream_mask),
                               :n_stream_cells => count(sn.stream_mask),
                               :n_reaches => length(sn.reach_lengths),
                               :n_outlets => length(sn.reach_outlets),
                               :max_strahler => max_ord,
                               :total_length_m => sum(sn.reach_lengths),
                               :threshold => sn.threshold)
    summary = isempty(note) ?
              "delineated D8 stream network ($(length(sn.reach_lengths)) reaches, " *
              "max Strahler=$max_ord, length=$(round(sum(sn.reach_lengths); digits=1)) m)" :
              String(note)
    ev = DerivationEvent(:derive, name; inputs=Symbol[], witness=witness,
                         verification=:checked_runtime, error_bound=0.0, note=summary)
    return DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(sn::StreamNetwork;
                                          name::Symbol=:stream_network,
                                          note::AbstractString="")
    evs = ResilienceCore.derivation_events(sn; name, note)
    meta = Dict{Symbol,Any}(:source => :stream_network,
                            :n_reaches => length(sn.reach_lengths))
    return ModelLedger(name, evs, meta)
end

function ResilienceCore.derivation_events(m::MarkovLUCCModel;
                                          name::Symbol=:markov_lucc,
                                          note::AbstractString="")
    witness = Dict{Symbol,Any}(:classes => copy(m.classes),
                               :class_names => copy(m.class_names),
                               :n_cells => sum(m.count_matrix),
                               :initial_proportions => copy(m.initial_proportions),
                               :final_proportions => copy(m.final_proportions))
    summary = isempty(note) ?
              "empirical Markov LUCC model ($(length(m.classes)) classes, " *
              "$(sum(m.count_matrix)) transitions)" : String(note)
    ev = DerivationEvent(:derive, name; inputs=Symbol[], witness=witness,
                         verification=:checked_runtime, error_bound=0.0, note=summary)
    return DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(m::MarkovLUCCModel;
                                          name::Symbol=:markov_lucc,
                                          note::AbstractString="")
    evs = ResilienceCore.derivation_events(m; name, note)
    meta = Dict{Symbol,Any}(:source => :markov_lucc_model,
                            :n_classes => length(m.classes))
    return ModelLedger(name, evs, meta)
end

function ResilienceCore.derivation_events(cl::CLUESResult;
                                          name::Symbol=:clues_lucc,
                                          note::AbstractString="")
    max_rel = maximum(abs, cl.relative_errors; init=0.0)
    witness = Dict{Symbol,Any}(:classes => copy(cl.classes),
                               :iterations => cl.iterations,
                               :converged => cl.converged,
                               :max_rel_error => max_rel,
                               :change_fraction => cl.change_fraction)
    tier = cl.converged ? :checked_runtime : :heuristic
    summary = isempty(note) ?
              "CLUE-S allocation ($(length(cl.classes)) classes, $(cl.iterations) iters, " *
              "max rel err=$(round(100 * max_rel; digits=3))%)" : String(note)
    ev = DerivationEvent(:derive, name; inputs=Symbol[], witness=witness,
                         verification=tier, error_bound=max_rel, note=summary)
    return DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(cl::CLUESResult;
                                          name::Symbol=:clues_lucc,
                                          note::AbstractString="")
    evs = ResilienceCore.derivation_events(cl; name, note)
    meta = Dict{Symbol,Any}(:source => :clues_result, :converged => cl.converged)
    return ModelLedger(name, evs, meta)
end

function ResilienceCore.derivation_events(w::WeibullFireRegime;
                                          name::Symbol=:weibull_fire_regime,
                                          note::AbstractString="")
    witness = Dict{Symbol,Any}(:shape => w.shape, :scale => w.scale,
                               :mean_interval => w.mean_interval,
                               :median_interval => w.median_interval,
                               :loglik => w.loglik,
                               :n_obs => w.n_obs, :n_censored => w.n_censored)
    summary = isempty(note) ?
              "Weibull fire regime MLE (c=$(round(w.shape; digits=3)), " *
              "b=$(round(w.scale; digits=2)), mean FRI=$(round(w.mean_interval; digits=2)))" :
              String(note)
    ev = DerivationEvent(:derive, name; inputs=Symbol[], witness=witness,
                         verification=:checked_runtime, error_bound=nothing, note=summary)
    return DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(w::WeibullFireRegime;
                                          name::Symbol=:weibull_fire_regime,
                                          note::AbstractString="")
    evs = ResilienceCore.derivation_events(w; name, note)
    meta = Dict{Symbol,Any}(:source => :weibull_fire_regime, :n_obs => w.n_obs)
    return ModelLedger(name, evs, meta)
end

function ResilienceCore.derivation_events(rec::RecoveryMetricsResult;
                                          name::Symbol=:disturbance_recovery,
                                          note::AbstractString="")
    witness = Dict{Symbol,Any}(:baseline => rec.baseline,
                               :resistance_drop => rec.resistance_drop,
                               :recovery_time => rec.recovery_time,
                               :latitude => rec.latitude,
                               :recovery_debt => rec.recovery_debt,
                               :recovered => rec.recovered)
    summary = isempty(note) ?
              "disturbance recovery metrics (drop=$(round(rec.resistance_drop; digits=3)), " *
              "t_rec=$(round(rec.recovery_time; digits=2)), debt=$(round(rec.recovery_debt; digits=3)))" :
              String(note)
    ev = DerivationEvent(:derive, name; inputs=Symbol[], witness=witness,
                         verification=:checked_runtime, error_bound=0.0, note=summary)
    return DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(rec::RecoveryMetricsResult;
                                          name::Symbol=:disturbance_recovery,
                                          note::AbstractString="")
    evs = ResilienceCore.derivation_events(rec; name, note)
    meta = Dict{Symbol,Any}(:source => :recovery_metrics, :recovered => rec.recovered)
    return ModelLedger(name, evs, meta)
end

# ==============================================================================
# 2. CoarseningBound Certificates: Wildfire Arrival & DEM Flow-Accumulation
# ==============================================================================

function ResilienceCore.coarsening_bound(fine::FireArrivalResult,
                                         coarse::FireArrivalResult;
                                         fine_model::Symbol=:fine_fire,
                                         coarse_model::Symbol=:coarse_fire,
                                         metric::Symbol=:l1,
                                         mode::Symbol=:arrival_time,
                                         note::AbstractString="")
    mode in (:arrival_time, :burned_fraction) ||
        throw(ArgumentError("mode must be :arrival_time or :burned_fraction, got :$mode"))
    ny_f, nx_f = size(fine.arrival_time)
    ny_c, nx_c = size(coarse.arrival_time)

    # Aggregate fine arrival times onto coarse cells by spatial centre containment
    sum_t = zeros(Float64, ny_c, nx_c)
    cnt_t = zeros(Int, ny_c, nx_c)
    for cf in 1:nx_f, rf in 1:ny_f
        isfinite(fine.arrival_time[rf, cf]) || continue
        y_pos = (rf - 0.5) * fine.dy
        x_pos = (cf - 0.5) * fine.dx
        rc = clamp(floor(Int, y_pos / coarse.dy) + 1, 1, ny_c)
        cc = clamp(floor(Int, x_pos / coarse.dx) + 1, 1, nx_c)
        sum_t[rc, cc] += fine.arrival_time[rf, cf]
        cnt_t[rc, cc] += 1
    end

    diffs = Float64[]
    for cc in 1:nx_c, rc in 1:ny_c
        tc = coarse.arrival_time[rc, cc]
        if cnt_t[rc, cc] > 0 && isfinite(tc)
            tf_mean = sum_t[rc, cc] / cnt_t[rc, cc]
            push!(diffs, abs(tf_mean - tc))
        end
    end

    fine_tot = ny_f * nx_f * fine.dx * fine.dy
    coarse_tot = ny_c * nx_c * coarse.dx * coarse.dy
    bf_fine = fine.burned_area / fine_tot
    bf_coarse = coarse.burned_area / coarse_tot
    bf_diff = abs(bf_fine - bf_coarse)

    max_dt = isempty(diffs) ? 0.0 : maximum(diffs)
    mean_dt = isempty(diffs) ? 0.0 : (sum(diffs) / length(diffs))
    eb = mode === :arrival_time ? (isempty(diffs) ? bf_diff : mean_dt) : bf_diff

    witness = Dict{Symbol,Any}(:fine_size => (ny_f, nx_f),
                               :coarse_size => (ny_c, nx_c),
                               :fine_resolution => (fine.dx, fine.dy),
                               :coarse_resolution => (coarse.dx, coarse.dy),
                               :n_compared_cells => length(diffs),
                               :mean_arrival_error_min => mean_dt,
                               :max_arrival_error_min => max_dt,
                               :burned_fraction_fine => bf_fine,
                               :burned_fraction_coarse => bf_coarse,
                               :burned_fraction_error => bf_diff)
    summary = isempty(note) ?
              "wildfire grid coarsening ($(ny_f)x$(nx_f) -> $(ny_c)x$(nx_c), " *
              "mean |Δt|=$(round(mean_dt; digits=3)) min, " *
              "|Δburned_frac|=$(round(100 * bf_diff; digits=2))%)" : String(note)
    return CoarseningBound(fine_model, coarse_model, eb, metric, :aggregation, witness,
                           summary)
end

function ResilienceCore.coarsening_bound(fine_dem::ElevationGrid,
                                         coarse_dem::ElevationGrid;
                                         fine_model::Symbol=:fine_dem,
                                         coarse_model::Symbol=:coarse_dem,
                                         metric::Symbol=:l1,
                                         note::AbstractString="")
    ny_f, nx_f = size(fine_dem.elevation)
    ny_c, nx_c = size(coarse_dem.elevation)

    acc_f = flow_accumulation(flow_direction_d8(fill_depressions(fine_dem)); area=true)
    acc_c = flow_accumulation(flow_direction_d8(fill_depressions(coarse_dem)); area=true)
    tot_f = ny_f * nx_f * fine_dem.dx * fine_dem.dy
    tot_c = ny_c * nx_c * coarse_dem.dx * coarse_dem.dy
    norm_f = acc_f ./ tot_f
    norm_c = acc_c ./ tot_c

    # Project fine normalized flow accumulation onto coarse grid (block max preserves the
    # dominant channel passing through each coarse cell)
    proj_f = fill(-Inf, ny_c, nx_c)
    elev_sum = zeros(Float64, ny_c, nx_c)
    elev_cnt = zeros(Int, ny_c, nx_c)
    for cf in 1:nx_f, rf in 1:ny_f
        y_pos = fine_dem.origin[2] + (rf - 0.5) * fine_dem.dy
        x_pos = fine_dem.origin[1] + (cf - 0.5) * fine_dem.dx
        rc = clamp(floor(Int, (y_pos - coarse_dem.origin[2]) / coarse_dem.dy) + 1, 1, ny_c)
        cc = clamp(floor(Int, (x_pos - coarse_dem.origin[1]) / coarse_dem.dx) + 1, 1, nx_c)
        norm_f[rf, cf] > proj_f[rc, cc] && (proj_f[rc, cc] = norm_f[rf, cf])
        elev_sum[rc, cc] += fine_dem.elevation[rf, cf]
        elev_cnt[rc, cc] += 1
    end

    acc_diffs = Float64[]
    elev_diffs = Float64[]
    for cc in 1:nx_c, rc in 1:ny_c
        if elev_cnt[rc, cc] > 0 && isfinite(proj_f[rc, cc])
            push!(acc_diffs, abs(proj_f[rc, cc] - norm_c[rc, cc]))
            push!(elev_diffs,
                  abs(elev_sum[rc, cc] / elev_cnt[rc, cc] - coarse_dem.elevation[rc, cc]))
        end
    end
    mean_acc_err = isempty(acc_diffs) ? 0.0 : (sum(acc_diffs) / length(acc_diffs))
    max_acc_err = isempty(acc_diffs) ? 0.0 : maximum(acc_diffs)
    max_elev_err = isempty(elev_diffs) ? 0.0 : maximum(elev_diffs)

    witness = Dict{Symbol,Any}(:fine_size => (ny_f, nx_f),
                               :coarse_size => (ny_c, nx_c),
                               :fine_resolution => (fine_dem.dx, fine_dem.dy),
                               :coarse_resolution => (coarse_dem.dx, coarse_dem.dy),
                               :mean_norm_acc_error => mean_acc_err,
                               :max_norm_acc_error => max_acc_err,
                               :max_mean_elevation_error_m => max_elev_err)
    summary = isempty(note) ?
              "DEM flow-accumulation coarsening ($(ny_f)x$(nx_f) -> $(ny_c)x$(nx_c), " *
              "mean |Δnorm_acc|=$(round(mean_acc_err; sigdigits=4)), " *
              "max |Δnorm_acc|=$(round(max_acc_err; sigdigits=4)))" : String(note)
    return CoarseningBound(fine_model, coarse_model, mean_acc_err, metric, :aggregation,
                           witness, summary)
end

function _disturbance_coarsening_bound(fine, coarse; kwargs...)
    return ResilienceCore.coarsening_bound(fine, coarse; kwargs...)
end

end # module LandscapeDisturbanceResilienceCoreExt
