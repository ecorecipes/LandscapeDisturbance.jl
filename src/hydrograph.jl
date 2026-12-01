# Storm hydrograph routing and beaver / leaky-dam cascade retention:
# - Nash (1957) linear reservoir cascade Gamma instantaneous unit hydrograph (IUH)
# - Exact SCS-CN incremental rainfall-excess convolution with volume conservation
# - Piecewise-exact leaky-dam / beaver-dam cascade reservoir routing with finite
#   freeboard storage, orifice seepage, crest spillway overtopping (Puttock et al. 2021),
#   and residence-time / detention-weighted sediment, phosphorus, and nitrogen retention
#   (Puttock et al. 2017, 2018).

# ==============================================================================
# 1. Nash (1957) Linear-Reservoir Cascade Unit Hydrograph
# ==============================================================================

"""
    NashUnitHydrograph(n, k_hr, dt_hr)
    NashUnitHydrograph(n, k_hr; dt_hr=1.0)
    NashUnitHydrograph(; n=3.0, k_hr=2.0, dt_hr=1.0)

Immutable **Nash (1957)** linear-reservoir cascade unit hydrograph specification with
analytic Gamma instantaneous unit hydrograph (IUH):

```math
u(t) = \\frac{1}{k \\, \\Gamma(n)} \\left(\\frac{t}{k}\\right)^{n - 1} e^{-t / k},
\\qquad t > 0,
```

having mean catchment lag ``n k`` and variance ``n k^2``.

Fields:
- `n::Float64`: shape parameter / equivalent number of linear reservoirs (`> 0`).
- `k_hr::Float64`: reservoir storage constant (`hr`, `> 0`).
- `dt_hr::Float64`: discrete storm routing time step (`hr`, `> 0`).

Instances are callable as `uh(t)` to evaluate the analytic IUH density ``u(t)`` (`hr⁻¹`) at
elapsed time `t` (`hr`); use [`unit_hydrograph_ordinates`](@ref) for volume-normalized
discrete pulse ordinates.
"""
struct NashUnitHydrograph
    n::Float64
    k_hr::Float64
    dt_hr::Float64

    function NashUnitHydrograph(n::Real, k_hr::Real, dt_hr::Real)
        nf = Float64(n)
        kf = Float64(k_hr)
        dtf = Float64(dt_hr)
        (isfinite(nf) && nf > 0.0) ||
            throw(HydrologyError("Nash shape parameter n must be finite and > 0, got $n"))
        (isfinite(kf) && kf > 0.0) ||
            throw(HydrologyError("Nash storage constant k_hr must be finite and > 0, got $k_hr"))
        (isfinite(dtf) && dtf > 0.0) ||
            throw(HydrologyError("time step dt_hr must be finite and > 0, got $dt_hr"))
        return new(nf, kf, dtf)
    end
end

function NashUnitHydrograph(n::Real, k_hr::Real; dt_hr::Real=1.0)
    return NashUnitHydrograph(n, k_hr, dt_hr)
end

function NashUnitHydrograph(; n::Real=3.0, k_hr::Real=2.0, dt_hr::Real=1.0)
    return NashUnitHydrograph(n, k_hr, dt_hr)
end

function (uh::NashUnitHydrograph)(t::Real)
    tf = Float64(t)
    isfinite(tf) || throw(HydrologyError("time t must be finite, got $t"))
    tf < 0.0 && return 0.0
    if tf == 0.0
        uh.n > 1.0 && return 0.0
        uh.n == 1.0 && return 1.0 / uh.k_hr
        return Inf
    end
    z = tf / uh.k_hr
    log_u = -log(uh.k_hr) - SpecialFunctions.loggamma(uh.n) + (uh.n - 1.0) * log(z) - z
    return exp(log_u)
end

"""
    unit_hydrograph_ordinates(uh::NashUnitHydrograph, n_steps::Int) -> Vector{Float64}

Compute `n_steps >= 1` discrete ``\\Delta t``-hour pulse unit hydrograph ordinates
``u_1, \\dots, u_{n_{\\text{steps}}}`` (`hr⁻¹`) from the **Nash (1957)** Gamma IUH via exact
regularized incomplete-gamma bin integrals (S-hydrograph differences), normalized so that
``\\sum_{i=1}^{n_{\\text{steps}}} u_i \\, \\Delta t = 1`` to machine precision.
"""
function unit_hydrograph_ordinates(uh::NashUnitHydrograph, n_steps::Integer)
    ns = Int(n_steps)
    ns >= 1 || throw(HydrologyError("n_steps must be >= 1, got $n_steps"))

    dt = uh.dt_hr
    k = uh.k_hr
    n = uh.n
    u = Vector{Float64}(undef, ns)

    p_prev = 0.0
    q_prev = 1.0
    total_mass = 0.0
    @inbounds for i in 1:ns
        x = (i * dt) / k
        p_curr, q_curr = SpecialFunctions.gamma_inc(n, x)
        mass = p_prev < 0.5 ? (p_curr - p_prev) : (q_prev - q_curr)
        m_pos = max(0.0, mass)
        u[i] = m_pos / dt
        total_mass += m_pos
        p_prev = p_curr
        q_prev = q_curr
    end

    if total_mass > 0.0
        inv_mass = 1.0 / total_mass
        @inbounds for i in 1:ns
            u[i] *= inv_mass
        end
    else
        # Extreme truncation fallback: log-space midpoint softmax
        log_vals = Vector{Float64}(undef, ns)
        lg = SpecialFunctions.loggamma(n)
        log_k = log(k)
        max_lv = -Inf
        @inbounds for i in 1:ns
            z = ((i - 0.5) * dt) / k
            lv = -log_k - lg + (n - 1.0) * log(z) - z
            log_vals[i] = lv
            lv > max_lv && (max_lv = lv)
        end
        s = 0.0
        @inbounds for i in 1:ns
            w = exp(log_vals[i] - max_lv)
            u[i] = w
            s += w
        end
        inv_s_dt = 1.0 / (s * dt)
        @inbounds for i in 1:ns
            u[i] *= inv_s_dt
        end
    end

    return u
end

# ==============================================================================
# 2. Beaver / Leaky-Dam Cascade Specification
# ==============================================================================

"""
    DamCascadeSpec(n_dams, storage_per_dam_m3, orifice_discharge_m3s;
                   initial_fill_fraction=0.2, sediment_trap_efficiency=0.55,
                   phosphorus_retention=0.45, nitrogen_retention=0.35)
    DamCascadeSpec(; n_dams=5, storage_per_dam_m3=500.0, orifice_discharge_m3s=0.5,
                   initial_fill_fraction=0.2, sediment_trap_efficiency=0.55,
                   phosphorus_retention=0.45, nitrogen_retention=0.35)

Immutable specification for a series cascade of `n_dams` leaky woody / beaver dams
(Puttock et al. 2017, 2021) attenuating storm hydrographs and trapping suspended sediment
and nutrients.

Each dam provides freeboard flood-detention storage
``S_{\\text{avail}} = (1 - f_0) S_{\\max}`` above its permanent baseflow pond
``f_0 S_{\\max}``, releases stored storm water through a leaky woody matrix up to
`orifice_discharge_m3s` at full head, and spills excess inflow over the dam crest once
storage saturates.

Fields:
- `n_dams::Int`: number of dams in series (`>= 0`; `0` gives zero attenuation).
- `storage_per_dam_m3::Float64`: total pond storage capacity per dam (`m³`, `>= 0`).
- `orifice_discharge_m3s::Float64`: maximum leaky orifice outflow rate at full head
  (`m³/s`, `> 0`).
- `initial_fill_fraction::Float64`: pre-storm baseflow pool fraction `f₀ ∈ [0, 1]`
  (default `0.2`, leaving 80% freeboard storage).
- `sediment_trap_efficiency::Float64`: nominal single-dam suspended sediment trap
  efficiency in `[0, 1]` (default `0.55`, Puttock et al. 2017).
- `phosphorus_retention::Float64`: nominal single-dam total phosphorus retention
  efficiency in `[0, 1]` (default `0.45`).
- `nitrogen_retention::Float64`: nominal single-dam total nitrogen retention efficiency in
  `[0, 1]` (default `0.35`).
"""
struct DamCascadeSpec
    n_dams::Int
    storage_per_dam_m3::Float64
    orifice_discharge_m3s::Float64
    initial_fill_fraction::Float64
    sediment_trap_efficiency::Float64
    phosphorus_retention::Float64
    nitrogen_retention::Float64

    function DamCascadeSpec(n_dams::Integer,
                            storage_per_dam_m3::Real,
                            orifice_discharge_m3s::Real,
                            initial_fill_fraction::Real,
                            sediment_trap_efficiency::Real,
                            phosphorus_retention::Real,
                            nitrogen_retention::Real)
        nd = Int(n_dams)
        nd >= 0 || throw(HydrologyError("n_dams must be >= 0, got $n_dams"))
        s_m3 = Float64(storage_per_dam_m3)
        (isfinite(s_m3) && s_m3 >= 0.0) ||
            throw(HydrologyError("storage_per_dam_m3 must be finite and >= 0, got $storage_per_dam_m3"))
        q_o = Float64(orifice_discharge_m3s)
        (isfinite(q_o) && q_o > 0.0) ||
            throw(HydrologyError("orifice_discharge_m3s must be finite and > 0, got $orifice_discharge_m3s"))
        f0 = Float64(initial_fill_fraction)
        (isfinite(f0) && 0.0 <= f0 <= 1.0) ||
            throw(HydrologyError("initial_fill_fraction must lie in [0, 1], got $initial_fill_fraction"))
        sed = Float64(sediment_trap_efficiency)
        (isfinite(sed) && 0.0 <= sed <= 1.0) ||
            throw(HydrologyError("sediment_trap_efficiency must lie in [0, 1], got $sediment_trap_efficiency"))
        phos = Float64(phosphorus_retention)
        (isfinite(phos) && 0.0 <= phos <= 1.0) ||
            throw(HydrologyError("phosphorus_retention must lie in [0, 1], got $phosphorus_retention"))
        nit = Float64(nitrogen_retention)
        (isfinite(nit) && 0.0 <= nit <= 1.0) ||
            throw(HydrologyError("nitrogen_retention must lie in [0, 1], got $nitrogen_retention"))
        return new(nd, s_m3, q_o, f0, sed, phos, nit)
    end
end

function DamCascadeSpec(n_dams::Integer,
                        storage_per_dam_m3::Real,
                        orifice_discharge_m3s::Real;
                        initial_fill_fraction::Real=0.2,
                        sediment_trap_efficiency::Real=0.55,
                        phosphorus_retention::Real=0.45,
                        nitrogen_retention::Real=0.35)
    return DamCascadeSpec(n_dams, storage_per_dam_m3, orifice_discharge_m3s,
                          initial_fill_fraction, sediment_trap_efficiency,
                          phosphorus_retention, nitrogen_retention)
end

function DamCascadeSpec(;
                        n_dams::Integer=5,
                        storage_per_dam_m3::Real=500.0,
                        orifice_discharge_m3s::Real=0.5,
                        initial_fill_fraction::Real=0.2,
                        sediment_trap_efficiency::Real=0.55,
                        phosphorus_retention::Real=0.45,
                        nitrogen_retention::Real=0.35)
    return DamCascadeSpec(n_dams, storage_per_dam_m3, orifice_discharge_m3s,
                          initial_fill_fraction, sediment_trap_efficiency,
                          phosphorus_retention, nitrogen_retention)
end

# ==============================================================================
# 3. Storm Hydrograph Simulation & Dam-Cascade Routing
# ==============================================================================

"""
    StormHydrographResult

Immutable output of [`simulate_storm_hydrograph`](@ref).

Fields:
- `times_hr::Vector{Float64}`: elapsed time grid (`hr`) at the end of each step
  (`dt_hr, 2*dt_hr, ..., N*dt_hr`).
- `excess_mm::Vector{Float64}`: incremental SCS-CN rainfall excess (`mm`) at each step
  (zero during recession tail steps).
- `natural_discharge_m3s::Vector{Float64}`: unattenuated catchment discharge (`m³/s`) from
  convolving `excess_mm` with the Nash unit hydrograph.
- `discharge_m3s::Vector{Float64}`: routed discharge (`m³/s`) leaving the dam cascade
  (identical to `natural_discharge_m3s` when `dams === nothing` or `dams.n_dams == 0`).
- `peak_natural_m3s::Float64`: maximum of `natural_discharge_m3s` (`m³/s`).
- `peak_attenuated_m3s::Float64`: maximum of `discharge_m3s` (`m³/s`).
- `peak_attenuation_fraction::Float64`: fractional peak reduction
  `(peak_natural_m3s - peak_attenuated_m3s) / peak_natural_m3s ∈ [0, 1]` (`0.0` when peak
  natural discharge is zero).
- `peak_lag_hr::Float64`: time shift between attenuated and natural peak discharges (`hr`).
- `total_runoff_m3::Float64`: exact total storm runoff volume (`m³`) from cumulative
  SCS-CN rainfall excess over `area_km2`.
- `max_storage_used_m3::Float64`: peak total active storm detention volume stored across
  all dams simultaneously (`m³`).
- `residual_storage_m3::Float64`: active storm water remaining in dam storage at the end of
  the simulation horizon (`m³`), satisfying exact mass conservation
  `sum(discharge_m3s) * dt_s + residual_storage_m3 ≈ total_runoff_m3`.
- `overtopped::Bool`: `true` if any dam filled to capacity and spilled excess flow over its
  crest during the storm.
- `sediment_trapped_fraction::Float64`: cascade suspended-sediment retention fraction in
  `[0, 1]`.
- `phosphorus_retained_fraction::Float64`: cascade total-phosphorus retention fraction in
  `[0, 1]`.
- `nitrogen_retained_fraction::Float64`: cascade total-nitrogen retention fraction in
  `[0, 1]`.
"""
struct StormHydrographResult
    times_hr::Vector{Float64}
    excess_mm::Vector{Float64}
    natural_discharge_m3s::Vector{Float64}
    discharge_m3s::Vector{Float64}
    peak_natural_m3s::Float64
    peak_attenuated_m3s::Float64
    peak_attenuation_fraction::Float64
    peak_lag_hr::Float64
    total_runoff_m3::Float64
    max_storage_used_m3::Float64
    residual_storage_m3::Float64
    overtopped::Bool
    sediment_trapped_fraction::Float64
    phosphorus_retained_fraction::Float64
    nitrogen_retained_fraction::Float64
end

const _SETTLING_TAU_REF_S = 600.0 # 10-minute characteristic pond settling time scale

function _route_dam_cascade(Q_nat::Vector{Float64}, dt_s::Float64, dams::DamCascadeSpec)
    N = length(Q_nat)
    n_dams = dams.n_dams
    if n_dams == 0
        return copy(Q_nat), 0.0, 0.0, false, 0.0, 0.0, 0.0
    end

    S_max = dams.storage_per_dam_m3
    S_avail = (1.0 - dams.initial_fill_fraction) * S_max
    Q_o = dams.orifice_discharge_m3s
    tau_pond = S_max > 0.0 ? S_max / Q_o : 0.0
    res_weight = tau_pond > 0.0 ? tau_pond / (tau_pond + _SETTLING_TAU_REF_S) : 0.0

    total_storage_t = zeros(Float64, N)
    residual_storage = 0.0
    overtopped = false

    rem_sed = 1.0
    rem_p = 1.0
    rem_n = 1.0

    Q_curr = copy(Q_nat)
    Q_next = Vector{Float64}(undef, N)

    for _ in 1:n_dams
        V = 0.0
        vol_in = 0.0
        vol_spill = 0.0
        if S_avail <= 0.0
            @inbounds for t in 1:N
                qin = Q_curr[t]
                vol_in += qin * dt_s
                if qin > Q_o
                    overtopped = true
                    vol_spill += (qin - Q_o) * dt_s
                end
                Q_next[t] = qin
            end
        else
            k = Q_o / S_avail
            decay = exp(-k * dt_s)
            @inbounds for t in 1:N
                qin = Q_curr[t]
                vol_in += qin * dt_s
                V_eq = qin / k
                V_unclamped = V_eq + (V - V_eq) * decay
                if qin <= Q_o || V_unclamped <= S_avail
                    V_new = clamp(V_unclamped, 0.0, S_avail)
                    qout = qin - (V_new - V) / dt_s
                    Q_next[t] = max(0.0, qout)
                    V = V_new
                else
                    overtopped = true
                    t_fill = if V >= S_avail
                        0.0
                    else
                        ratio = (V_eq - S_avail) / (V_eq - V)
                        ratio > 0.0 ? clamp(-log(ratio) / k, 0.0, dt_s) : 0.0
                    end
                    vol_spill += max(0.0, qin - Q_o) * (dt_s - t_fill)
                    qout = qin - (S_avail - V) / dt_s
                    Q_next[t] = max(0.0, qout)
                    V = S_avail
                end
                total_storage_t[t] += V
            end
        end
        residual_storage += V
        if vol_in > 0.0 && res_weight > 0.0
            f_detained = clamp(1.0 - vol_spill / vol_in, 0.0, 1.0)
            eff = f_detained * res_weight
            rem_sed *= (1.0 - clamp(dams.sediment_trap_efficiency * eff, 0.0, 1.0))
            rem_p *= (1.0 - clamp(dams.phosphorus_retention * eff, 0.0, 1.0))
            rem_n *= (1.0 - clamp(dams.nitrogen_retention * eff, 0.0, 1.0))
        end
        Q_curr, Q_next = Q_next, Q_curr
    end

    max_storage = isempty(total_storage_t) ? 0.0 : maximum(total_storage_t)
    return Q_curr, max_storage, residual_storage, overtopped, 1.0 - rem_sed, 1.0 - rem_p,
           1.0 - rem_n
end

"""
    simulate_storm_hydrograph(storm_precip_mm::AbstractVector{<:Real}, cn::Real,
                              area_km2::Real, uh::NashUnitHydrograph;
                              dams::Union{Nothing,DamCascadeSpec}=nothing,
                              Ia_ratio::Real=0.2,
                              tail_steps::Union{Nothing,Integer}=nothing) -> StormHydrographResult

Simulate a catchment storm hydrograph from a rainfall hyetograph `storm_precip_mm` (`mm`
per time step `uh.dt_hr`), USDA NRCS Curve Number `cn ∈ (0, 100]`, catchment area
`area_km2 > 0`, and [`NashUnitHydrograph`](@ref) `uh`, with optional sequential routing
through a beaver / leaky-dam cascade ([`DamCascadeSpec`](@ref)).

Physics and exact conservation properties:
1. **Incremental SCS-CN excess**: cumulative precipitation ``P_m = \\sum_{j=1}^m p_j`` is
   mapped through [`scs_cn_runoff`](@ref) so incremental excess
   ``\\Delta Q_m = Q(P_m) - Q(P_{m-1})`` telescopes exactly to
   ``\\sum \\Delta Q_m = \\mathrm{scs\\_cn\\_runoff}(\\sum p_m, \\mathrm{cn})``.
2. **Volume-conserving Nash IUH convolution**: `excess_mm` is convolved with normalized
   [`unit_hydrograph_ordinates`](@ref) of length `tail_steps + 1` so that
   ``\\sum Q_{\\text{nat}}[t] \\, \\Delta t_{\\text{s}} = V_{\\text{runoff}}`` to machine
   precision.
3. **Nonlinear leaky-dam cascade routing**: when `dams !== nothing` and `dams.n_dams > 0`,
   flow is routed sequentially through `dams.n_dams` reservoirs using piecewise-exact
   linear-orifice seepage below capacity and broad-crested spillway overtopping once full,
   capturing the Puttock et al. (2021) nonlinear saturation law (strong attenuation on
   small/moderate storms; diminished attenuation upon overtopping during extreme events)
   and exact volume conservation accounting for `residual_storage_m3`.
"""
function simulate_storm_hydrograph(storm_precip_mm::AbstractVector{<:Real},
                                   cn::Real,
                                   area_km2::Real,
                                   uh::NashUnitHydrograph;
                                   dams::Union{Nothing,DamCascadeSpec}=nothing,
                                   Ia_ratio::Real=0.2,
                                   tail_steps::Union{Nothing,Integer}=nothing)
    M = length(storm_precip_mm)
    M >= 1 || throw(HydrologyError("storm_precip_mm must be non-empty"))
    area = Float64(area_km2)
    (isfinite(area) && area > 0.0) ||
        throw(HydrologyError("area_km2 must be finite and > 0, got $area_km2"))
    # Validate CN and Ia_ratio upfront via scs_cn_runoff
    scs_cn_runoff(0.0, cn; Ia_ratio=Ia_ratio)

    t_steps = if tail_steps === nothing
        uh_tail_hr = uh.n * uh.k_hr + 10.0 * sqrt(uh.n) * uh.k_hr
        dam_tail_hr = if dams !== nothing && dams.n_dams > 0 &&
                         dams.storage_per_dam_m3 > 0.0
            tau_hr = (1.0 - dams.initial_fill_fraction) * dams.storage_per_dam_m3 /
                     (3600.0 * dams.orifice_discharge_m3s)
            dams.n_dams * tau_hr + 8.0 * sqrt(Float64(dams.n_dams)) * tau_hr
        else
            0.0
        end
        max(20, ceil(Int, (uh_tail_hr + dam_tail_hr) / uh.dt_hr))
    else
        ts = Int(tail_steps)
        ts >= 0 || throw(HydrologyError("tail_steps must be >= 0, got $tail_steps"))
        ts
    end

    N = M + t_steps
    times_hr = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        times_hr[i] = i * uh.dt_hr
    end

    # Incremental SCS-CN rainfall excess (mm)
    excess_mm = zeros(Float64, N)
    p_cum = 0.0
    q_cum_prev = 0.0
    @inbounds for m in 1:M
        pm = Float64(storm_precip_mm[m])
        (isfinite(pm) && pm >= 0.0) ||
            throw(HydrologyError("storm_precip_mm[$m] must be finite and >= 0, got $(storm_precip_mm[m])"))
        p_cum += pm
        q_cum = scs_cn_runoff(p_cum, cn; Ia_ratio=Ia_ratio)
        excess_mm[m] = max(0.0, q_cum - q_cum_prev)
        q_cum_prev = q_cum
    end

    total_runoff_m3 = q_cum_prev * area * 1000.0

    # Discrete convolution with length-(t_steps + 1) normalized Nash UH ordinates
    L = t_steps + 1
    u_ord = unit_hydrograph_ordinates(uh, L)
    natural_discharge_m3s = zeros(Float64, N)
    vol_to_q = (area * 1000.0) / 3600.0
    @inbounds for m in 1:M
        em = excess_mm[m]
        em == 0.0 && continue
        scale = em * vol_to_q
        for j in 1:L
            natural_discharge_m3s[m + j - 1] += scale * u_ord[j]
        end
    end

    dt_s = uh.dt_hr * 3600.0
    discharge_m3s, max_storage_used_m3, residual_storage_m3, overtopped, sed_frac, p_frac, n_frac = if dams ===
                                                                                                       nothing ||
                                                                                                       dams.n_dams ==
                                                                                                       0
        (copy(natural_discharge_m3s), 0.0, 0.0, false, 0.0, 0.0, 0.0)
    else
        _route_dam_cascade(natural_discharge_m3s, dt_s, dams)
    end

    peak_nat, idx_nat = findmax(natural_discharge_m3s)
    peak_att, idx_att = findmax(discharge_m3s)
    if peak_nat > 0.0
        peak_atten = clamp((peak_nat - peak_att) / peak_nat, 0.0, 1.0)
        peak_lag = times_hr[idx_att] - times_hr[idx_nat]
    else
        peak_atten = 0.0
        peak_lag = 0.0
    end

    return StormHydrographResult(times_hr, excess_mm, natural_discharge_m3s, discharge_m3s,
                                 peak_nat, peak_att, peak_atten, peak_lag, total_runoff_m3,
                                 max_storage_used_m3, residual_storage_m3, overtopped,
                                 sed_frac, p_frac, n_frac)
end
