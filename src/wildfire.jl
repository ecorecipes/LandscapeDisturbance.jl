# Surface wildfire spread physics (Rothermel 1972; Frandsen 1973; Albini 1976;
# Anderson 1982, 1983; Finney 1998, 2002 MTT; Andrews et al. 2013; Andrews 2018),
# stochastic cellular fire propagation with spotting, fuel-treatment interventions,
# and Weibull fire-return-interval MLE (Johnson & Gutsell 1994).

# Exact SI <-> Imperial conversion constants (Andrews 2018 GTR-RMRS-371)
const _KG_M2_TO_LB_FT2 = 0.2048161436225216     # 1 kg/m^2 in lb/ft^2
const _M_INV_TO_FT_INV = 0.3048                 # 1 m^-1 in ft^-1
const _M_TO_FT = 1.0 / 0.3048                   # 1 m in ft
const _KJ_KG_TO_BTU_LB = 0.429922614141881      # 1 kJ/kg in BTU/lb
const _MS_TO_FT_MIN = 60.0 / 0.3048             # 1 m/s in ft/min
const _FT_MIN_TO_M_MIN = 0.3048                 # 1 ft/min in m/min
const _BTU_FT2_MIN_TO_KW_M2 = 0.18927509665     # 1 BTU/(ft^2*min) in kW/m^2
const _BTU_FT3_TO_KJ_M3 = 37.2589458078         # 1 BTU/ft^3 in kJ/m^3
const _LB_FT3_TO_KG_M3 = 16.01846337396         # 1 lb/ft^3 in kg/m^3

# ==============================================================================
# 1. FuelModel & Standard Anderson (1982) 13 Fuel Models
# ==============================================================================

"""
    FuelModel(; name=:custom, code=0,
              load_1h, load_10h=0.0, load_100h=0.0,
              load_live_herb=0.0, load_live_woody=0.0,
              sav_1h, sav_10h=358.0, sav_100h=98.0,
              sav_live_herb=4921.0, sav_live_woody=4921.0,
              depth, moisture_extinction,
              heat_content=18622.0, particle_density=512.5908,
              mineral_total=0.0555, mineral_effective=0.010)

Immutable surface fuel bed specification in SI units for the Rothermel (1972) surface
fire spread model (with Frandsen 1973 and Albini 1976 corrections).

Fields:
- `name::Symbol`: human-readable model identifier.
- `code::Int`: Anderson (1982) model code (`1..13`) or `0` for custom fuel models.
- `load_1h, load_10h, load_100h::Float64`: oven-dry dead fuel loads (`kg/m^2`; note
  `1 t/ha = 0.1 kg/m^2`).
- `load_live_herb, load_live_woody::Float64`: oven-dry live herbaceous and woody fuel
  loads (`kg/m^2`).
- `sav_1h, sav_10h, sav_100h, sav_live_herb, sav_live_woody::Float64`: characteristic
  surface-area-to-volume ratios (`m^-1 = m^2/m^3`).
- `depth::Float64`: fuel bed depth `δ` (`m`, `> 0`).
- `moisture_extinction::Float64`: dead fuel moisture of extinction fraction `M_x` (e.g.
  `0.12` for 12% oven-dry moisture).
- `heat_content::Float64`: low heat content `h` (`kJ/kg`, default `18622.0`).
- `particle_density::Float64`: oven-dry fuel particle density `ρ_p` (`kg/m^3`, default
  `512.5908` = `32 lb/ft^3`).
- `mineral_total::Float64`: total mineral content fraction `S_T` (default `0.0555`).
- `mineral_effective::Float64`: silica-free mineral content fraction `S_e` (default `0.010`).
"""
struct FuelModel
    name::Symbol
    code::Int
    load_1h::Float64
    load_10h::Float64
    load_100h::Float64
    load_live_herb::Float64
    load_live_woody::Float64
    sav_1h::Float64
    sav_10h::Float64
    sav_100h::Float64
    sav_live_herb::Float64
    sav_live_woody::Float64
    depth::Float64
    moisture_extinction::Float64
    heat_content::Float64
    particle_density::Float64
    mineral_total::Float64
    mineral_effective::Float64

    function FuelModel(; name::Union{Symbol,AbstractString}=:custom,
                       code::Integer=0,
                       load_1h::Real,
                       load_10h::Real=0.0,
                       load_100h::Real=0.0,
                       load_live_herb::Real=0.0,
                       load_live_woody::Real=0.0,
                       sav_1h::Real,
                       sav_10h::Real=358.0,
                       sav_100h::Real=98.0,
                       sav_live_herb::Real=4921.0,
                       sav_live_woody::Real=4921.0,
                       depth::Real,
                       moisture_extinction::Real,
                       heat_content::Real=18622.0,
                       particle_density::Real=512.5908,
                       mineral_total::Real=0.0555,
                       mineral_effective::Real=0.010)
        loads = (Float64(load_1h), Float64(load_10h), Float64(load_100h),
                 Float64(load_live_herb), Float64(load_live_woody))
        savs = (Float64(sav_1h), Float64(sav_10h), Float64(sav_100h),
                Float64(sav_live_herb), Float64(sav_live_woody))
        load_names = (:load_1h, :load_10h, :load_100h, :load_live_herb, :load_live_woody)
        sav_names = (:sav_1h, :sav_10h, :sav_100h, :sav_live_herb, :sav_live_woody)
        for i in 1:5
            (isfinite(loads[i]) && loads[i] >= 0.0) ||
                throw(FuelModelError(load_names[i], loads[i],
                                     "$(load_names[i]) must be finite and nonnegative"))
            (isfinite(savs[i]) && savs[i] >= 0.0) ||
                throw(FuelModelError(sav_names[i], savs[i],
                                     "$(sav_names[i]) must be finite and nonnegative"))
            if loads[i] > 0.0 && savs[i] <= 0.0
                throw(FuelModelError(sav_names[i], savs[i],
                                     "$(sav_names[i]) must be strictly positive when $(load_names[i]) > 0"))
            end
        end
        (loads[1] + loads[2] + loads[3] > 0.0) ||
            throw(FuelModelError(:load_1h, loads[1],
                                 "at least one dead fuel class must have positive load"))
        d = Float64(depth)
        (isfinite(d) && d > 0.0) ||
            throw(FuelModelError(:depth, depth, "fuel bed depth must be finite and > 0"))
        mx = Float64(moisture_extinction)
        (isfinite(mx) && mx > 0.0) ||
            throw(FuelModelError(:moisture_extinction, moisture_extinction,
                                 "moisture_extinction must be finite and > 0"))
        hc = Float64(heat_content)
        (isfinite(hc) && hc > 0.0) ||
            throw(FuelModelError(:heat_content, heat_content,
                                 "heat_content must be finite and > 0"))
        rp = Float64(particle_density)
        (isfinite(rp) && rp > 0.0) ||
            throw(FuelModelError(:particle_density, particle_density,
                                 "particle_density must be finite and > 0"))
        st = Float64(mineral_total)
        (isfinite(st) && 0.0 <= st < 1.0) ||
            throw(FuelModelError(:mineral_total, mineral_total,
                                 "mineral_total must lie in [0, 1)"))
        se = Float64(mineral_effective)
        (isfinite(se) && 0.0 < se <= 1.0) ||
            throw(FuelModelError(:mineral_effective, mineral_effective,
                                 "mineral_effective must lie in (0, 1]"))
        return new(Symbol(name), Int(code), loads[1], loads[2], loads[3], loads[4],
                   loads[5], savs[1], savs[2], savs[3], savs[4], savs[5], d, mx, hc, rp, st,
                   se)
    end
end

# Standard Anderson (1982) GTR-INT-122 13 Fire Behavior Fuel Models (metric SI values
# matching Anderson 1982 / Rothermel SFM_metric: loads in kg/m^2, SAV in m^-1, depth in m,
# moisture_extinction as fraction).
const _ANDERSON_SPECS = ((1, :short_grass, 0.166, 0.0, 0.0, 0.0, 0.0, 11483.0, 0.0, 0.0,
                          0.0, 0.0, 0.30, 0.12),
                         (2, :timber_grass_understory, 0.449, 0.225, 0.112, 0.112, 0.0,
                          9843.0, 358.0, 98.0, 4921.0, 0.0, 0.30, 0.15),
                         (3, :tall_grass, 0.674, 0.0, 0.0, 0.0, 0.0, 4921.0, 0.0, 0.0, 0.0,
                          0.0, 0.76, 0.25),
                         (4, :chaparral, 1.123, 0.898, 0.449, 0.0, 1.123, 6562.0, 358.0,
                          98.0, 0.0, 4921.0, 1.83, 0.20),
                         (5, :brush, 0.225, 0.112, 0.0, 0.0, 0.579, 6562.0, 358.0, 98.0,
                          0.0, 4921.0, 0.61, 0.20),
                         (6, :dormant_brush, 0.370, 0.618, 0.494, 0.0, 0.0, 5741.0, 358.0,
                          98.0, 0.0, 0.0, 0.76, 0.25),
                         (7, :southern_rough, 0.272, 0.469, 0.371, 0.0, 0.091, 5741.0,
                          358.0, 98.0, 0.0, 4921.0, 0.76, 0.40),
                         (8, :closed_timber_litter, 0.337, 0.225, 0.561, 0.0, 0.0, 6562.0,
                          358.0, 98.0, 0.0, 0.0, 0.06, 0.30),
                         (9, :hardwood_litter, 0.654, 0.093, 0.034, 0.0, 0.0, 8202.0, 358.0,
                          98.0, 0.0, 0.0, 0.06, 0.25),
                         (10, :timber_litter_understory, 0.674, 0.449, 1.123, 0.0, 0.449,
                          6562.0, 358.0, 98.0, 0.0, 4921.0, 0.30, 0.25),
                         (11, :light_logging_slash, 0.337, 1.010, 1.235, 0.0, 0.0, 4921.0,
                          358.0, 98.0, 0.0, 0.0, 0.30, 0.15),
                         (12, :medium_logging_slash, 0.898, 2.144, 3.706, 0.0, 0.0, 4921.0,
                          358.0, 98.0, 0.0, 0.0, 0.70, 0.20),
                         (13, :heavy_logging_slash, 1.572, 5.166, 6.289, 0.0, 0.0, 4921.0,
                          358.0, 98.0, 0.0, 0.0, 0.91, 0.25))

"""
    anderson_fuel_model(id::Integer) -> FuelModel
    anderson_fuel_model(name::Symbol) -> FuelModel

Return one of the 13 standard Anderson (1982) Fire Behavior Fuel Models (`1..13`):

1. `:short_grass` — Short grass (1 ft)
2. `:timber_grass_understory` — Timber (grass and understory)
3. `:tall_grass` — Tall grass (2.5 ft)
4. `:chaparral` — Chaparral (6 ft)
5. `:brush` — Brush (2 ft)
6. `:dormant_brush` — Dormant brush, hardwood slash
7. `:southern_rough` — Southern rough
8. `:closed_timber_litter` — Closed timber litter
9. `:hardwood_litter` — Hardwood litter
10. `:timber_litter_understory` — Timber (litter and understory)
11. `:light_logging_slash` — Light logging slash
12. `:medium_logging_slash` — Medium logging slash
13. `:heavy_logging_slash` — Heavy logging slash
"""
function anderson_fuel_model(id::Integer)
    idx = Int(id)
    (1 <= idx <= 13) ||
        throw(FuelModelError(:code, id, "Anderson fuel model id must be in 1..13, got $id"))
    s = _ANDERSON_SPECS[idx]
    return FuelModel(; name=s[2], code=s[1],
                     load_1h=s[3], load_10h=s[4], load_100h=s[5],
                     load_live_herb=s[6], load_live_woody=s[7],
                     sav_1h=s[8], sav_10h=s[9], sav_100h=s[10],
                     sav_live_herb=s[11], sav_live_woody=s[12],
                     depth=s[13], moisture_extinction=s[14])
end

function anderson_fuel_model(name::Symbol)
    for s in _ANDERSON_SPECS
        s[2] === name && return anderson_fuel_model(s[1])
    end
    return throw(FuelModelError(:name, name, "unknown Anderson fuel model name :$name"))
end

"""
    anderson_fuel_models() -> Dict{Int,FuelModel}

Return a dictionary mapping Anderson fuel model codes `1..13` to their [`FuelModel`](@ref)
specifications.
"""
function anderson_fuel_models()
    return Dict{Int,FuelModel}(k => anderson_fuel_model(k) for k in 1:13)
end

# ==============================================================================
# 2. Exact Rothermel (1972) Surface Fire Spread Physics
# ==============================================================================

"""
    RothermelResult

Immutable output of [`rothermel_spread`](@ref) for a [`FuelModel`](@ref) under given
fuel moisture, midflame wind speed, and terrain slope.

Fields:
- `ros::Float64`: surface headfire rate of spread `R` (`m/min`).
- `ros_ms::Float64`: surface headfire rate of spread (`m/s`).
- `reaction_intensity::Float64`: total reaction intensity `I_R` (`kW/m^2`).
- `reaction_intensity_dead::Float64`: dead-fuel reaction intensity (`kW/m^2`).
- `reaction_intensity_live::Float64`: live-fuel reaction intensity (`kW/m^2`).
- `byram_intensity::Float64`: Byram (1959) fireline intensity `I_B` (`kW/m`).
- `flame_length::Float64`: Byram (1959) flame length `L_f = 0.0775 * I_B^0.46` (`m`).
- `heat_per_unit_area::Float64`: heat per unit area `H_A` (`kJ/m^2`).
- `residence_time::Float64`: flaming residence time `τ_r = 384 / σ̃_imp` (`min`).
- `propagating_flux_ratio::Float64`: dimensionless propagating flux ratio `ξ`.
- `heat_source::Float64`: propagating heat flux `I_R * ξ * (1 + φ_w + φ_s)` (`kW/m^2`).
- `heat_sink::Float64`: heat required for ignition per unit volume `ρ_b ε Q_ig` (`kJ/m^3`).
- `wind_factor::Float64`: dimensionless wind coefficient `φ_w`.
- `slope_factor::Float64`: dimensionless slope coefficient `φ_s`.
- `characteristic_sav::Float64`: surface-area-weighted fuel-bed SAV `σ̃` (`m^-1`).
- `bulk_density::Float64`: oven-dry fuel-bed bulk density `ρ_b` (`kg/m^3`).
- `packing_ratio::Float64`: fuel-bed packing ratio `β = ρ_b / ρ_p`.
- `relative_packing_ratio::Float64`: relative packing ratio `β / β_op`.
- `live_moisture_extinction::Float64`: Albini (1976) live fuel moisture of extinction `M_x,l`.
- `effective_wind::Float64`: effective midflame wind speed (`m/s`).
"""
struct RothermelResult
    ros::Float64
    ros_ms::Float64
    reaction_intensity::Float64
    reaction_intensity_dead::Float64
    reaction_intensity_live::Float64
    byram_intensity::Float64
    flame_length::Float64
    heat_per_unit_area::Float64
    residence_time::Float64
    propagating_flux_ratio::Float64
    heat_source::Float64
    heat_sink::Float64
    wind_factor::Float64
    slope_factor::Float64
    characteristic_sav::Float64
    bulk_density::Float64
    packing_ratio::Float64
    relative_packing_ratio::Float64
    live_moisture_extinction::Float64
    effective_wind::Float64
end

@inline function _moisture_damping(mf::Float64, mx::Float64)
    (mx <= 0.0 || mf >= mx) && return 0.0
    r = clamp(mf / mx, 0.0, 1.0)
    return max(0.0, 1.0 - 2.59 * r + 5.11 * r * r - 3.52 * r * r * r)
end

@inline function _albini_sav_bin(sig_imp::Float64)
    sig_imp >= 1200.0 && return 1
    sig_imp >= 192.0 && return 2
    sig_imp >= 96.0 && return 3
    sig_imp >= 48.0 && return 4
    return 5
end

function _unpack_dead_moisture(m::Real)
    mf = Float64(m)
    (isfinite(mf) && mf >= 0.0) ||
        throw(FuelModelError(:moisture_dead, m, "moisture_dead must be finite and >= 0"))
    return (mf, mf, mf)
end

function _unpack_dead_moisture(m::Union{Tuple{Real,Real,Real},AbstractVector{<:Real}})
    length(m) == 3 ||
        throw(FuelModelError(:moisture_dead, m,
                             "moisture_dead vector/tuple must have length 3 (1h, 10h, 100h)"))
    m1, m2, m3 = Float64(m[1]), Float64(m[2]), Float64(m[3])
    (isfinite(m1) && m1 >= 0.0 && isfinite(m2) && m2 >= 0.0 && isfinite(m3) && m3 >= 0.0) ||
        throw(FuelModelError(:moisture_dead, m,
                             "all dead moisture entries must be finite and >= 0"))
    return (m1, m2, m3)
end

function _unpack_live_moisture(m::Real)
    mf = Float64(m)
    (isfinite(mf) && mf >= 0.0) ||
        throw(FuelModelError(:moisture_live, m, "moisture_live must be finite and >= 0"))
    return (mf, mf)
end

function _unpack_live_moisture(m::Union{Tuple{Real,Real},AbstractVector{<:Real}})
    length(m) == 2 ||
        throw(FuelModelError(:moisture_live, m,
                             "moisture_live vector/tuple must have length 2 (herb, woody)"))
    m1, m2 = Float64(m[1]), Float64(m[2])
    (isfinite(m1) && m1 >= 0.0 && isfinite(m2) && m2 >= 0.0) ||
        throw(FuelModelError(:moisture_live, m,
                             "all live moisture entries must be finite and >= 0"))
    return (m1, m2)
end

# Internal kernel returning both the RothermelResult and the wind-factor constants (C, B, E,
# beta_ratio) needed to invert slope-equivalent wind speed in 2D MTT propagation.
function _rothermel_core(fuel::FuelModel, m_dead::NTuple{3,Float64},
                         m_live::NTuple{2,Float64}, wind_ms::Float64, slope_deg::Float64,
                         wind_limit::Symbol)
    # Convert fuel parameters to Rothermel (1972) / Albini (1976) imperial units
    w = (fuel.load_1h * _KG_M2_TO_LB_FT2,
         fuel.load_10h * _KG_M2_TO_LB_FT2,
         fuel.load_100h * _KG_M2_TO_LB_FT2,
         fuel.load_live_herb * _KG_M2_TO_LB_FT2,
         fuel.load_live_woody * _KG_M2_TO_LB_FT2)
    s = (fuel.sav_1h * _M_INV_TO_FT_INV,
         fuel.sav_10h * _M_INV_TO_FT_INV,
         fuel.sav_100h * _M_INV_TO_FT_INV,
         fuel.sav_live_herb * _M_INV_TO_FT_INV,
         fuel.sav_live_woody * _M_INV_TO_FT_INV)
    m = (m_dead[1], m_dead[2], m_dead[3], m_live[1], m_live[2])
    delta = fuel.depth * _M_TO_FT
    mx_d = fuel.moisture_extinction
    h_imp = fuel.heat_content * _KJ_KG_TO_BTU_LB
    rho_p = fuel.particle_density / _LB_FT3_TO_KG_M3
    eta_s = min(1.0, 0.174 * (fuel.mineral_effective^(-0.19)))

    # Surface area per unit ground area A_i = sigma_i * w_i / rho_p
    A1 = (w[1] > 0.0 && s[1] > 0.0) ? (s[1] * w[1] / rho_p) : 0.0
    A2 = (w[2] > 0.0 && s[2] > 0.0) ? (s[2] * w[2] / rho_p) : 0.0
    A3 = (w[3] > 0.0 && s[3] > 0.0) ? (s[3] * w[3] / rho_p) : 0.0
    A4 = (w[4] > 0.0 && s[4] > 0.0) ? (s[4] * w[4] / rho_p) : 0.0
    A5 = (w[5] > 0.0 && s[5] > 0.0) ? (s[5] * w[5] / rho_p) : 0.0
    A_d = A1 + A2 + A3
    A_l = A4 + A5
    A_t = A_d + A_l
    A_t > 0.0 ||
        throw(FuelModelError(:load_1h, fuel.load_1h, "total fuel surface area must be > 0"))

    f_d = A_d / A_t
    f_l = A_l / A_t
    f = (A_d > 0.0 ? A1 / A_d : 0.0,
         A_d > 0.0 ? A2 / A_d : 0.0,
         A_d > 0.0 ? A3 / A_d : 0.0,
         A_l > 0.0 ? A4 / A_l : 0.0,
         A_l > 0.0 ? A5 / A_l : 0.0)

    # Albini (1976) size-class bin grouping weights g_i for net fuel loading
    st_fac = 1.0 - fuel.mineral_total
    wn = (w[1] * st_fac, w[2] * st_fac, w[3] * st_fac, w[4] * st_fac, w[5] * st_fac)
    bins = (s[1] > 0.0 ? _albini_sav_bin(s[1]) : 0,
            s[2] > 0.0 ? _albini_sav_bin(s[2]) : 0,
            s[3] > 0.0 ? _albini_sav_bin(s[3]) : 0,
            s[4] > 0.0 ? _albini_sav_bin(s[4]) : 0,
            s[5] > 0.0 ? _albini_sav_bin(s[5]) : 0)

    W_d = 0.0
    for i in 1:3
        w[i] > 0.0 || continue
        gi = 0.0
        bi = bins[i]
        for k in 1:3
            (w[k] > 0.0 && bins[k] == bi) && (gi += f[k])
        end
        W_d += gi * wn[i]
    end
    W_l = 0.0
    for i in 4:5
        w[i] > 0.0 || continue
        gi = 0.0
        bi = bins[i]
        for k in 4:5
            (w[k] > 0.0 && bins[k] == bi) && (gi += f[k])
        end
        W_l += gi * wn[i]
    end

    # Characteristic SAV and fuel moistures
    sig_d = f[1] * s[1] + f[2] * s[2] + f[3] * s[3]
    sig_l = f[4] * s[4] + f[5] * s[5]
    sig = f_d * sig_d + f_l * sig_l
    mf_d = f[1] * m[1] + f[2] * m[2] + f[3] * m[3]
    mf_l = f[4] * m[4] + f[5] * m[5]

    # Albini (1976) live fuel moisture of extinction
    mx_l = if A_l > 0.0
        num = 0.0
        m_num = 0.0
        for i in 1:3
            if w[i] > 0.0 && s[i] > 0.0
                term = w[i] * exp(-138.0 / s[i])
                num += term
                m_num += m[i] * term
            end
        end
        den = 0.0
        for i in 4:5
            if w[i] > 0.0 && s[i] > 0.0
                den += w[i] * exp(-500.0 / s[i])
            end
        end
        if den > 0.0 && num > 0.0
            W_ratio = num / den
            mf_dead_prime = m_num / num
            max(mx_d, 2.9 * W_ratio * (1.0 - mf_dead_prime / mx_d) - 0.226)
        else
            mx_d
        end
    else
        mx_d
    end

    eta_md = _moisture_damping(mf_d, mx_d)
    eta_ml = A_l > 0.0 ? _moisture_damping(mf_l, mx_l) : 0.0

    # Bulk density, packing ratio, optimum packing ratio
    w_tot = w[1] + w[2] + w[3] + w[4] + w[5]
    rho_b = w_tot / delta
    beta = rho_b / rho_p
    beta_op = 3.348 * (sig^(-0.8189))
    beta_ratio = beta / beta_op

    # Reaction velocity & reaction intensity (BTU / (ft^2 * min))
    sig15 = sig^1.5
    gamma_max = sig15 / (495.0 + 0.0594 * sig15)
    A_exp = 133.0 * (sig^(-0.7913))
    gamma_p = gamma_max * (beta_ratio^A_exp) * exp(A_exp * (1.0 - beta_ratio))
    IR_d = gamma_p * W_d * h_imp * eta_md * eta_s
    IR_l = gamma_p * W_l * h_imp * eta_ml * eta_s
    IR = IR_d + IR_l

    # Propagating flux ratio
    xi = exp((0.792 + 0.681 * sqrt(sig)) * (beta + 0.1)) / (192.0 + 0.2595 * sig)

    # Wind factor
    C_w = 7.47 * exp(-0.133 * (sig^0.55))
    B_w = 0.02526 * (sig^0.54)
    E_w = 0.715 * exp(-3.59e-4 * sig)

    u_raw = wind_ms * _MS_TO_FT_MIN
    u_eff = if wind_limit === :none
        u_raw
    elseif wind_limit === :rothermel1972
        min(u_raw, 0.9 * IR)
    elseif wind_limit === :andrews2013
        min(u_raw, 96.8 * cbrt(max(0.0, IR)))
    else
        throw(ArgumentError("wind_limit must be :none, :rothermel1972, or :andrews2013, got :$wind_limit"))
    end
    phi_w = u_eff > 0.0 ? (C_w * (u_eff^B_w) * (beta_ratio^(-E_w))) : 0.0

    # Slope factor (upslope only; downslope clamped to 0 in Rothermel 1D model)
    tan_phi = slope_deg > 0.0 ? tand(slope_deg) : 0.0
    phi_s = 5.275 * (beta^(-0.3)) * tan_phi * tan_phi

    # Heat sink (BTU / ft^3)
    hs_d = 0.0
    for i in 1:3
        if s[i] > 0.0
            hs_d += f[i] * exp(-138.0 / s[i]) * (250.0 + 1116.0 * m[i])
        end
    end
    hs_l = 0.0
    for i in 4:5
        if s[i] > 0.0
            hs_l += f[i] * exp(-138.0 / s[i]) * (250.0 + 1116.0 * m[i])
        end
    end
    heat_sink_imp = rho_b * (f_d * hs_d + f_l * hs_l)

    heat_source_imp = IR * xi * (1.0 + phi_w + phi_s)
    ros_ft_min = (heat_sink_imp > 0.0 && IR > 0.0) ? (heat_source_imp / heat_sink_imp) : 0.0
    ros_m_min = ros_ft_min * _FT_MIN_TO_M_MIN
    ros_m_s = ros_m_min / 60.0

    # SI energetic outputs
    IR_kwm2 = IR * _BTU_FT2_MIN_TO_KW_M2
    IRd_kwm2 = IR_d * _BTU_FT2_MIN_TO_KW_M2
    IRl_kwm2 = IR_l * _BTU_FT2_MIN_TO_KW_M2
    heat_source_kwm2 = heat_source_imp * _BTU_FT2_MIN_TO_KW_M2
    heat_sink_kjm3 = heat_sink_imp * _BTU_FT3_TO_KJ_M3
    tau_r = 384.0 / sig
    heat_per_area = IR_kwm2 * 60.0 * tau_r
    byram_I = heat_per_area * ros_m_s
    flame_L = byram_I > 0.0 ? (0.0775 * (byram_I^0.46)) : 0.0

    res = RothermelResult(ros_m_min, ros_m_s, IR_kwm2, IRd_kwm2, IRl_kwm2, byram_I,
                          flame_L, heat_per_area, tau_r, xi, heat_source_kwm2,
                          heat_sink_kjm3, phi_w, phi_s, sig / _M_INV_TO_FT_INV,
                          rho_b * _LB_FT3_TO_KG_M3, beta, beta_ratio, mx_l,
                          u_eff / _MS_TO_FT_MIN)
    wind_coeff = C_w * (beta_ratio^(-E_w))
    return res, wind_coeff, B_w
end

"""
    rothermel_spread(fuel::FuelModel, moisture_dead, moisture_live,
                     wind_midflame, slope_deg; wind_limit=:none) -> RothermelResult

Compute exact **Rothermel (1972)** surface fire rate of spread `R` (`m/min`), reaction
intensity `I_R` (`kW/m^2`), Byram fireline intensity `I_B` (`kW/m`), Byram flame length
`L_f` (`m`), wind factor `φ_w`, and slope factor `φ_s`, incorporating the standard
Frandsen (1973), Albini (1976), and Andrews, Cruz & Rothermel (2013) formulations.

Arguments:
- `fuel::FuelModel`: surface fuel bed model (see [`anderson_fuel_model`](@ref)).
- `moisture_dead`: oven-dry dead fuel moisture fraction (scalar applied to 1h/10h/100h, or
  3-tuple/vector `(m_1h, m_10h, m_100h)`, e.g. `0.06` for 6%).
- `moisture_live`: oven-dry live fuel moisture fraction (scalar applied to herb & woody, or
  2-tuple/vector `(m_herb, m_woody)`, e.g. `1.0` for 100%).
- `wind_midflame::Real`: midflame wind speed in `m/s` (`>= 0`).
- `slope_deg::Real`: terrain slope angle in degrees (`-90 < slope_deg < 90`; negative
  downslopes contribute `φ_s = 0`).
- `wind_limit::Symbol`: `:none` (default, per Andrews et al. 2013 and R `Rothermel`),
  `:rothermel1972` (`U_eff <= 0.9 I_R`), or `:andrews2013` (`U_eff <= 96.8 I_R^(1/3)`).
"""
function rothermel_spread(fuel::FuelModel, moisture_dead, moisture_live,
                          wind_midflame::Real, slope_deg::Real;
                          wind_limit::Symbol=:none)
    md = _unpack_dead_moisture(moisture_dead)
    ml = _unpack_live_moisture(moisture_live)
    u = Float64(wind_midflame)
    (isfinite(u) && u >= 0.0) ||
        throw(FuelModelError(:wind_midflame, wind_midflame,
                             "wind_midflame must be finite and >= 0"))
    sl = Float64(slope_deg)
    (isfinite(sl) && -90.0 < sl < 90.0) ||
        throw(FuelModelError(:slope_deg, slope_deg,
                             "slope_deg must be finite and lie in (-90, 90)"))
    res, _, _ = _rothermel_core(fuel, md, ml, u, sl, wind_limit)
    return res
end

# ==============================================================================
# 3. Elliptical Fire Spread (Anderson 1983; Finney 1998)
# ==============================================================================

"""
    elliptical_fire_ros(R_head, U_eff, heading_rad, wind_dir_rad; max_lb=8.0) -> Float64

Directional surface fire spread rate (`m/min`) along ray angle `heading_rad` given headfire
spread rate `R_head`, effective midflame wind speed `U_eff` (`m/s`), and maximum-spread
direction `wind_dir_rad` (radians counter-clockwise from East, matching Cartesian grid
headings).

Uses the **Anderson (1983) / Finney (1998)** elliptical length-to-breadth relationship:

```math
\\mathrm{LB}(U) = \\min\\!\\bigl(\\mathrm{max\\_lb},\\;
0.936\\,e^{0.2566 U} + 0.461\\,e^{-0.1548 U} - 0.397\\bigr),
```

with focal ignition eccentricity ``e = \\sqrt{\\mathrm{LB}^2 - 1} / \\mathrm{LB}`` and polar
wavefront speed

```math
R(\\theta) = R_{\\mathrm{head}} \\frac{1 - e}{1 - e \\cos(\\text{heading} - \\text{wind\\_dir})}.
```

At `U_eff == 0`, `LB == 1`, `e == 0`, and spread is isotropic (`R == R_head`); downwind
(`θ == 0`) equals `R_head`; upwind (`θ == π`) equals `R_head / HB`.
"""
function elliptical_fire_ros(R_head::Real, U_eff::Real, heading_rad::Real,
                             wind_dir_rad::Real; max_lb::Real=8.0)
    rh = Float64(R_head)
    (isfinite(rh) && rh >= 0.0) ||
        throw(ArgumentError("R_head must be finite and >= 0, got $R_head"))
    u = Float64(U_eff)
    (isfinite(u) && u >= 0.0) ||
        throw(ArgumentError("U_eff must be finite and >= 0, got $U_eff"))
    mlb = Float64(max_lb)
    (isfinite(mlb) && mlb >= 1.0) ||
        throw(ArgumentError("max_lb must be finite and >= 1.0, got $max_lb"))
    rh == 0.0 && return 0.0
    u == 0.0 && return rh
    lb = clamp(0.936 * exp(0.2566 * u) + 0.461 * exp(-0.1548 * u) - 0.397, 1.0, mlb)
    ecc = sqrt(max(0.0, lb * lb - 1.0)) / lb
    theta = Float64(heading_rad) - Float64(wind_dir_rad)
    return rh * (1.0 - ecc) / (1.0 - ecc * cos(theta))
end

# ==============================================================================
# 4. FireLandscape & Spatial Wildfire Simulation (Finney 2002 MTT + Stochastic)
# ==============================================================================

"""
    FireLandscape(fuel_ids; elevation=zeros(size(fuel_ids)),
                  moisture_dead=0.06, moisture_live=1.0,
                  fuel_break=falses(size(fuel_ids)),
                  fuel_catalog=anderson_fuel_models(),
                  cell_size=30.0, dx=cell_size, dy=cell_size,
                  origin=(0.0, 0.0), crs=nothing)

Immutable 2D spatial wildfire domain implementing
`EcologicalInterfaces.AbstractSpatialDomain`.

Fields:
- `fuel_ids::Matrix{Int}`: `ny × nx` matrix of fuel model codes (`0` = non-burnable).
- `fuel_catalog::Dict{Int,FuelModel}`: mapping from positive fuel codes to [`FuelModel`](@ref)s.
- `elevation::Matrix{Float64}`: `ny × nx` elevation grid (`m`).
- `moisture_dead::Matrix{Float64}`: `ny × nx` dead fuel moisture fraction grid.
- `moisture_live::Matrix{Float64}`: `ny × nx` live fuel moisture fraction grid.
- `fuel_break::BitMatrix`: `ny × nx` non-burnable fuel-break / barrier mask.
- `dx::Float64`, `dy::Float64`: cell spacing (`m`, `> 0`).
- `origin::Tuple{Float64,Float64}`: `(xmin, ymin)` lower-left spatial origin.
- `crs::Union{Nothing,String}`: optional coordinate reference system identifier.

Grid orientation: row `1` is North, row `ny` is South, column `1` is West, column `nx` is East
(`EcologicalInterfaces.spatial_orientation` returns `:north_up`).
"""
struct FireLandscape <: EcologicalInterfaces.AbstractSpatialDomain
    fuel_ids::Matrix{Int}
    fuel_catalog::Dict{Int,FuelModel}
    elevation::Matrix{Float64}
    moisture_dead::Matrix{Float64}
    moisture_live::Matrix{Float64}
    fuel_break::BitMatrix
    dx::Float64
    dy::Float64
    origin::Tuple{Float64,Float64}
    crs::Union{Nothing,String}

    function FireLandscape(fuel_ids::AbstractMatrix{<:Integer};
                           elevation::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
                           moisture_dead::Union{Real,AbstractMatrix{<:Real}}=0.06,
                           moisture_live::Union{Real,AbstractMatrix{<:Real}}=1.0,
                           fuel_break::Union{Nothing,AbstractMatrix{Bool}}=nothing,
                           fuel_catalog::AbstractDict{<:Integer,FuelModel}=anderson_fuel_models(),
                           cell_size::Real=30.0,
                           dx::Real=cell_size,
                           dy::Real=cell_size,
                           origin::Tuple{<:Real,<:Real}=(0.0, 0.0),
                           crs::Union{Nothing,AbstractString}=nothing)
        ny, nx = size(fuel_ids)
        (ny >= 1 && nx >= 1) ||
            throw(FuelModelError(:fuel_ids, size(fuel_ids),
                                 "fuel_ids matrix must be non-empty"))
        fids = Matrix{Int}(undef, ny, nx)
        cat = Dict{Int,FuelModel}(Int(k) => v for (k, v) in pairs(fuel_catalog))
        fb = if fuel_break === nothing
            falses(ny, nx)
        else
            size(fuel_break) == (ny, nx) ||
                throw(FuelModelError(:fuel_break, size(fuel_break),
                                     "fuel_break size must match fuel_ids ($ny, $nx)"))
            BitMatrix(fuel_break)
        end
        @inbounds for c in 1:nx, r in 1:ny
            id = Int(fuel_ids[r, c])
            if id == 0
                fids[r, c] = 0
                fb[r, c] = true
            else
                haskey(cat, id) ||
                    throw(FuelModelError(:fuel_ids, id,
                                         "fuel code $id at ($r, $c) not found in fuel_catalog"))
                fids[r, c] = id
            end
        end
        elev = if elevation === nothing
            zeros(Float64, ny, nx)
        else
            size(elevation) == (ny, nx) ||
                throw(FuelModelError(:elevation, size(elevation),
                                     "elevation size must match fuel_ids ($ny, $nx)"))
            E = Matrix{Float64}(undef, ny, nx)
            @inbounds for i in eachindex(E)
                v = Float64(elevation[i])
                isfinite(v) ||
                    throw(FuelModelError(:elevation, v, "elevation entries must be finite"))
                E[i] = v
            end
            E
        end
        md = if moisture_dead isa Real
            v = Float64(moisture_dead)
            (isfinite(v) && v >= 0.0) ||
                throw(FuelModelError(:moisture_dead, v,
                                     "moisture_dead must be finite and >= 0"))
            fill(v, ny, nx)
        else
            size(moisture_dead) == (ny, nx) ||
                throw(FuelModelError(:moisture_dead, size(moisture_dead),
                                     "moisture_dead size must match fuel_ids ($ny, $nx)"))
            M = Matrix{Float64}(undef, ny, nx)
            @inbounds for i in eachindex(M)
                v = Float64(moisture_dead[i])
                (isfinite(v) && v >= 0.0) ||
                    throw(FuelModelError(:moisture_dead, v,
                                         "moisture_dead entries must be finite and >= 0"))
                M[i] = v
            end
            M
        end
        ml = if moisture_live isa Real
            v = Float64(moisture_live)
            (isfinite(v) && v >= 0.0) ||
                throw(FuelModelError(:moisture_live, v,
                                     "moisture_live must be finite and >= 0"))
            fill(v, ny, nx)
        else
            size(moisture_live) == (ny, nx) ||
                throw(FuelModelError(:moisture_live, size(moisture_live),
                                     "moisture_live size must match fuel_ids ($ny, $nx)"))
            M = Matrix{Float64}(undef, ny, nx)
            @inbounds for i in eachindex(M)
                v = Float64(moisture_live[i])
                (isfinite(v) && v >= 0.0) ||
                    throw(FuelModelError(:moisture_live, v,
                                         "moisture_live entries must be finite and >= 0"))
                M[i] = v
            end
            M
        end
        dx_f = Float64(dx)
        dy_f = Float64(dy)
        (isfinite(dx_f) && dx_f > 0.0) ||
            throw(FuelModelError(:dx, dx, "dx must be finite and positive"))
        (isfinite(dy_f) && dy_f > 0.0) ||
            throw(FuelModelError(:dy, dy, "dy must be finite and positive"))
        ox = Float64(origin[1])
        oy = Float64(origin[2])
        (isfinite(ox) && isfinite(oy)) ||
            throw(FuelModelError(:origin, origin, "origin coordinates must be finite"))
        crs_s = crs === nothing ? nothing : String(crs)
        return new(fids, cat, elev, md, ml, fb, dx_f, dy_f, (ox, oy), crs_s)
    end
end

Base.size(fl::FireLandscape) = size(fl.fuel_ids)
Base.size(fl::FireLandscape, d::Integer) = size(fl.fuel_ids, d)

EcologicalInterfaces.spatial_crs(fl::FireLandscape) = fl.crs
EcologicalInterfaces.spatial_resolution(fl::FireLandscape) = (; dx=fl.dx, dy=fl.dy)
function EcologicalInterfaces.spatial_extent(fl::FireLandscape)
    ny, nx = size(fl.fuel_ids)
    ox, oy = fl.origin
    return (; xmin=ox, xmax=ox + nx * fl.dx, ymin=oy, ymax=oy + ny * fl.dy)
end

EcologicalInterfaces.spatial_orientation(::FireLandscape) = :north_up

function Base.:(==)(a::FireLandscape, b::FireLandscape)
    return a.fuel_ids == b.fuel_ids && a.fuel_catalog == b.fuel_catalog &&
           a.elevation == b.elevation && a.moisture_dead == b.moisture_dead &&
           a.moisture_live == b.moisture_live && a.fuel_break == b.fuel_break &&
           a.dx == b.dx && a.dy == b.dy && a.origin == b.origin && a.crs == b.crs
end

"""
    coarsen_fire_landscape(landscape::FireLandscape, factor::Integer) -> FireLandscape

Aggregate a [`FireLandscape`](@ref) by an integer block factor `factor >= 1` using modal
fuel model selection (marking a coarse block as a fuel break only if all constituent fine
cells are fuel breaks) and arithmetic averaging of elevation and fuel moistures. Useful for
resolution-sensitivity certificates via `ResilienceCore.coarsening_bound`.
"""
function coarsen_fire_landscape(fl::FireLandscape, factor::Integer)
    f = Int(factor)
    f >= 1 || throw(ArgumentError("coarsen factor must be >= 1, got $factor"))
    f == 1 && return fl
    ny, nx = size(fl.fuel_ids)
    ny_c = cld(ny, f)
    nx_c = cld(nx, f)
    fids_c = zeros(Int, ny_c, nx_c)
    elev_c = zeros(Float64, ny_c, nx_c)
    md_c = zeros(Float64, ny_c, nx_c)
    ml_c = zeros(Float64, ny_c, nx_c)
    fb_c = falses(ny_c, nx_c)
    counts = Dict{Int,Int}()
    for cc in 1:nx_c, rc in 1:ny_c
        r1 = (rc - 1) * f + 1
        r2 = min(ny, rc * f)
        c1 = (cc - 1) * f + 1
        c2 = min(nx, cc * f)
        empty!(counts)
        s_elev = 0.0
        s_md = 0.0
        s_ml = 0.0
        n_tot = 0
        all_break = true
        for c in c1:c2, r in r1:r2
            n_tot += 1
            s_elev += fl.elevation[r, c]
            s_md += fl.moisture_dead[r, c]
            s_ml += fl.moisture_live[r, c]
            if !fl.fuel_break[r, c] && fl.fuel_ids[r, c] > 0
                all_break = false
                fid = fl.fuel_ids[r, c]
                counts[fid] = get(counts, fid, 0) + 1
            end
        end
        elev_c[rc, cc] = s_elev / n_tot
        md_c[rc, cc] = s_md / n_tot
        ml_c[rc, cc] = s_ml / n_tot
        if all_break || isempty(counts)
            fb_c[rc, cc] = true
            fids_c[rc, cc] = 0
        else
            best_id = 0
            best_cnt = -1
            for (k, v) in counts
                if v > best_cnt || (v == best_cnt && k < best_id)
                    best_id = k
                    best_cnt = v
                end
            end
            fids_c[rc, cc] = best_id
            fb_c[rc, cc] = false
        end
    end
    return FireLandscape(fids_c; elevation=elev_c, moisture_dead=md_c, moisture_live=ml_c,
                         fuel_break=fb_c, fuel_catalog=fl.fuel_catalog,
                         dx=fl.dx * f, dy=fl.dy * f, origin=fl.origin, crs=fl.crs)
end

"""
    FireArrivalResult

Immutable result returned by [`simulate_fire_arrival`](@ref) (Finney 2002 anisotropic
minimum-travel-time Dijkstra / Huygens fire-front solver).

Fields:
- `arrival_time::Matrix{Float64}`: minimum arrival time (`min`) at each cell (`Inf` if
  unburned within `max_time` or unreachable).
- `burned::BitMatrix`: cells with `arrival_time <= max_time`.
- `fireline_intensity::Matrix{Float64}`: Byram fireline intensity `I_B` (`kW/m`) along the
  winning fire front (`0.0` if unburned).
- `flame_length::Matrix{Float64}`: Byram flame length `L_f` (`m`, `0.0` if unburned).
- `ros_map::Matrix{Float64}`: local spread speed (`m/min`) along the arrival ray.
- `burn_severity::Matrix{Float64}`: dimensionless burn severity in `[0, 1]` computed as
  `1 - exp(-I_B / 1000)` on burned cells (`0.0` unburned).
- `ignitions::Vector{Tuple{Int,Int}}`: ignition `(row, col)` coordinates.
- `max_time::Float64`: maximum simulation duration (`min`).
- `dx::Float64`, `dy::Float64`: raster cell spacing (`m`).
- `burned_area::Float64`: total burned area (`m^2`).
- `perimeter::Float64`: external perimeter of the burned region (`m`).
- `mean_intensity::Float64`: mean Byram fireline intensity across burned cells (`kW/m`).
- `max_intensity::Float64`: maximum Byram fireline intensity across burned cells (`kW/m`).

Implements `EcologicalInterfaces.spatial_orientation` (always `:north_up`, matching
[`FireLandscape`](@ref)).
"""
struct FireArrivalResult
    arrival_time::Matrix{Float64}
    burned::BitMatrix
    fireline_intensity::Matrix{Float64}
    flame_length::Matrix{Float64}
    ros_map::Matrix{Float64}
    burn_severity::Matrix{Float64}
    ignitions::Vector{Tuple{Int,Int}}
    max_time::Float64
    dx::Float64
    dy::Float64
    burned_area::Float64
    perimeter::Float64
    mean_intensity::Float64
    max_intensity::Float64
end

EcologicalInterfaces.spatial_orientation(::FireArrivalResult) = :north_up

# Horn (1981) local elevation gradient (dz/dx, dz/dy) with replicated borders for fire slope
function _local_gradient_horn(Z::Matrix{Float64}, dx::Float64, dy::Float64)
    ny, nx = size(Z)
    dzdx = Matrix{Float64}(undef, ny, nx)
    dzdy = Matrix{Float64}(undef, ny, nx)
    inv8x = 1.0 / (8.0 * dx)
    inv8y = 1.0 / (8.0 * dy)
    @inbounds for c in 1:nx
        cm = c > 1 ? c - 1 : 1
        cp = c < nx ? c + 1 : nx
        for r in 1:ny
            rm = r > 1 ? r - 1 : 1
            rp = r < ny ? r + 1 : ny
            a = Z[rm, cm]
            b = Z[rm, c]
            cc = Z[rm, cp]
            d = Z[r, cm]
            f = Z[r, cp]
            g = Z[rp, cm]
            h = Z[rp, c]
            ii = Z[rp, cp]
            dzdx[r, c] = ((cc + 2.0 * f + ii) - (a + 2.0 * d + g)) * inv8x
            dzdy[r, c] = ((a + 2.0 * b + cc) - (g + 2.0 * h + ii)) * inv8y
        end
    end
    return dzdx, dzdy
end

# 8-neighbor and 16-neighbor (Finney 2002 knight's-move) stencils
const _OFFSETS_8 = ((0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0), (1, 1))
const _OFFSETS_16 = ((0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0), (1, 1),
                     (-1, 2), (-2, 1), (-2, -1), (-1, -2), (1, -2), (2, -1), (2, 1), (1, 2))

@inline function _knight_blocked(fb::BitMatrix, r::Int, c::Int, dr::Int, dc::Int)
    if abs(dr) == 2
        rmid = r + div(dr, 2)
        return fb[rmid, c] || fb[rmid, c + dc]
    elseif abs(dc) == 2
        cmid = c + div(dc, 2)
        return fb[r, cmid] || fb[r + dr, cmid]
    end
    return false
end

"""
    simulate_fire_arrival(landscape::FireLandscape, ignitions;
                          wind_speed=5.0, wind_dir=0.0,
                          moisture_dead=nothing, moisture_live=nothing,
                          max_time=Inf, directions=8,
                          wind_limit=:none, max_lb=8.0) -> FireArrivalResult

Exact anisotropic minimum-travel-time (MTT) Dijkstra / Huygens surface wildfire arrival-time
solver (**Finney 2002**) coupling **Rothermel (1972)** surface spread physics with
**Anderson (1983) / Finney (1998)** elliptical wind-and-slope spread geometry.

Arguments:
- `landscape::FireLandscape`: fuel, elevation, moisture, and fuel-break raster domain.
- `ignitions`: one ignition cell `(row, col)` or linear index, or a vector of ignition cells.
- `wind_speed::Real`: midflame wind speed (`m/s`, `>= 0`).
- `wind_dir::Real`: direction toward which the wind blows (radians counter-clockwise from
  East: `0` = East, `π/2` = North, `π` = West, `3π/2` = South).
- `moisture_dead`, `moisture_live`: optional scalar or matrix overrides of the landscape's
  default dead and live fuel moistures.
- `max_time::Real`: maximum fire spread horizon (`min`, `> 0`; default `Inf`).
- `directions::Int`: neighbor stencil size (`8` or `16`; `16` adds Finney 2002 knight's
  moves while strictly respecting 1-cell fuel breaks along intermediate traversed cells).
- `wind_limit::Symbol`: Rothermel wind limit mode (`:none`, `:rothermel1972`, `:andrews2013`).
- `max_lb::Real`: upper clamp on elliptical length-to-breadth ratio (default `8.0`).
"""
function simulate_fire_arrival(landscape::FireLandscape, ignitions;
                               wind_speed::Real=5.0,
                               wind_dir::Real=0.0,
                               moisture_dead::Union{Nothing,Real,AbstractMatrix{<:Real}}=nothing,
                               moisture_live::Union{Nothing,Real,AbstractMatrix{<:Real}}=nothing,
                               max_time::Real=Inf,
                               directions::Int=8,
                               wind_limit::Symbol=:none,
                               max_lb::Real=8.0)
    ny, nx = size(landscape.fuel_ids)
    N = ny * nx
    u_wind = Float64(wind_speed)
    (isfinite(u_wind) && u_wind >= 0.0) ||
        throw(FuelModelError(:wind_speed, wind_speed, "wind_speed must be finite and >= 0"))
    wdir = Float64(wind_dir)
    isfinite(wdir) || throw(FuelModelError(:wind_dir, wind_dir, "wind_dir must be finite"))
    mt = Float64(max_time)
    (!isnan(mt) && mt >= 0.0) ||
        throw(ArgumentError("max_time must be nonnegative (or Inf), got $max_time"))
    directions in (8, 16) ||
        throw(ArgumentError("directions must be 8 or 16, got $directions"))

    # Resolve ignition coordinates
    ign_list = if ignitions isa Tuple{Integer,Integer} || ignitions isa Integer ||
                  ignitions isa CartesianIndex{2}
        Tuple{Int,Int}[_resolve_cell_coord(ignitions, ny, nx, :ignitions)]
    else
        out = Tuple{Int,Int}[]
        for item in ignitions
            push!(out, _resolve_cell_coord(item, ny, nx, :ignitions))
        end
        out
    end
    isempty(ign_list) &&
        throw(FuelModelError(:ignitions, ignitions,
                             "at least one ignition cell is required"))

    md_mat = if moisture_dead === nothing
        landscape.moisture_dead
    elseif moisture_dead isa Real
        v = Float64(moisture_dead)
        (isfinite(v) && v >= 0.0) ||
            throw(FuelModelError(:moisture_dead, v,
                                 "moisture_dead must be finite and >= 0"))
        fill(v, ny, nx)
    else
        size(moisture_dead) == (ny, nx) ||
            throw(FuelModelError(:moisture_dead, size(moisture_dead),
                                 "moisture_dead size must match landscape ($ny, $nx)"))
        Float64.(moisture_dead)
    end
    ml_mat = if moisture_live === nothing
        landscape.moisture_live
    elseif moisture_live isa Real
        v = Float64(moisture_live)
        (isfinite(v) && v >= 0.0) ||
            throw(FuelModelError(:moisture_live, v,
                                 "moisture_live must be finite and >= 0"))
        fill(v, ny, nx)
    else
        size(moisture_live) == (ny, nx) ||
            throw(FuelModelError(:moisture_live, size(moisture_live),
                                 "moisture_live size must match landscape ($ny, $nx)"))
        Float64.(moisture_live)
    end

    # Precompute local headfire vector parameters at each burnable cell (Rothermel 1983 /
    # Finney 1998 wind + slope vector addition)
    dzdx, dzdy = _local_gradient_horn(landscape.elevation, landscape.dx, landscape.dy)
    r_max_cell = zeros(Float64, ny, nx)
    u_eff_cell = zeros(Float64, ny, nx)
    dir_max_cell = zeros(Float64, ny, nx)
    hpa_cell = zeros(Float64, ny, nx)
    wx_unit = cos(wdir)
    wy_unit = sin(wdir)

    for c in 1:nx, r in 1:ny
        (landscape.fuel_break[r, c] || landscape.fuel_ids[r, c] == 0) && continue
        fuel = landscape.fuel_catalog[landscape.fuel_ids[r, c]]
        gx = dzdx[r, c]
        gy = dzdy[r, c]
        grad = hypot(gx, gy)
        slope_deg = grad > 0.0 ? atand(grad) : 0.0
        res, wind_coeff, B_w = _rothermel_core(fuel,
                                               (md_mat[r, c], md_mat[r, c], md_mat[r, c]),
                                               (ml_mat[r, c], ml_mat[r, c]),
                                               u_wind, slope_deg, wind_limit)
        res.ros <= 0.0 && continue
        r0 = res.ros / (1.0 + res.wind_factor + res.slope_factor)
        # Vector sum of wind factor (along wind_dir) and slope factor (along upslope grad)
        sx_unit = grad > 0.0 ? (gx / grad) : 0.0
        sy_unit = grad > 0.0 ? (gy / grad) : 0.0
        phi_x = res.wind_factor * wx_unit + res.slope_factor * sx_unit
        phi_y = res.wind_factor * wy_unit + res.slope_factor * sy_unit
        phi_eff = hypot(phi_x, phi_y)
        r_max_cell[r, c] = r0 * (1.0 + phi_eff)
        dir_max_cell[r, c] = phi_eff > 0.0 ? atan(phi_y, phi_x) : wdir
        # Invert wind factor to obtain equivalent effective wind speed (m/s)
        u_eff_ftmin = (phi_eff > 0.0 && wind_coeff > 0.0) ?
                      ((phi_eff / wind_coeff)^(1.0 / B_w)) : 0.0
        u_eff_cell[r, c] = u_eff_ftmin / _MS_TO_FT_MIN
        hpa_cell[r, c] = res.heat_per_unit_area
    end

    # Precompute stencil distances and headings
    offsets = directions == 8 ? _OFFSETS_8 : _OFFSETS_16
    n_off = length(offsets)
    step_dist = Vector{Float64}(undef, n_off)
    step_head = Vector{Float64}(undef, n_off)
    for k in 1:n_off
        dr, dc = offsets[k]
        dx_s = dc * landscape.dx
        dy_s = -dr * landscape.dy   # row 1 is North, so dr < 0 is +y (North)
        step_dist[k] = hypot(dx_s, dy_s)
        step_head[k] = atan(dy_s, dx_s)
    end

    # Exact Dijkstra minimum-travel-time solver using type-stable binary min-heap
    arrival = fill(Inf, ny, nx)
    ros_arr = zeros(Float64, ny, nx)
    intensity = zeros(Float64, ny, nx)
    flame = zeros(Float64, ny, nx)
    visited = falses(ny, nx)
    heap = _MinHeap{Float64,Int}()
    lin = LinearIndices((ny, nx))
    cart = CartesianIndices((ny, nx))

    for (r, c) in ign_list
        (landscape.fuel_break[r, c] || landscape.fuel_ids[r, c] == 0) && continue
        r_max_cell[r, c] > 0.0 || continue
        if 0.0 < arrival[r, c]
            arrival[r, c] = 0.0
            ros_arr[r, c] = r_max_cell[r, c]
            ib = hpa_cell[r, c] * (r_max_cell[r, c] / 60.0)
            intensity[r, c] = ib
            flame[r, c] = ib > 0.0 ? 0.0775 * (ib^0.46) : 0.0
            _heap_push!(heap, 0.0, lin[r, c])
        end
    end

    fb = landscape.fuel_break
    while !isempty(heap)
        t_u, u_idx = _heap_pop!(heap)
        t_u > mt && break
        cu = cart[u_idx]
        ru, cu_col = cu[1], cu[2]
        visited[ru, cu_col] && continue
        visited[ru, cu_col] = true
        rmax_u = r_max_cell[ru, cu_col]
        rmax_u > 0.0 || continue
        ueff_u = u_eff_cell[ru, cu_col]
        dmax_u = dir_max_cell[ru, cu_col]

        for k in 1:n_off
            dr, dc = offsets[k]
            rv = ru + dr
            cv = cu_col + dc
            (1 <= rv <= ny && 1 <= cv <= nx) || continue
            visited[rv, cv] && continue
            (fb[rv, cv] || landscape.fuel_ids[rv, cv] == 0) && continue
            directions == 16 && _knight_blocked(fb, ru, cu_col, dr, dc) && continue
            rmax_v = r_max_cell[rv, cv]
            rmax_v > 0.0 || continue

            hd = step_head[k]
            rv_u = elliptical_fire_ros(rmax_u, ueff_u, hd, dmax_u; max_lb=max_lb)
            rv_v = elliptical_fire_ros(rmax_v, u_eff_cell[rv, cv], hd,
                                       dir_max_cell[rv, cv]; max_lb=max_lb)
            (rv_u > 0.0 && rv_v > 0.0) || continue

            half_d = 0.5 * step_dist[k]
            dt_step = half_d / rv_u + half_d / rv_v
            t_cand = t_u + dt_step
            if t_cand <= mt && t_cand < arrival[rv, cv]
                arrival[rv, cv] = t_cand
                ros_arr[rv, cv] = rv_v
                ib = hpa_cell[rv, cv] * (rv_v / 60.0)
                intensity[rv, cv] = ib
                flame[rv, cv] = ib > 0.0 ? 0.0775 * (ib^0.46) : 0.0
                _heap_push!(heap, t_cand, lin[rv, cv])
            end
        end
    end

    burned = BitMatrix(undef, ny, nx)
    severity = zeros(Float64, ny, nx)
    n_burned = 0
    sum_ib = 0.0
    max_ib = 0.0
    @inbounds for i in eachindex(burned)
        b = isfinite(arrival[i]) && arrival[i] <= mt
        burned[i] = b
        if b
            n_burned += 1
            ib = intensity[i]
            sum_ib += ib
            ib > max_ib && (max_ib = ib)
            severity[i] = 1.0 - exp(-ib / 1000.0)
        end
    end
    burned_area = n_burned * landscape.dx * landscape.dy
    perim = _mask_perimeter(burned, landscape.dx, landscape.dy)
    mean_ib = n_burned > 0 ? (sum_ib / n_burned) : 0.0

    return FireArrivalResult(arrival, burned, intensity, flame, ros_arr, severity, ign_list,
                             mt, landscape.dx, landscape.dy, burned_area, perim, mean_ib,
                             max_ib)
end

"""
    StochasticFireResult

Immutable result returned by [`simulate_stochastic_fire`](@ref).

Fields:
- `burned::BitMatrix`: cells burned by the end of the simulation.
- `burn_step::Matrix{Int}`: time step at which each cell ignited (`0` if unburned).
- `n_spotted::Int`: number of cells newly ignited via long-distance ember spotting.
- `burned_area::Float64`: total burned area (`m^2`).
- `perimeter::Float64`: external perimeter of the burned region (`m`).
- `ignitions::Vector{Tuple{Int,Int}}`: initial ignition `(row, col)` coordinates.
"""
struct StochasticFireResult
    burned::BitMatrix
    burn_step::Matrix{Int}
    n_spotted::Int
    burned_area::Float64
    perimeter::Float64
    ignitions::Vector{Tuple{Int,Int}}
end

"""
    simulate_stochastic_fire(landscape::FireLandscape, ignitions;
                             wind_speed=5.0, wind_dir=0.0, max_steps=100,
                             base_prob=0.35, wind_bias=0.15, slope_bias=0.4,
                             spot_prob=0.0, spot_mean_dist=3.0,
                             rng=Random.Xoshiro(1)) -> StochasticFireResult

Seeded cellular percolation wildfire simulation with wind/slope directional spread bias,
Rothermel fuel-flammability scaling, and optional downwind ember spotting.

All randomness is drawn deterministically from `rng` (default `Random.Xoshiro(1)`).
"""
function simulate_stochastic_fire(landscape::FireLandscape, ignitions;
                                  wind_speed::Real=5.0,
                                  wind_dir::Real=0.0,
                                  max_steps::Integer=100,
                                  base_prob::Real=0.35,
                                  wind_bias::Real=0.15,
                                  slope_bias::Real=0.4,
                                  spot_prob::Real=0.0,
                                  spot_mean_dist::Real=3.0,
                                  rng::AbstractRNG=Xoshiro(1))
    ny, nx = size(landscape.fuel_ids)
    u_wind = Float64(wind_speed)
    (isfinite(u_wind) && u_wind >= 0.0) ||
        throw(FuelModelError(:wind_speed, wind_speed, "wind_speed must be finite and >= 0"))
    wdir = Float64(wind_dir)
    isfinite(wdir) || throw(FuelModelError(:wind_dir, wind_dir, "wind_dir must be finite"))
    msteps = Int(max_steps)
    msteps >= 0 || throw(ArgumentError("max_steps must be >= 0, got $max_steps"))
    bp = Float64(base_prob)
    (isfinite(bp) && 0.0 <= bp <= 1.0) ||
        throw(ArgumentError("base_prob must lie in [0, 1], got $base_prob"))
    wb = Float64(wind_bias)
    sb = Float64(slope_bias)
    sp = Float64(spot_prob)
    (isfinite(sp) && 0.0 <= sp <= 1.0) ||
        throw(ArgumentError("spot_prob must lie in [0, 1], got $spot_prob"))
    smd = Float64(spot_mean_dist)
    (isfinite(smd) && smd > 0.0) ||
        throw(ArgumentError("spot_mean_dist must be finite and > 0, got $spot_mean_dist"))

    ign_list = if ignitions isa Tuple{Integer,Integer} || ignitions isa Integer ||
                  ignitions isa CartesianIndex{2}
        Tuple{Int,Int}[_resolve_cell_coord(ignitions, ny, nx, :ignitions)]
    else
        out = Tuple{Int,Int}[]
        for item in ignitions
            push!(out, _resolve_cell_coord(item, ny, nx, :ignitions))
        end
        out
    end
    isempty(ign_list) &&
        throw(FuelModelError(:ignitions, ignitions,
                             "at least one ignition cell is required"))

    # Fuel flammability factor per cell from Rothermel zero-wind base ROS (scaled to [0, 2])
    flam = zeros(Float64, ny, nx)
    for c in 1:nx, r in 1:ny
        (landscape.fuel_break[r, c] || landscape.fuel_ids[r, c] == 0) && continue
        fuel = landscape.fuel_catalog[landscape.fuel_ids[r, c]]
        r_base = rothermel_spread(fuel, landscape.moisture_dead[r, c],
                                  landscape.moisture_live[r, c], 0.0, 0.0).ros
        flam[r, c] = clamp(r_base / (r_base + 1.0) * 2.0, 0.0, 2.0)
    end

    burned = falses(ny, nx)
    burn_step = zeros(Int, ny, nx)
    active = Tuple{Int,Int}[]
    for (r, c) in ign_list
        (landscape.fuel_break[r, c] || landscape.fuel_ids[r, c] == 0) && continue
        if !burned[r, c] && flam[r, c] > 0.0
            burned[r, c] = true
            burn_step[r, c] = 1
            push!(active, (r, c))
        end
    end

    n_spotted = 0
    wx = cos(wdir)
    wy = sin(wdir)
    spot_dist_law = Distributions.Exponential(smd)

    for step in 2:(msteps + 1)
        isempty(active) && break
        next_active = Tuple{Int,Int}[]
        for (ru, cu) in active
            zu = landscape.elevation[ru, cu]
            for (dr, dc) in _OFFSETS_8
                rv = ru + dr
                cv = cu + dc
                (1 <= rv <= ny && 1 <= cv <= nx) || continue
                burned[rv, cv] && continue
                (landscape.fuel_break[rv, cv] || landscape.fuel_ids[rv, cv] == 0) &&
                    continue
                fv = flam[rv, cv]
                fv > 0.0 || continue
                dx_s = dc * landscape.dx
                dy_s = -dr * landscape.dy
                dist_s = hypot(dx_s, dy_s)
                cos_w = (dx_s * wx + dy_s * wy) / dist_s
                slope_tan = (landscape.elevation[rv, cv] - zu) / dist_s
                # Scale diagonal spread slightly by 1 / sqrt(2) for grid isotropy
                geom = (dr != 0 && dc != 0) ? 0.7071067811865476 : 1.0
                p = bp * geom * fv * exp(wb * u_wind * cos_w + sb * slope_tan)
                if rand(rng) < clamp(p, 0.0, 1.0)
                    burned[rv, cv] = true
                    burn_step[rv, cv] = step
                    push!(next_active, (rv, cv))
                end
            end
            # Downwind ember spotting
            if sp > 0.0 && rand(rng) < sp
                d_cells = 1.0 + rand(rng, spot_dist_law)
                ang = wdir + 0.35 * randn(rng)
                rv = round(Int, ru - d_cells * sin(ang))
                cv = round(Int, cu + d_cells * cos(ang))
                if 1 <= rv <= ny && 1 <= cv <= nx && !burned[rv, cv] &&
                   !landscape.fuel_break[rv, cv] && landscape.fuel_ids[rv, cv] > 0 &&
                   flam[rv, cv] > 0.0
                    burned[rv, cv] = true
                    burn_step[rv, cv] = step
                    n_spotted += 1
                    push!(next_active, (rv, cv))
                end
            end
        end
        active = next_active
    end

    burned_area = count(burned) * landscape.dx * landscape.dy
    perim = _mask_perimeter(burned, landscape.dx, landscape.dy)
    return StochasticFireResult(burned, burn_step, n_spotted, burned_area, perim, ign_list)
end

# ==============================================================================
# 5. Fuel-Break & Prescribed-Burn Landscape Interventions
# ==============================================================================

"""
    apply_fuel_break(landscape::FireLandscape, mask_or_cells) -> FireLandscape

Return a new immutable [`FireLandscape`](@ref) with non-burnable fuel breaks installed at
the specified boolean mask or collection of cells (`(row, col)` tuples, `CartesianIndex{2}`,
or linear indices). Adding fuel breaks monotonically increases or preserves fire arrival
times everywhere and never increases burned area.
"""
function apply_fuel_break(landscape::FireLandscape, mask_or_cells)
    ny, nx = size(landscape.fuel_ids)
    bm = _resolve_cell_mask(mask_or_cells, ny, nx,
                            msg -> FuelModelError(:fuel_break, mask_or_cells, msg))
    new_fb = landscape.fuel_break .| bm
    new_fids = copy(landscape.fuel_ids)
    @inbounds for i in eachindex(new_fids)
        new_fb[i] && (new_fids[i] = 0)
    end
    return FireLandscape(new_fids; elevation=landscape.elevation,
                         moisture_dead=landscape.moisture_dead,
                         moisture_live=landscape.moisture_live,
                         fuel_break=new_fb, fuel_catalog=landscape.fuel_catalog,
                         dx=landscape.dx, dy=landscape.dy, origin=landscape.origin,
                         crs=landscape.crs)
end

"""
    apply_prescribed_burn(landscape::FireLandscape, mask_or_cells;
                          fuel_id=nothing, target_fuel=nothing,
                          load_multiplier=0.4, depth_multiplier=load_multiplier) -> FireLandscape

Return a new immutable [`FireLandscape`](@ref) with prescribed-burn fuel reduction applied
to the specified `mask_or_cells`.

Two treatment modes are supported:
1. **Proportional fuel-bed reduction** (default, when `fuel_id === nothing` and
   `target_fuel === nothing`): scales every fuel class load by `load_multiplier ∈ (0, 1]`
   and fuel bed depth by `depth_multiplier` (default `= load_multiplier`). Scaling load and
   depth proportionally preserves bulk density `ρ_b` and packing ratio `β`, guaranteeing exact
   monotone reduction of Rothermel reaction intensity (`I'_R = c I_R`) and rate of spread
   (`R' <= c R`) across every fuel model.
2. **Fuel-model replacement**: pass `fuel_id` (an existing code in `landscape.fuel_catalog`
   or Anderson code `1..13`) or a custom `target_fuel::FuelModel` to reclassify treated
   cells directly.
"""
function apply_prescribed_burn(landscape::FireLandscape, mask_or_cells;
                               fuel_id::Union{Nothing,Integer}=nothing,
                               target_fuel::Union{Nothing,FuelModel}=nothing,
                               load_multiplier::Real=0.4,
                               depth_multiplier::Real=load_multiplier)
    ny, nx = size(landscape.fuel_ids)
    bm = _resolve_cell_mask(mask_or_cells, ny, nx,
                            msg -> FuelModelError(:prescribed_burn, mask_or_cells, msg))
    new_fids = copy(landscape.fuel_ids)
    new_cat = copy(landscape.fuel_catalog)

    if target_fuel !== nothing
        next_code = isempty(new_cat) ? 100 : max(100, maximum(keys(new_cat)) + 1)
        new_cat[next_code] = target_fuel
        @inbounds for i in eachindex(new_fids)
            if bm[i] && !landscape.fuel_break[i] && new_fids[i] > 0
                new_fids[i] = next_code
            end
        end
    elseif fuel_id !== nothing
        fid = Int(fuel_id)
        if !haskey(new_cat, fid)
            (1 <= fid <= 13) ||
                throw(FuelModelError(:fuel_id, fuel_id,
                                     "fuel_id $fid not in fuel_catalog and not an Anderson model 1..13"))
            new_cat[fid] = anderson_fuel_model(fid)
        end
        @inbounds for i in eachindex(new_fids)
            if bm[i] && !landscape.fuel_break[i] && new_fids[i] > 0
                new_fids[i] = fid
            end
        end
    else
        lm = Float64(load_multiplier)
        dm = Float64(depth_multiplier)
        (isfinite(lm) && 0.0 < lm <= 1.0) ||
            throw(FuelModelError(:load_multiplier, load_multiplier,
                                 "load_multiplier must lie in (0, 1]"))
        (isfinite(dm) && 0.0 < dm <= 1.0) ||
            throw(FuelModelError(:depth_multiplier, depth_multiplier,
                                 "depth_multiplier must lie in (0, 1]"))
        remap = Dict{Int,Int}()
        next_code = isempty(new_cat) ? 100 : max(100, maximum(keys(new_cat)) + 1)
        @inbounds for i in eachindex(new_fids)
            (bm[i] && !landscape.fuel_break[i] && new_fids[i] > 0) || continue
            old_id = new_fids[i]
            if !haskey(remap, old_id)
                base = new_cat[old_id]
                treated = FuelModel(; name=Symbol(base.name, :_treated),
                                    code=next_code,
                                    load_1h=base.load_1h * lm,
                                    load_10h=base.load_10h * lm,
                                    load_100h=base.load_100h * lm,
                                    load_live_herb=base.load_live_herb * lm,
                                    load_live_woody=base.load_live_woody * lm,
                                    sav_1h=base.sav_1h,
                                    sav_10h=base.sav_10h,
                                    sav_100h=base.sav_100h,
                                    sav_live_herb=base.sav_live_herb,
                                    sav_live_woody=base.sav_live_woody,
                                    depth=base.depth * dm,
                                    moisture_extinction=base.moisture_extinction,
                                    heat_content=base.heat_content,
                                    particle_density=base.particle_density,
                                    mineral_total=base.mineral_total,
                                    mineral_effective=base.mineral_effective)
                new_cat[next_code] = treated
                remap[old_id] = next_code
                next_code += 1
            end
            new_fids[i] = remap[old_id]
        end
    end

    return FireLandscape(new_fids; elevation=landscape.elevation,
                         moisture_dead=landscape.moisture_dead,
                         moisture_live=landscape.moisture_live,
                         fuel_break=landscape.fuel_break, fuel_catalog=new_cat,
                         dx=landscape.dx, dy=landscape.dy, origin=landscape.origin,
                         crs=landscape.crs)
end

# ==============================================================================
# 6. Weibull Fire-Return-Interval MLE (Johnson & Gutsell 1994)
# ==============================================================================

"""
    WeibullFireRegime

Immutable maximum-likelihood Weibull fire-return-interval model (**Johnson & Gutsell 1994**,
*Advances in Ecological Research* 25:239–287), parameterised with survival function
`S(t) = exp(-(t / scale)^shape)` and hazard rate `h(t) = (shape / scale) * (t / scale)^(shape - 1)`.

Fields:
- `shape::Float64`: Weibull shape parameter `c > 0` (`c = 1` constant exponential hazard;
  `c > 1` fuel-age-increasing flammability).
- `scale::Float64`: Weibull scale / fire-cycle parameter `b > 0` (time until `1 - e^-1 ≈ 63.2%`
  cumulative burn probability).
- `mean_interval::Float64`: expected fire-return interval `b * Γ(1 + 1/c)`.
- `median_interval::Float64`: median fire-return interval `b * (ln 2)^(1/c)`.
- `loglik::Float64`: maximised log-likelihood.
- `n_obs::Int`: number of uncensored fire intervals.
- `n_censored::Int`: number of right-censored stand-age observations.
"""
struct WeibullFireRegime
    shape::Float64
    scale::Float64
    mean_interval::Float64
    median_interval::Float64
    loglik::Float64
    n_obs::Int
    n_censored::Int
end

"""
    fit_fire_regime_weibull(intervals; censored=nothing, max_iter=100, tol=1e-12) -> WeibullFireRegime

Fit a Weibull fire-return-interval distribution (**Johnson & Gutsell 1994**) by exact
profile-likelihood Newton–Raphson maximum likelihood estimation.

Arguments:
- `intervals::AbstractVector{<:Real}`: strictly positive fire-return intervals (or stand
  ages for right-censored observations).
- `censored::Union{Nothing,AbstractVector{Bool}}`: optional boolean vector (`true` for
  right-censored observations, `false` for complete fire intervals). Requires at least two
  uncensored observations with non-constant values.
"""
function fit_fire_regime_weibull(intervals::AbstractVector{<:Real};
                                 censored::Union{Nothing,AbstractVector{Bool}}=nothing,
                                 max_iter::Int=100,
                                 tol::Real=1e-12)
    n = length(intervals)
    n >= 2 ||
        throw(ArgumentError("fit_fire_regime_weibull requires at least 2 observations"))
    t = Vector{Float64}(undef, n)
    logt = Vector{Float64}(undef, n)
    for i in 1:n
        v = Float64(intervals[i])
        (isfinite(v) && v > 0.0) ||
            throw(ArgumentError("all fire intervals must be finite and strictly positive, got $(intervals[i])"))
        t[i] = v
        logt[i] = log(v)
    end
    cens = if censored === nothing
        falses(n)
    else
        length(censored) == n ||
            throw(ArgumentError("censored length $(length(censored)) != $n intervals"))
        BitVector(censored)
    end
    n_cens = count(cens)
    n_obs = n - n_cens
    n_obs >= 2 ||
        throw(ArgumentError("fit_fire_regime_weibull requires at least 2 uncensored observations, got $n_obs"))

    # Mean log(t) over uncensored observations
    mean_log_obs = 0.0
    obs_min = Inf
    obs_max = -Inf
    for i in 1:n
        if !cens[i]
            mean_log_obs += logt[i]
            t[i] < obs_min && (obs_min = t[i])
            t[i] > obs_max && (obs_max = t[i])
        end
    end
    mean_log_obs /= n_obs
    obs_max > obs_min ||
        throw(ArgumentError("uncensored fire intervals must not all be identical"))

    # Method-of-moments initial guess for shape c (via log-variance: Var(log T) = pi^2 / (6 c^2))
    var_log = 0.0
    for i in 1:n
        if !cens[i]
            d = logt[i] - mean_log_obs
            var_log += d * d
        end
    end
    var_log /= n_obs
    c = clamp(pi / sqrt(max(1e-8, 6.0 * var_log)), 0.1, 50.0)

    # Profile-likelihood score equation:
    #   g(c) = (sum_i t_i^c log t_i) / (sum_i t_i^c) - 1/c - mean_log_obs = 0
    # Shift log(t_i) by max(logt) for overflow-free evaluation at large c.
    lmax = maximum(logt)
    tol_f = Float64(tol)
    for _ in 1:max_iter
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        @inbounds for i in 1:n
            li = logt[i]
            w = exp(c * (li - lmax))
            s0 += w
            s1 += w * li
            s2 += w * li * li
        end
        r1 = s1 / s0
        r2 = s2 / s0
        g = r1 - 1.0 / c - mean_log_obs
        abs(g) <= tol_f && break
        gp = (r2 - r1 * r1) + 1.0 / (c * c)
        step = g / gp
        c_new = c - step
        # Guard positivity via damped step if needed
        if c_new <= 0.0 || !isfinite(c_new)
            c_new = 0.5 * c
        end
        if abs(c_new - c) <= tol_f * max(1.0, c)
            c = c_new
            break
        end
        c = c_new
    end

    # Closed-form scale b = ((1 / n_obs) * sum_i t_i^c)^(1/c)
    s0_scaled = 0.0
    @inbounds for i in 1:n
        s0_scaled += exp(c * (logt[i] - lmax))
    end
    log_b = lmax + (log(s0_scaled) - log(n_obs)) / c
    b = exp(log_b)

    # Exact log-likelihood (uncensored density + right-censored survival)
    ll = 0.0
    @inbounds for i in 1:n
        z = (t[i] / b)^c
        if cens[i]
            ll -= z
        else
            ll += log(c) - log_b + (c - 1.0) * (logt[i] - log_b) - z
        end
    end

    mean_int = b * SpecialFunctions.gamma(1.0 + 1.0 / c)
    med_int = b * (log(2.0)^(1.0 / c))
    return WeibullFireRegime(c, b, mean_int, med_int, ll, n_obs, n_cens)
end

"""
    fire_hazard(regime::WeibullFireRegime, t::Real) -> Float64

Instantaneous fire hazard rate `h(t) = (c / b) * (t / b)^(c - 1)` at stand age `t >= 0`.
"""
function fire_hazard(regime::WeibullFireRegime, t::Real)
    tf = Float64(t)
    (isfinite(tf) && tf >= 0.0) ||
        throw(ArgumentError("stand age t must be finite and >= 0, got $t"))
    c, b = regime.shape, regime.scale
    if tf == 0.0
        return c == 1.0 ? (1.0 / b) : (c > 1.0 ? 0.0 : Inf)
    end
    return (c / b) * ((tf / b)^(c - 1.0))
end

"""
    fire_survival(regime::WeibullFireRegime, t::Real) -> Float64

Probability that a stand survives fire-free to age `t >= 0`: `S(t) = exp(-(t / b)^c)`.
"""
function fire_survival(regime::WeibullFireRegime, t::Real)
    tf = Float64(t)
    (isfinite(tf) && tf >= 0.0) ||
        throw(ArgumentError("stand age t must be finite and >= 0, got $t"))
    return exp(-((tf / regime.scale)^regime.shape))
end

"""
    fire_burn_probability(regime::WeibullFireRegime, horizon::Real; age::Real=0.0) -> Float64

Conditional probability that a stand currently of fire-free age `age >= 0` experiences at
least one fire within the next `horizon >= 0` time units:
`1 - S(age + horizon) / S(age)`.
"""
function fire_burn_probability(regime::WeibullFireRegime, horizon::Real; age::Real=0.0)
    hf = Float64(horizon)
    af = Float64(age)
    (isfinite(hf) && hf >= 0.0) ||
        throw(ArgumentError("horizon must be finite and >= 0, got $horizon"))
    (isfinite(af) && af >= 0.0) ||
        throw(ArgumentError("age must be finite and >= 0, got $age"))
    hf == 0.0 && return 0.0
    delta_H = ((af + hf) / regime.scale)^regime.shape - (af / regime.scale)^regime.shape
    return -expm1(-delta_H)
end
