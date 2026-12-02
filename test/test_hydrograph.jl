@testset "Storm hydrograph routing & beaver dam-cascade retention" begin
    @testset "NashUnitHydrograph analytic IUH and normalized ordinates" begin
        uh = NashUnitHydrograph(3.0, 2.0, 0.25)
        @test uh.n == 3.0
        @test uh.k_hr == 2.0
        @test uh.dt_hr == 0.25
        @test NashUnitHydrograph(; n = 3.0, k_hr = 2.0, dt_hr = 0.25) == uh
        @test NashUnitHydrograph(3.0, 2.0; dt_hr = 0.25) == uh
        @test occursin("NashUnitHydrograph", sprint(show, MIME("text/plain"), uh))

        # Analytic Gamma IUH values: u(t) = (1 / (k * Gamma(n))) * (t/k)^(n-1) * exp(-t/k)
        @test uh(-1.0) == 0.0
        @test uh(0.0) == 0.0
        @test uh(4.0) ≈ exp(-2.0) atol = 1.0e-14 # n=3, k=2, t=4 => (1/4)*4*exp(-2)
        uh_exp = NashUnitHydrograph(1.0, 2.5, 0.5)
        @test uh_exp(0.0) ≈ 0.4 atol = 1.0e-14
        @test uh_exp(5.0) ≈ 0.4 * exp(-2.0) atol = 1.0e-14
        uh_sub = NashUnitHydrograph(0.5, 2.0, 0.25)
        @test isinf(uh_sub(0.0))

        # Discrete ordinates integrate to 1 to machine precision across shapes
        for test_uh in (uh, uh_exp, uh_sub, NashUnitHydrograph(6.0, 0.4, 1.0))
            u = unit_hydrograph_ordinates(test_uh, 200)
            @test length(u) == 200
            @test all(>=(0.0), u)
            @test sum(u) * test_uh.dt_hr ≈ 1.0 atol = 1.0e-12
        end

        # Mean lag of Nash cascade equals n * k_hr
        u_fine = unit_hydrograph_ordinates(uh, 400)
        t_mid = [(i - 0.5) * uh.dt_hr for i in 1:400]
        mean_lag = sum(t_mid .* u_fine) * uh.dt_hr
        @test mean_lag ≈ uh.n * uh.k_hr rtol = 1.0e-3

        @test_throws HydrologyError NashUnitHydrograph(0.0, 2.0, 0.5)
        @test_throws HydrologyError NashUnitHydrograph(3.0, -1.0, 0.5)
        @test_throws HydrologyError NashUnitHydrograph(3.0, 2.0, 0.0)
        @test_throws HydrologyError unit_hydrograph_ordinates(uh, 0)
    end

    @testset "SCS-CN volume conservation & zero-dam identity" begin
        uh = NashUnitHydrograph(2.5, 1.5, 0.25)
        storm = [1.5, 3.0, 6.0, 10.0, 8.0, 5.0, 3.0, 1.5]
        cn = 78.0
        area_km2 = 2.0
        dt_s = uh.dt_hr * 3600.0

        res_none = simulate_storm_hydrograph(storm, cn, area_km2, uh)
        res_zero = simulate_storm_hydrograph(
            storm, cn, area_km2, uh;
            dams = DamCascadeSpec(0, 800.0, 0.5)
        )

        expected_excess_mm = scs_cn_runoff(sum(storm), cn)
        expected_vol_m3 = expected_excess_mm * area_km2 * 1000.0

        @test sum(res_none.excess_mm) ≈ expected_excess_mm atol = 1.0e-12
        @test res_none.total_runoff_m3 ≈ expected_vol_m3 atol = 1.0e-10
        @test sum(res_none.natural_discharge_m3s) * dt_s ≈ expected_vol_m3 rtol = 1.0e-12
        @test res_none.discharge_m3s == res_none.natural_discharge_m3s
        @test res_none.peak_attenuated_m3s == res_none.peak_natural_m3s
        @test res_none.peak_attenuation_fraction == 0.0
        @test res_none.peak_lag_hr == 0.0
        @test res_none.max_storage_used_m3 == 0.0
        @test res_none.residual_storage_m3 == 0.0
        @test !res_none.overtopped
        @test res_none.sediment_trapped_fraction == 0.0
        @test res_none.phosphorus_retained_fraction == 0.0
        @test res_none.nitrogen_retained_fraction == 0.0

        # n_dams == 0 produces exact identity with dams === nothing
        @test res_zero.discharge_m3s == res_none.discharge_m3s
        @test res_zero.peak_attenuation_fraction == 0.0
        @test !res_zero.overtopped
        @test res_zero.sediment_trapped_fraction == 0.0

        # Zero-runoff storm below initial abstraction Ia
        res_dry = simulate_storm_hydrograph(
            [1.0, 1.0, 1.0], 60.0, 2.0, uh;
            dams = DamCascadeSpec(6, 500.0, 0.5)
        )
        @test res_dry.total_runoff_m3 == 0.0
        @test res_dry.peak_natural_m3s == 0.0
        @test res_dry.peak_attenuated_m3s == 0.0
        @test res_dry.peak_attenuation_fraction == 0.0
        @test !res_dry.overtopped
        @test res_dry.sediment_trapped_fraction == 0.0
    end

    @testset "Nonlinear beaver-dam saturation (Puttock et al. 2021) & retention" begin
        uh = NashUnitHydrograph(2.5, 1.5, 0.25)
        dams = DamCascadeSpec(;
            n_dams = 10, storage_per_dam_m3 = 2000.0,
            orifice_discharge_m3s = 0.4, initial_fill_fraction = 0.2
        )
        @test occursin("DamCascadeSpec", sprint(show, MIME("text/plain"), dams))

        cn = 78.0
        area_km2 = 2.0
        dt_s = uh.dt_hr * 3600.0

        # Frequent small/moderate storm: strongly attenuated, positive lag, no overtopping
        small_storm = [2.0, 4.0, 6.0, 8.0, 5.0, 3.0, 2.0] # 30 mm total
        res_small = simulate_storm_hydrograph(small_storm, cn, area_km2, uh; dams = dams)

        @test !res_small.overtopped
        @test res_small.peak_attenuated_m3s < res_small.peak_natural_m3s
        @test res_small.peak_attenuation_fraction > 0.25
        @test res_small.peak_lag_hr > 0.0
        @test res_small.max_storage_used_m3 > 0.0
        @test res_small.max_storage_used_m3 <=
            dams.n_dams * (1.0 - dams.initial_fill_fraction) * dams.storage_per_dam_m3 +
            1.0e-9

        # Exact volume conservation (outflow + residual storage == total runoff)
        vol_out_small = sum(res_small.discharge_m3s) * dt_s
        @test vol_out_small + res_small.residual_storage_m3 ≈ res_small.total_runoff_m3 rtol = 1.0e-11
        @test vol_out_small ≈ res_small.total_runoff_m3 rtol = 1.0e-2

        # Short tail_steps still satisfies exact mass balance with positive residual storage
        res_short = simulate_storm_hydrograph(
            small_storm, cn, area_km2, uh; dams = dams,
            tail_steps = 12
        )
        @test res_short.residual_storage_m3 > 0.0
        @test sum(res_short.discharge_m3s) * dt_s + res_short.residual_storage_m3 ≈
            res_short.total_runoff_m3 rtol = 1.0e-11

        # Extreme 1-in-100-yr storm: overtops cascade with strictly smaller peak attenuation
        extreme_storm = [10.0, 20.0, 35.0, 40.0, 25.0, 15.0, 5.0] # 150 mm total
        res_extreme = simulate_storm_hydrograph(extreme_storm, cn, area_km2, uh; dams = dams)

        @test res_extreme.overtopped
        @test res_extreme.peak_attenuation_fraction < res_small.peak_attenuation_fraction
        @test 0.0 <= res_extreme.peak_attenuation_fraction <= 1.0
        @test sum(res_extreme.discharge_m3s) * dt_s + res_extreme.residual_storage_m3 ≈
            res_extreme.total_runoff_m3 rtol = 1.0e-11

        # Heavy overtopping reduces sediment / P / N retention relative to detained small storm
        @test res_extreme.sediment_trapped_fraction < res_small.sediment_trapped_fraction
        @test res_extreme.phosphorus_retained_fraction <
            res_small.phosphorus_retained_fraction
        @test res_extreme.nitrogen_retained_fraction < res_small.nitrogen_retained_fraction

        # Monotonic sediment, P, and N retention with increasing n_dams
        ns = (0, 1, 3, 6, 10)
        sed = Float64[]
        phos = Float64[]
        nit = Float64[]
        for nd in ns
            d = DamCascadeSpec(nd, 2000.0, 0.4)
            r = simulate_storm_hydrograph(small_storm, cn, area_km2, uh; dams = d)
            @test 0.0 <= r.sediment_trapped_fraction <= 1.0
            @test 0.0 <= r.phosphorus_retained_fraction <= 1.0
            @test 0.0 <= r.nitrogen_retained_fraction <= 1.0
            push!(sed, r.sediment_trapped_fraction)
            push!(phos, r.phosphorus_retained_fraction)
            push!(nit, r.nitrogen_retained_fraction)
        end
        @test sed[1] == 0.0 && phos[1] == 0.0 && nit[1] == 0.0
        @test all(diff(sed) .> 0.0)
        @test all(diff(phos) .> 0.0)
        @test all(diff(nit) .> 0.0)
        @test all(sed[2:end] .> phos[2:end])
        @test all(phos[2:end] .> nit[2:end])

        # Tables.jl & show interface
        @test Tables.istable(typeof(res_small))
        @test length(collect(Tables.rows(res_small))) == length(res_small.times_hr)
        @test occursin("StormHydrographResult", sprint(show, MIME("text/plain"), res_small))

        # Validation checks
        @test_throws HydrologyError DamCascadeSpec(-1, 500.0, 0.5)
        @test_throws HydrologyError DamCascadeSpec(3, -10.0, 0.5)
        @test_throws HydrologyError DamCascadeSpec(3, 500.0, 0.0)
        @test_throws HydrologyError DamCascadeSpec(3, 500.0, 0.5; initial_fill_fraction = 1.2)
        @test_throws HydrologyError DamCascadeSpec(
            3, 500.0, 0.5;
            sediment_trap_efficiency = -0.1
        )
        @test_throws HydrologyError simulate_storm_hydrograph(Float64[], cn, area_km2, uh)
        @test_throws HydrologyError simulate_storm_hydrograph([-1.0, 5.0], cn, area_km2, uh)
        @test_throws HydrologyError simulate_storm_hydrograph(small_storm, cn, 0.0, uh)
        @test_throws HydrologyError simulate_storm_hydrograph(
            small_storm, cn, area_km2, uh;
            tail_steps = -1
        )
    end
end
