@testset "Wildfire physics, MTT spread, stochastic fire, treatments & Weibull FRI" begin
    @testset "Anderson 13 fuel models & custom FuelModel validation" begin
        cat = anderson_fuel_models()
        @test length(cat) == 13
        for k in 1:13
            fm = anderson_fuel_model(k)
            @test fm.code == k
            @test fm == cat[k]
            @test anderson_fuel_model(fm.name) == fm
            @test occursin("FuelModel", sprint(show, MIME("text/plain"), fm))
        end
        @test_throws FuelModelError anderson_fuel_model(0)
        @test_throws FuelModelError anderson_fuel_model(14)
        @test_throws FuelModelError anderson_fuel_model(:nonexistent)
        @test_throws FuelModelError FuelModel(;
            load_1h = -0.1, sav_1h = 5000.0, depth = 0.3,
            moisture_extinction = 0.2
        )
        @test_throws FuelModelError FuelModel(;
            load_1h = 0.0, sav_1h = 5000.0, depth = 0.3,
            moisture_extinction = 0.2
        )
        @test_throws FuelModelError FuelModel(;
            load_1h = 0.5, sav_1h = 0.0, depth = 0.3,
            moisture_extinction = 0.2
        )
        @test_throws FuelModelError FuelModel(;
            load_1h = 0.5, sav_1h = 5000.0, depth = 0.0,
            moisture_extinction = 0.2
        )

        # Anderson (1982) Table 7 FM12 (medium logging slash): 4.01 / 14.03 / 16.53 tons/acre
        fm12 = anderson_fuel_model(12)
        @test fm12.load_1h ≈ 4.01 * 0.2241702 atol = 0.002
        @test fm12.load_10h ≈ 14.03 * 0.2241702 atol = 0.002
        @test fm12.load_100h ≈ 16.53 * 0.2241702 atol = 0.002
    end

    @testset "Rothermel (1972) surface spread physics" begin
        a1 = anderson_fuel_model(1)
        a4 = anderson_fuel_model(4)
        a8 = anderson_fuel_model(8)

        r1 = rothermel_spread(a1, 0.06, 1.0, 10.0 / 3.6, atand(0.15))
        @test r1.ros > 45.0
        @test r1.ros_ms ≈ r1.ros / 60.0
        @test r1.byram_intensity > 0.0
        @test r1.flame_length ≈ 0.0775 * (r1.byram_intensity^0.46)
        @test occursin("RothermelResult", sprint(show, MIME("text/plain"), r1))

        # Anderson (1982) FM5 (brush): 1.0 / 0.5 / 0 / 0 / 2.0 short tons/acre
        # -> 0.224 / 0.112 / 0 / 0 / 0.448 kg/m^2 (LandscapeDisturbance-001)
        a5 = anderson_fuel_model(5)
        t_ac_to_kg_m2 = 0.22417023
        @test isapprox(a5.load_1h, 1.0 * t_ac_to_kg_m2; atol = 5.0e-4)
        @test isapprox(a5.load_10h, 0.5 * t_ac_to_kg_m2; atol = 5.0e-4)
        @test a5.load_100h == 0.0
        @test a5.load_live_herb == 0.0
        @test isapprox(a5.load_live_woody, 2.0 * t_ac_to_kg_m2; atol = 5.0e-4)
        r5_flat = rothermel_spread(a5, 0.06, 1.0, 2.0, 0.0)
        r5_slope = rothermel_spread(a5, 0.06, 1.0, 4.0, 10.0)
        @test isapprox(r5_flat.ros, 6.6076; atol = 0.02)
        @test isapprox(r5_slope.ros, 17.1472; atol = 0.05)

        # Chaparral (A4) has vastly higher fireline intensity than closed timber litter (A8)
        r4 = rothermel_spread(a4, (0.06, 0.07, 0.08), (1.0, 1.0), 4.0, 10.0)
        r8 = rothermel_spread(a8, 0.06, 1.0, 4.0, 10.0)
        @test r4.byram_intensity > 10.0 * r8.byram_intensity
        @test r4.flame_length > r8.flame_length

        # Moisture at or above extinction extinguishes dead-only fuel model
        r_wet = rothermel_spread(a1, 0.15, 1.0, 5.0, 10.0)
        @test r_wet.reaction_intensity == 0.0
        @test r_wet.ros == 0.0
        @test r_wet.byram_intensity == 0.0
        @test r_wet.flame_length == 0.0

        # Wind-limit options reduce spread at extreme wind
        r_none = rothermel_spread(a1, 0.06, 1.0, 20.0, 0.0; wind_limit = :none)
        r_r72 = rothermel_spread(a1, 0.06, 1.0, 20.0, 0.0; wind_limit = :rothermel1972)
        r_a13 = rothermel_spread(a1, 0.06, 1.0, 20.0, 0.0; wind_limit = :andrews2013)
        @test r_r72.ros <= r_none.ros
        @test r_a13.ros <= r_none.ros

        # Downslope contributes zero slope factor
        r_flat = rothermel_spread(a8, 0.06, 1.0, 3.0, 0.0)
        r_down = rothermel_spread(a8, 0.06, 1.0, 3.0, -20.0)
        @test r_down.slope_factor == 0.0
        @test r_down.ros ≈ r_flat.ros

        @test_throws FuelModelError rothermel_spread(a1, -0.01, 1.0, 2.0, 0.0)
        @test_throws FuelModelError rothermel_spread(a1, 0.06, 1.0, -1.0, 0.0)
        @test_throws FuelModelError rothermel_spread(a1, 0.06, 1.0, 2.0, 90.0)
        @test_throws ArgumentError rothermel_spread(
            a1, 0.06, 1.0, 2.0, 0.0;
            wind_limit = :invalid
        )
    end

    @testset "Elliptical directional fire spread (Anderson 1983 / Finney 1998)" begin
        @test elliptical_fire_ros(20.0, 0.0, 1.2, 0.3) ≈ 20.0
        r_head = elliptical_fire_ros(20.0, 6.0, 0.5, 0.5)
        r_flank = elliptical_fire_ros(20.0, 6.0, 0.5 + pi / 2, 0.5)
        r_back = elliptical_fire_ros(20.0, 6.0, 0.5 + pi, 0.5)
        @test r_head ≈ 20.0
        @test r_head > r_flank > r_back > 0.0
        @test elliptical_fire_ros(0.0, 6.0, 0.0, 0.0) == 0.0
        @test_throws ArgumentError elliptical_fire_ros(-1.0, 5.0, 0.0, 0.0)
        @test_throws ArgumentError elliptical_fire_ros(10.0, -1.0, 0.0, 0.0)
    end

    @testset "FireLandscape, MTT arrival, fuel breaks & prescribed burns" begin
        fids = fill(4, 15, 15)
        elev = [100.0 + 3.0 * (15 - r) for r in 1:15, c in 1:15]
        fl = FireLandscape(
            fids; elevation = elev, moisture_dead = 0.06, moisture_live = 1.0,
            dx = 30.0, dy = 30.0, origin = (100.0, 200.0), crs = "EPSG:32611"
        )
        @test size(fl) == (15, 15)
        @test spatial_crs(fl) == "EPSG:32611"
        @test spatial_resolution(fl) == (; dx = 30.0, dy = 30.0)
        @test spatial_extent(fl) == (; xmin = 100.0, xmax = 550.0, ymin = 200.0, ymax = 650.0)
        @test spatial_orientation(fl) === :north_up
        @test occursin("FireLandscape", sprint(show, MIME("text/plain"), fl))

        # Immutability: mutating caller array does not affect FireLandscape
        fids[1, 1] = 1
        @test fl.fuel_ids[1, 1] == 4

        # Wind blowing East (wind_dir = 0.0) + hill rising North => fire reaches East faster than West
        res = simulate_fire_arrival(fl, (8, 8); wind_speed = 5.0, wind_dir = 0.0, max_time = 80.0)
        @test res.arrival_time[8, 8] == 0.0
        @test res.arrival_time[8, 12] < res.arrival_time[8, 4]
        @test isfinite(res.arrival_time[4, 8]) && isfinite(res.arrival_time[12, 8])
        @test res.arrival_time[4, 8] < res.arrival_time[12, 8] # upslope North faster than downslope South
        @test res.burned_area > 0.0
        @test res.perimeter > 0.0
        @test spatial_orientation(res) === :north_up
        @test all(0.0 .<= res.burn_severity .<= 1.0)
        @test Tables.istable(typeof(res))
        @test length(collect(Tables.rows(res))) == 225
        @test occursin("FireArrivalResult", sprint(show, MIME("text/plain"), res))

        # Full column fuel break strictly blocks fire even under 16-direction knight's moves!
        wall = falses(15, 15)
        wall[:, 10] .= true
        fl_break = apply_fuel_break(fl, wall)
        res8 = simulate_fire_arrival(
            fl_break, (8, 5); wind_speed = 6.0, wind_dir = 0.0,
            directions = 8
        )
        res16 = simulate_fire_arrival(
            fl_break, (8, 5); wind_speed = 6.0, wind_dir = 0.0,
            directions = 16
        )
        @test !any(res8.burned[:, 10:15])
        @test !any(res16.burned[:, 10:15])

        # Prescribed burn reduces spread rate and intensity
        zone = falses(15, 15)
        zone[:, 6:15] .= true
        fl_rx = apply_prescribed_burn(fl, zone; load_multiplier = 0.4)
        res_base = simulate_fire_arrival(
            fl, (8, 4); wind_speed = 5.0, wind_dir = 0.0,
            max_time = 8.0
        )
        res_rx = simulate_fire_arrival(
            fl_rx, (8, 4); wind_speed = 5.0, wind_dir = 0.0,
            max_time = 8.0
        )
        @test res_rx.burned_area < res_base.burned_area
        @test res_rx.mean_intensity < res_base.mean_intensity

        # Fuel-model replacement mode for apply_prescribed_burn
        fl_rep = apply_prescribed_burn(fl, zone; fuel_id = 8)
        @test fl_rep.fuel_ids[8, 10] == 8
        @test fl_rep.fuel_ids[8, 2] == 4

        # Coarsen fire landscape
        fl_c = coarsen_fire_landscape(fl, 3)
        @test size(fl_c) == (5, 5)
        @test fl_c.dx == 90.0
    end

    @testset "Stochastic cellular wildfire with spotting" begin
        fl = FireLandscape(fill(4, 20, 20); dx = 30.0, dy = 30.0)
        s1 = simulate_stochastic_fire(
            fl, (10, 4); wind_speed = 6.0, wind_dir = 0.0,
            max_steps = 25, spot_prob = 0.1, rng = Xoshiro(123)
        )
        s2 = simulate_stochastic_fire(
            fl, (10, 4); wind_speed = 6.0, wind_dir = 0.0,
            max_steps = 25, spot_prob = 0.1, rng = Xoshiro(123)
        )
        @test s1.burned == s2.burned
        @test s1.burn_step == s2.burn_step
        @test s1.n_spotted == s2.n_spotted
        @test s1.burned_area > 0.0
        @test s1.burned[10, 4]
    end

    @testset "Weibull fire-return-interval MLE (Johnson & Gutsell 1994)" begin
        intervals = [15.0, 22.0, 28.0, 35.0, 41.0, 49.0, 56.0, 68.0, 82.0]
        w = fit_fire_regime_weibull(intervals)
        @test w.shape > 1.0
        @test w.scale > 0.0
        @test w.mean_interval > 0.0
        @test w.median_interval > 0.0
        @test fire_survival(w, 0.0) ≈ 1.0
        @test fire_survival(w, w.median_interval) ≈ 0.5 atol = 1.0e-12
        @test fire_survival(w, w.scale) ≈ exp(-1.0) atol = 1.0e-12
        @test fire_hazard(w, 30.0) > 0.0
        @test 0.0 < fire_burn_probability(w, 10.0; age = 20.0) < 1.0
        @test fire_burn_probability(w, 0.0; age = 20.0) == 0.0
        @test Tables.istable(typeof(w))
        @test length(collect(Tables.rows(w))) == 1
        @test occursin("WeibullFireRegime", sprint(show, MIME("text/plain"), w))

        # Parameter draws & draw weights via EcologicalInterfaces
        draws = parameter_draws(w; n_draws = 200, rng = Xoshiro(7))
        @test length(draws.fire_interval) == 200
        @test all(x -> x > 0.0, draws.fire_interval)
        wts = draw_weights(w; n_draws = 200)
        @test sum(wts) ≈ 1.0

        @test_throws ArgumentError fit_fire_regime_weibull([10.0])
        @test_throws ArgumentError fit_fire_regime_weibull([10.0, 10.0, 10.0])
        @test_throws ArgumentError fit_fire_regime_weibull([-1.0, 10.0, 20.0])
    end

    @testset "Anderson (1982) GTR-INT-122 Table 1 fuel-load conversion (ORG-015)" begin
        # Published oven-dry fuel loads in short tons / acre (1h, 10h, 100h, live_herb, live_woody)
        ton_ac_to_kg_m2 = 0.224170231
        published_t_ac = (
            (1, (0.74, 0.0, 0.0, 0.0, 0.0)),
            (2, (2.0, 1.0, 0.5, 0.5, 0.0)),
            (3, (3.01, 0.0, 0.0, 0.0, 0.0)),
            (4, (5.01, 4.01, 2.0, 0.0, 5.01)),
            (5, (1.0, 0.5, 0.0, 0.0, 2.0)),
            (6, (1.5, 2.5, 2.0, 0.0, 0.0)),
            (7, (1.13, 1.87, 1.5, 0.0, 0.37)),
            (8, (1.5, 1.0, 2.5, 0.0, 0.0)),
            (9, (2.92, 0.41, 0.15, 0.0, 0.0)),
            (10, (3.01, 2.0, 5.01, 0.0, 2.0)),
            (11, (1.5, 4.51, 5.51, 0.0, 0.0)),
            (12, (4.01, 14.03, 16.53, 0.0, 0.0)),
            (13, (7.01, 23.04, 28.05, 0.0, 0.0)),
        )
        for (code, loads_t_ac) in published_t_ac
            fm = anderson_fuel_model(code)
            actual = (fm.load_1h, fm.load_10h, fm.load_100h, fm.load_live_herb, fm.load_live_woody)
            expected = loads_t_ac .* ton_ac_to_kg_m2
            for k in 1:5
                @test isapprox(actual[k], expected[k]; atol = 0.002)
            end
        end
    end
end
