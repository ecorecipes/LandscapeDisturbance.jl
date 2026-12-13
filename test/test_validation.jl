# Pure-Julia cross-language validation against provenance-stamped JSON fixtures generated
# by R (Rothermel 1.4.1, terra, markovchain 1.2.3, igraph 2.3.4) and Python (numpy 2.0.2,
# scipy 1.13.1). Pkg.test() requires neither R nor Python at runtime.

function _json_matrix_float(rows)
    ny = length(rows)
    nx = length(rows[1])
    M = Matrix{Float64}(undef, ny, nx)
    for r in 1:ny, c in 1:nx
        v = rows[r][c]
        if v === nothing || v == "NaN" || v == "NA"
            M[r, c] = NaN
        elseif v == "Inf"
            M[r, c] = Inf
        elseif v == "-Inf"
            M[r, c] = -Inf
        else
            M[r, c] = Float64(v)
        end
    end
    return M
end

function _json_matrix_int(rows)
    ny = length(rows)
    nx = length(rows[1])
    M = Matrix{Int}(undef, ny, nx)
    for r in 1:ny, c in 1:nx
        M[r, c] = Int(rows[r][c])
    end
    return M
end

@testset "Cross-language validation (R + Python JSON fixtures)" begin
    fix_dir = joinpath(@__DIR__, "fixtures", "validation")
    r_data = JSON.parsefile(joinpath(fix_dir, "r_disturbance_reference.json"))
    py_data = JSON.parsefile(joinpath(fix_dir, "scipy_disturbance_reference.json"))

    @testset "R Rothermel 1.4.1::ros across 6 Anderson fuel models x 4 regimes" begin
        cases = r_data["rothermel"]
        @test length(cases) == 24
        max_ros_rel = 0.0
        max_ros_abs = 0.0
        max_ir_rel = 0.0
        for tc in cases
            fid = Int(tc["fuel_id"])
            fm = anderson_fuel_model(fid)
            if fid == 12
                # R Rothermel 1.4.1::SFM_metric has a known typo for FM12 10-h load
                # (2.144 kg/m^2 instead of Anderson 1982 Table 7's 14.03 t/ac = 3.145 kg/m^2).
                # Pass R's exact input load here so this test validates the Rothermel physics
                # engine while anderson_fuel_model(12) holds the published Anderson (1982) value.
                fm = FuelModel(;
                    code = fm.code, name = fm.name,
                    load_1h = fm.load_1h, load_10h = 2.144, load_100h = fm.load_100h,
                    load_live_herb = fm.load_live_herb, load_live_woody = fm.load_live_woody,
                    sav_1h = fm.sav_1h, sav_10h = fm.sav_10h, sav_100h = fm.sav_100h,
                    sav_live_herb = fm.sav_live_herb, sav_live_woody = fm.sav_live_woody,
                    depth = fm.depth, moisture_extinction = fm.moisture_extinction,
                )
            end
            res = rothermel_spread(
                fm, Float64(tc["moisture_dead"]),
                Float64(tc["moisture_live"]),
                Float64(tc["wind_ms"]),
                Float64(tc["slope_deg"])
            )
            # Note: R Rothermel::ros rounds its returned numeric fields to 2 decimal places
            # and uses particle_density = 513 kg/m^3 vs exact 32 lb/ft^3 = 512.59 kg/m^3.
            r_ros = Float64(tc["ros_m_min"])
            r_ir = Float64(tc["reaction_intensity"])
            @test isapprox(res.ros, r_ros; atol = 0.05, rtol = 2.0e-3)
            @test isapprox(res.reaction_intensity, r_ir; atol = 0.5, rtol = 2.0e-3)
            @test isapprox(
                res.wind_factor, Float64(tc["wind_factor"]); atol = 0.05,
                rtol = 2.0e-3
            )
            @test isapprox(
                res.slope_factor, Float64(tc["slope_factor"]); atol = 0.02,
                rtol = 2.0e-3
            )
            @test isapprox(
                res.characteristic_sav, Float64(tc["characteristic_sav"]);
                atol = 0.5, rtol = 1.0e-3
            )
            @test isapprox(
                res.live_moisture_extinction,
                Float64(tc["live_moisture_extinction"]); atol = 1.0e-3, rtol = 2.0e-3
            )
            max_ros_abs = max(max_ros_abs, abs(res.ros - r_ros))
            r_ros >= 1.0 && (max_ros_rel = max(max_ros_rel, abs(res.ros - r_ros) / r_ros))
            r_ir > 0.0 &&
                (max_ir_rel = max(max_ir_rel, abs(res.reaction_intensity - r_ir) / r_ir))
        end
        @test max_ros_abs < 0.1
        @test max_ros_rel < 3.0e-3
        @test max_ir_rel < 2.0e-3
    end

    @testset "R terra::terrain Horn (1981) slope & aspect" begin
        tt = r_data["terra_terrain"]
        dem_mat = _json_matrix_float(tt["dem"])

        dem_sq = ElevationGrid(dem_mat; dx = Float64(tt["dx_sq"]), dy = Float64(tt["dy_sq"]))
        tr_rad = terrain_slope_aspect(dem_sq; units = :radians, border = :nan)
        tr_deg = terrain_slope_aspect(dem_sq; units = :degrees, border = :nan)

        sl_ref = _json_matrix_float(tt["slope_sq_rad"])
        as_ref = _json_matrix_float(tt["aspect_sq_rad"])
        sld_ref = _json_matrix_float(tt["slope_sq_deg"])
        asd_ref = _json_matrix_float(tt["aspect_sq_deg"])

        ny, nx = size(dem_mat)
        for c in 2:(nx - 1), r in 2:(ny - 1)
            @test tr_rad.slope[r, c] ≈ sl_ref[r, c] atol = 1.0e-12
            @test tr_rad.aspect[r, c] ≈ as_ref[r, c] atol = 1.0e-12
            @test tr_deg.slope[r, c] ≈ sld_ref[r, c] atol = 1.0e-11
            @test tr_deg.aspect[r, c] ≈ asd_ref[r, c] atol = 1.0e-11
        end

        dem_rect = ElevationGrid(
            dem_mat; dx = Float64(tt["dx_rect"]),
            dy = Float64(tt["dy_rect"])
        )
        tr_rect = terrain_slope_aspect(dem_rect; units = :radians, border = :nan)
        slr_ref = _json_matrix_float(tt["slope_rect_rad"])
        asr_ref = _json_matrix_float(tt["aspect_rect_rad"])
        for c in 2:(nx - 1), r in 2:(ny - 1)
            @test tr_rect.slope[r, c] ≈ slr_ref[r, c] atol = 1.0e-12
            @test tr_rect.aspect[r, c] ≈ asr_ref[r, c] atol = 1.0e-12
        end
    end

    @testset "R markovchain 1.2.3 LUCC transition estimation & multi-step projection" begin
        mk = r_data["markov_lucc"]
        m0 = Int[Int(x) for x in mk["map_t0"]]
        m1 = Int[Int(x) for x in mk["map_t1"]]
        mod = fit_markov_lucc(m0, m1; classes = Int[Int(x) for x in mk["classes"]])
        P_ref = _json_matrix_float(mk["transition_matrix"])
        @test mod.transition_matrix ≈ P_ref atol = 1.0e-14

        s0 = Float64[Float64(x) for x in mk["state0"]]
        @test project_markov_lucc(mod, s0, 1) ≈ Float64.(mk["proj_1"]) atol = 1.0e-13
        @test project_markov_lucc(mod, s0, 5) ≈ Float64.(mk["proj_5"]) atol = 1.0e-13
        @test project_markov_lucc(mod, s0, 20) ≈ Float64.(mk["proj_20"]) atol = 1.0e-13
    end

    @testset "R igraph 2.3.4 directed anisotropic MTT wildfire arrival times" begin
        ig = r_data["igraph_mtt_fire"]
        fgrid = _json_matrix_int(ig["fuel_grid"])
        fl = FireLandscape(
            fgrid; dx = Float64(ig["dx"]), dy = Float64(ig["dy"]),
            moisture_dead = Float64(ig["moisture_dead"]),
            moisture_live = Float64(ig["moisture_live"])
        )
        ign = (Int(ig["ignition"][1]), Int(ig["ignition"][2]))
        res = simulate_fire_arrival(
            fl, ign; wind_speed = Float64(ig["wind_speed"]),
            wind_dir = Float64(ig["wind_dir"]), directions = 8
        )
        arr_ref = _json_matrix_float(ig["arrival_time"])
        for i in eachindex(arr_ref)
            if isinf(arr_ref[i])
                @test isinf(res.arrival_time[i])
            else
                @test res.arrival_time[i] ≈ arr_ref[i] atol = 1.0e-11
            end
        end
    end

    @testset "Python Priority-Flood, D8, Tarboton D-infinity, TWI & Strahler order" begin
        hp = py_data["hydrology_pits"]
        dem = ElevationGrid(
            _json_matrix_float(hp["dem"]);
            dx = Float64(hp["dx"]), dy = Float64(hp["dy"])
        )
        filled = fill_depressions(dem; epsilon = 0.0)
        @test filled.elevation ≈ _json_matrix_float(hp["filled_dem"]) atol = 1.0e-13

        f8 = flow_direction_d8(filled)
        acc8 = flow_accumulation(f8)
        @test acc8 ≈ _json_matrix_float(hp["d8_acc"]) atol = 1.0e-12

        finf = flow_direction_dinf(filled)
        acc_inf = flow_accumulation(finf)
        @test acc_inf ≈ _json_matrix_float(hp["dinf_acc"]) atol = 1.0e-11

        ang_ref = _json_matrix_float(hp["dinf_angle"])
        for i in eachindex(ang_ref)
            if isnan(ang_ref[i])
                @test isnan(finf.angle[i])
            else
                @test finf.angle[i] ≈ ang_ref[i] atol = 1.0e-12
            end
        end

        terr = terrain_slope_aspect(filled; units = :radians, border = :replicate)
        twi = topographic_wetness_index(acc_inf, terr.slope; dx = Float64(hp["dx"]))
        @test twi ≈ _json_matrix_float(hp["twi_dinf"]) atol = 1.0e-11

        hs = py_data["hydrology_streams"]
        sdem = fill_depressions(
            ElevationGrid(
                _json_matrix_float(hs["dem"]);
                dx = Float64(hs["dx"]), dy = Float64(hs["dy"])
            )
        )
        sf8 = flow_direction_d8(sdem)
        sacc = flow_accumulation(sf8)
        @test sacc ≈ _json_matrix_float(hs["d8_acc"]) atol = 1.0e-12
        sn = delineate_streams(sf8, sacc; threshold = Float64(hs["threshold"]))
        @test sn.strahler == _json_matrix_int(hs["strahler"])
    end

    @testset "Python SCS-CN runoff, Green-Ampt infiltration, Weibull MLE, CLUE-S & recovery" begin
        for tc in py_data["scs_cn"]
            @test scs_cn_retention(Float64(tc["CN"])) ≈ Float64(tc["S"]) atol = 1.0e-12
            @test scs_cn_runoff(
                Float64(tc["P"]), Float64(tc["CN"]);
                Ia_ratio = Float64(tc["Ia_ratio"])
            ) ≈ Float64(tc["Q"]) atol = 1.0e-12
        end

        for tc in py_data["green_ampt"]
            g = green_ampt_infiltration(
                Float64(tc["t"]), Float64(tc["K"]),
                Float64(tc["psi"]), Float64(tc["delta_theta"]),
                Float64(tc["rainfall_rate"])
            )
            @test g.ponded == Bool(tc["ponded"])
            if tc["ponding_time"] === nothing
                @test isinf(g.ponding_time)
            else
                @test g.ponding_time ≈ Float64(tc["ponding_time"]) atol = 1.0e-12
                @test g.ponding_infiltration ≈ Float64(tc["ponding_infiltration"]) atol = 1.0e-12
            end
            @test g.cumulative_infiltration ≈ Float64(tc["cumulative_infiltration"]) atol = 1.0e-11
            @test g.infiltration_rate ≈ Float64(tc["infiltration_rate"]) atol = 1.0e-11
            @test g.cumulative_runoff ≈ Float64(tc["cumulative_runoff"]) atol = 1.0e-11
        end

        # Weibull uncensored & right-censored MLE
        wu = py_data["weibull_fri"]["uncensored"]
        fit_u = fit_fire_regime_weibull(Float64.(wu["intervals"]))
        @test fit_u.shape ≈ Float64(wu["shape"]) atol = 1.0e-5
        @test fit_u.scale ≈ Float64(wu["scale"]) atol = 1.0e-4
        @test fit_u.mean_interval ≈ Float64(wu["mean_interval"]) atol = 1.0e-4
        @test fit_u.median_interval ≈ Float64(wu["median_interval"]) atol = 1.0e-4
        @test fit_u.loglik ≈ Float64(wu["loglik"]) atol = 1.0e-6
        @test fire_survival(fit_u, 30.0) ≈ Float64(wu["survival_30"]) atol = 1.0e-5
        @test fire_hazard(fit_u, 30.0) ≈ Float64(wu["hazard_30"]) atol = 1.0e-5

        wc = py_data["weibull_fri"]["censored"]
        fit_c = fit_fire_regime_weibull(
            Float64.(wc["intervals"]);
            censored = Bool.(wc["censored"])
        )
        @test fit_c.shape ≈ Float64(wc["shape"]) atol = 1.0e-6
        @test fit_c.scale ≈ Float64(wc["scale"]) atol = 1.0e-5
        @test fit_c.loglik ≈ Float64(wc["loglik"]) atol = 1.0e-7

        # CLUE-S demand allocation
        cl_ref = py_data["clues_lucc"]
        init_m = _json_matrix_int(cl_ref["initial_map"])
        suits = [
            _json_matrix_float(cl_ref["suitability_1"]),
            _json_matrix_float(cl_ref["suitability_2"]),
            _json_matrix_float(cl_ref["suitability_3"]),
        ]
        allowed_m = Bool[Bool(cl_ref["transition_allowed"][i][j]) for i in 1:3, j in 1:3]
        cl_res = simulate_clues_lucc(
            init_m, suits, Float64.(cl_ref["demand_areas"]);
            elasticity = Float64.(cl_ref["elasticity"]),
            transition_allowed = allowed_m, tol = 1.0e-2
        )
        @test cl_res.converged
        @test cl_res.allocated_areas == Int.(cl_ref["allocated_areas"])
        @test cl_res.allocated_map == _json_matrix_int(cl_ref["allocated_map"])

        # Disturbance recovery metrics
        rr = py_data["recovery"]
        rec = disturbance_recovery_metrics(
            Float64.(rr["time_series"]),
            Int(rr["disturbance_idx"])
        )
        @test rec.baseline ≈ Float64(rr["baseline"]) atol = 1.0e-12
        @test rec.minimum_value ≈ Float64(rr["minimum_value"]) atol = 1.0e-12
        @test rec.resistance_drop ≈ Float64(rr["resistance_drop"]) atol = 1.0e-12
        @test rec.resistance_ratio ≈ Float64(rr["resistance_ratio"]) atol = 1.0e-12
        @test rec.recovery_time ≈ Float64(rr["recovery_time"]) atol = 1.0e-12
        @test rec.recovery_rate ≈ Float64(rr["recovery_rate"]) atol = 1.0e-12
        @test rec.latitude ≈ Float64(rr["latitude"]) atol = 1.0e-12
        @test rec.recovery_debt ≈ Float64(rr["recovery_debt"]) atol = 1.0e-12
        @test rec.recovered == Bool(rr["recovered"])
    end
end
