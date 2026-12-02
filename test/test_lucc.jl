@testset "LUCC Markov, CLUE-S, disturbance recovery & EcologicalInterfaces" begin
    @testset "Empirical Markov LUCC estimation & projection" begin
        m0 = [1 1 1 2; 1 2 2 2; 3 3 2 2; 3 3 3 3]
        m1 = [1 1 2 2; 1 2 2 3; 3 3 2 3; 3 3 3 1]
        mod = fit_markov_lucc(m0, m1; class_names = [:forest, :shrub, :ag])
        @test mod.classes == [1, 2, 3]
        @test mod.class_names == [:forest, :shrub, :ag]
        @test all(isapprox.(sum(mod.transition_matrix; dims = 2), 1.0; atol = 1.0e-12))
        @test sum(mod.count_matrix) == 16
        @test Tables.istable(typeof(mod))
        @test length(collect(Tables.rows(mod))) == 9
        @test occursin("MarkovLUCCModel", sprint(show, MIME("text/plain"), mod))

        s1 = project_markov_lucc(mod, mod.initial_proportions, 1)
        @test s1 ≈ mod.final_proportions atol = 1.0e-12
        traj = project_markov_trajectory(mod, mod.initial_proportions, 5)
        @test size(traj) == (6, 3)
        @test vec(traj[1, :]) ≈ mod.initial_proportions
        @test vec(traj[2, :]) ≈ mod.final_proportions atol = 1.0e-12
        @test vec(traj[6, :]) ≈ project_markov_lucc(mod, mod.initial_proportions, 5) atol = 1.0e-12

        @test_throws LUCCError fit_markov_lucc(ones(Int, 2, 2), ones(Int, 3, 2))
        @test_throws LUCCError project_markov_lucc([0.5 0.2; 0.3 0.7], [0.5, 0.5], 1)
    end

    @testset "Verburg et al. (2002) CLUE-S spatial demand allocation" begin
        ny, nx = 10, 10
        init = ones(Int, ny, nx)
        init[:, 6:8] .= 2
        init[:, 9:10] .= 3
        s1 = [0.9 - 0.6 * (c / nx) + 0.05 * sin(r) for r in 1:ny, c in 1:nx]
        s2 = [0.4 + 0.4 * sin(pi * c / nx) + 0.04 * cos(r) for r in 1:ny, c in 1:nx]
        s3 = [0.1 + 0.8 * (c / nx) + 0.03 * (r / ny) for r in 1:ny, c in 1:nx]
        allowed = Bool[true true true; true true true; false false true]

        res = simulate_clues_lucc(
            init, [s1, s2, s3], [40.0, 35.0, 25.0];
            elasticity = [0.1, 0.05, 0.3],
            transition_allowed = allowed, tol = 0.02
        )
        @test res.converged
        @test sum(res.allocated_areas) == 100
        @test maximum(abs.(res.relative_errors)) <= 0.02
        # Restricted urban->forest / urban->ag transition strictly respected
        for c in 9:10, r in 1:ny
            @test res.allocated_map[r, c] == 3
        end
        @test Tables.istable(typeof(res))
        @test length(collect(Tables.rows(res))) == 3
        @test occursin("CLUESResult", sprint(show, MIME("text/plain"), res))

        # Proportion-format demand vector automatically scales to active cells
        res_prop = simulate_clues_lucc(
            init, [s1, s2, s3], [0.4, 0.35, 0.25];
            elasticity = [0.1, 0.05, 0.3],
            transition_allowed = allowed, tol = 0.02
        )
        @test res_prop.allocated_map == res.allocated_map
    end

    @testset "Disturbance recovery & engineering resilience metrics" begin
        ts = [100.0, 100.0, 100.0, 40.0, 55.0, 72.0, 88.0, 97.0, 99.0, 100.0]
        rec = disturbance_recovery_metrics(ts, 4; recovery_fraction = 0.95, dt = 1.0)
        @test rec.recovered
        @test rec.baseline ≈ 100.0
        @test rec.minimum_value == 40.0
        @test rec.resistance_drop ≈ 60.0
        @test rec.resistance_ratio ≈ 0.4
        @test rec.recovery_time ≈ 4.0  # idx 8 (value 97.0 >= 40 + 0.95*60 = 97.0)
        @test rec.recovery_debt ≈ (60.0 + 45.0 + 28.0 + 12.0 + 3.0 + 1.0)
        @test rec.latitude ≈ 1.0
        @test occursin("RecoveryMetricsResult", sprint(show, MIME("text/plain"), rec))

        # Unrecovered trajectory
        ts_bad = [100.0, 100.0, 30.0, 40.0, 45.0, 48.0]
        rec_bad = disturbance_recovery_metrics(ts_bad, 3)
        @test !rec_bad.recovered
        @test isinf(rec_bad.recovery_time)
        @test rec_bad.latitude ≈ 18.0 / 70.0
    end

    @testset "EcologicalInterfaces verbs & DisturbanceManagementProblem" begin
        fl = FireLandscape(fill(4, 10, 10); dx = 30.0, dy = 30.0)
        prob = DisturbanceManagementProblem(
            fl; ignitions = (5, 2), wind_speed = 5.0,
            wind_dir = 0.0, max_time = 4.0
        )
        p_wind = with_parameters(prob, (; wind_speed = 8.0, moisture_dead = 0.05))
        @test p_wind.wind_speed == 8.0
        @test prob.wind_speed == 5.0 # immutability

        @test apply_action(prob, no_intervention) === prob
        wall = falses(10, 10)
        wall[:, 5] .= true
        act_fb = FuelBreakAction(:ridge_break, wall; cost = 10.0)
        act_rx = PrescribedBurnAction(:rx_burn, wall; load_multiplier = 0.35, cost = 6.0)
        o_base = outcome(prob, simulate(prob))
        o_fb = outcome(apply_action(prob, act_fb), simulate(apply_action(prob, act_fb)))
        o_rx = outcome(apply_action(prob, act_rx), simulate(apply_action(prob, act_rx)))
        @test o_fb.burned_area < o_base.burned_area
        @test o_rx.burned_area <= o_base.burned_area
        @test o_fb.management_cost == 10.0
        @test o_rx.management_cost == 6.0

        # WatershedRunoffProblem & RiparianBufferAction
        dem = ElevationGrid([50.0 - r for r in 1:6, c in 1:6]; dx = 30.0, dy = 30.0)
        ws = WatershedRunoffProblem(dem, fill(82.0, 6, 6); rainfall_mm = 80.0)
        wprob = DisturbanceManagementProblem(ws)
        buf = falses(6, 6)
        buf[:, 3:4] .= true
        act_buf = RiparianBufferAction(:riparian_buffer, buf; cn_reduction = 14.0, cost = 25.0)
        ow_base = outcome(wprob, simulate(wprob))
        ow_buf = outcome(
            apply_action(wprob, act_buf),
            simulate(apply_action(wprob, act_buf))
        )
        @test ow_buf.mean_runoff_mm < ow_base.mean_runoff_mm
        @test ow_buf.total_runoff_m3 < ow_base.total_runoff_m3
        @test ow_buf.management_cost == 25.0
    end
end
