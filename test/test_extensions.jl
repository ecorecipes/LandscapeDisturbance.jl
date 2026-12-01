@testset "Weak-dependency ecosystem extensions" begin
    @testset "LandscapeConnectivityExt: hydrology_to_river_network & post_fire_resistance" begin
        ny, nx = 14, 14
        Z = [200.0 + 3.0 * (ny - r) +
             2.5 * min(abs(c - 7),
                       0.9 * abs((c - 3) - 0.5 * max(0, r - 3)) + 0.4,
                       0.9 * abs((c - 11) + 0.5 * max(0, r - 3)) + 0.4) +
             0.02 * c for r in 1:ny, c in 1:nx]
        dem = fill_depressions(ElevationGrid(Z; dx=30.0, dy=30.0))
        f8 = flow_direction_d8(dem)
        acc = flow_accumulation(f8)
        sn = delineate_streams(f8, acc; threshold=6.0)

        river = hydrology_to_river_network(sn)
        @test river isa LandscapeConnectivity.RiverNetwork
        @test length(river.lengths) >= 3
        @test LandscapeConnectivity.dendritic_connectivity_index(river; mode=:diadromous) ≈
              100.0 atol=1e-10

        # Adding a partial barrier on one reach lowers DCI strictly below 100
        n_e = length(river.edges)
        pup = ones(Float64, n_e)
        pup[1] = 0.25
        river_bar = hydrology_to_river_network(sn; passability_up=pup)
        @test LandscapeConnectivity.dendritic_connectivity_index(river_bar;
                                                                 mode=:diadromous) < 100.0

        # post_fire_resistance preserves barriers and increases effective resistance
        fl = FireLandscape(fill(4, 10, 10); dx=30.0, dy=30.0)
        fire = simulate_fire_arrival(fl, (5, 5); wind_speed=4.0, wind_dir=0.0, max_time=4.0)
        R_base = fill(2.0, 10, 10)
        R_base[1, 1] = Inf
        surf_base = LandscapeConnectivity.ResistanceSurface(R_base; dx=30.0, dy=30.0,
                                                            crs="EPSG:32611")
        surf_post = post_fire_resistance(surf_base, fire; penalty_factor=6.0)
        @test surf_post isa LandscapeConnectivity.ResistanceSurface
        @test isinf(surf_post.resistance[1, 1])
        @test spatial_crs(surf_post) == "EPSG:32611"
        @test spatial_orientation(surf_post) === nothing
        @test all(surf_post.resistance .>= surf_base.resistance)

        W_pre = LandscapeConnectivity.conductance_graph(surf_base)
        W_post = LandscapeConnectivity.conductance_graph(surf_post)
        s_node = LandscapeConnectivity.cell_index(surf_base, 5, 2)
        t_node = LandscapeConnectivity.cell_index(surf_base, 5, 9)
        @test LandscapeConnectivity.effective_resistance(W_post, s_node, t_node) >
              LandscapeConnectivity.effective_resistance(W_pre, s_node, t_node)

        # Spatial orientation alignment: northern ignition (row 1 in :north_up FireLandscape)
        # must penalise the northernmost row (row 10) of a :south_up ResistanceSurface!
        fire_north = simulate_fire_arrival(fl, (1, 5); wind_speed=2.0, wind_dir=0.0,
                                           max_time=1.0)
        @test fire_north.burn_severity[1, 5] > 0.0
        @test fire_north.burn_severity[10, 5] == 0.0

        surf_south = LandscapeConnectivity.ResistanceSurface(fill(2.0, 10, 10); dx=30.0,
                                                             dy=30.0, crs="EPSG:32611",
                                                             orientation=:south_up)
        surf_north = LandscapeConnectivity.ResistanceSurface(fill(2.0, 10, 10); dx=30.0,
                                                             dy=30.0, crs="EPSG:32611",
                                                             orientation=:north_up)

        # align = :auto flips burn_severity so North (row 10) is penalised on :south_up
        post_south = post_fire_resistance(surf_south, fire_north; penalty_factor=5.0)
        @test spatial_orientation(post_south) === :south_up
        @test post_south.resistance[10, 5] > surf_south.resistance[10, 5]
        @test post_south.resistance[1, 5] == surf_south.resistance[1, 5]

        # Matching :north_up needs no flip; reorienting post_north to :south_up matches post_south
        post_north = post_fire_resistance(surf_north, fire_north; penalty_factor=5.0,
                                          align=:error)
        @test spatial_orientation(post_north) === :north_up
        @test post_north.resistance[1, 5] > surf_north.resistance[1, 5]
        @test post_north.resistance[10, 5] == surf_north.resistance[10, 5]
        @test LandscapeConnectivity.reorient_surface(post_north, :south_up) == post_south

        # align = :error throws ArgumentError on orientation mismatch
        @test_throws ArgumentError post_fire_resistance(surf_south, fire_north;
                                                        align=:error)

        # align = :none combines by raw indices without flipping while preserving orientation
        post_none = post_fire_resistance(surf_south, fire_north; penalty_factor=5.0,
                                         align=:none)
        @test spatial_orientation(post_none) === :south_up
        @test post_none.resistance[1, 5] > surf_south.resistance[1, 5]
        @test post_none.resistance[10, 5] == surf_south.resistance[10, 5]

        # Raw burn-severity matrix with explicit burn_orientation
        sev_raw = zeros(10, 10)
        sev_raw[1, 3] = 0.8
        post_raw_auto = post_fire_resistance(surf_south, sev_raw; penalty_factor=5.0,
                                             burn_orientation=:north_up)
        @test post_raw_auto.resistance[10, 3] ≈ 2.0 * (1.0 + 5.0 * 0.8)
        @test post_raw_auto.resistance[1, 3] == 2.0
        @test_throws ArgumentError post_fire_resistance(surf_south, sev_raw; align=:error,
                                                        burn_orientation=:north_up)
        @test_throws ArgumentError post_fire_resistance(surf_south, fire_north;
                                                        align=:invalid)
        @test_throws ArgumentError post_fire_resistance(surf_south, sev_raw;
                                                        burn_orientation=:invalid)
    end

    @testset "ConservationPlanningExt: disturbance_risk_scenarios + robust MILP" begin
        ny, nx = 6, 6
        N = ny * nx
        fl = FireLandscape(fill(4, ny, nx); dx=30.0, dy=30.0)
        f_west = simulate_fire_arrival(fl, (3, 1); wind_speed=5.0, wind_dir=0.0,
                                       max_time=1.8)
        f_east = simulate_fire_arrival(fl, (3, 6); wind_speed=5.0, wind_dir=pi,
                                       max_time=1.8)
        f_calm = simulate_fire_arrival(fl, (1, 3); wind_speed=1.0, wind_dir=-pi / 2,
                                       max_time=0.5)

        rng = Xoshiro(99)
        costs = 1.0 .+ rand(rng, N)
        rep = 0.2 .+ 0.8 .* rand(rng, N, 3)

        # Standalone matrix return
        pack = disturbance_risk_scenarios(rep, [f_west, f_east, f_calm];
                                          sensitivity=[0.9, 0.7, 0.5],
                                          scenario_names=[:west_fire, :east_fire, :calm],
                                          scenario_weights=[0.4, 0.4, 0.2])
        @test length(pack.scenarios) == 3
        @test sum(pack.scenario_weights) ≈ 1.0
        @test all(pack.scenarios[1] .<= rep .+ 1e-12)

        # Direct ConservationProblem attachment & exact HiGHS robust solve
        prob = ConservationPlanning.ConservationProblem(costs, rep;
                                                        targets=ConservationPlanning.RelativeTarget(0.35))
        prob_scen = disturbance_risk_scenarios(prob, [f_west, f_east, f_calm];
                                               sensitivity=[0.9, 0.7, 0.5],
                                               scenario_names=[:west_fire, :east_fire,
                                                               :calm],
                                               scenario_weights=[0.4, 0.4, 0.2])
        @test ConservationPlanning.n_scenarios(prob_scen) == 3
        sol = ConservationPlanning.solve_plan(prob_scen,
                                              ConservationPlanning.RobustMinShortfallObjective(12.0);
                                              optimizer=HiGHS.Optimizer)
        @test sol.cost <= 12.0 + 1e-6
    end

    @testset "DecisionAnalysisExt: disturbance_decision_problem" begin
        fl = FireLandscape(fill(4, 12, 12); dx=30.0, dy=30.0)
        wall = falses(12, 12)
        wall[:, 6] .= true
        rx_zone = falses(12, 12)
        rx_zone[:, 4:9] .= true
        actions = [no_intervention,
                   FuelBreakAction(:fuel_break, wall; cost=0.12),
                   PrescribedBurnAction(:prescribed_burn, rx_zone; load_multiplier=0.35,
                                        cost=0.08)]
        scenarios = [:mild => (; wind_speed=2.0, moisture_dead=0.10),
                     :moderate => (; wind_speed=5.0, moisture_dead=0.06),
                     :extreme => (; wind_speed=10.0, moisture_dead=0.04)]

        dp = disturbance_decision_problem(fl, actions, scenarios;
                                          ignitions=(6, 2), max_time=4.0,
                                          weights=[0.3, 0.4, 0.3], cost_weight=1.0,
                                          baseline=:no_intervention)
        @test dp isa DecisionAnalysis.DecisionProblem
        res_meu = DecisionAnalysis.decide(dp, DecisionAnalysis.MaxExpectedUtility())
        res_mmr = DecisionAnalysis.decide(dp, DecisionAnalysis.MinimaxRegret())
        @test res_meu isa DecisionAnalysis.DecisionResult
        @test res_mmr isa DecisionAnalysis.DecisionResult
        @test DecisionAnalysis.first_choice(res_meu) in
              (:no_intervention, :fuel_break, :prescribed_burn)
        @test DecisionAnalysis.evpi(dp) >= -1e-12

        # Watershed riparian-buffer decision problem
        dem = ElevationGrid([50.0 - r for r in 1:6, c in 1:6]; dx=30.0, dy=30.0)
        ws = WatershedRunoffProblem(dem, fill(82.0, 6, 6); rainfall_mm=80.0)
        buf = falses(6, 6)
        buf[:, 2:5] .= true
        dp_w = disturbance_decision_problem(ws,
                                            [no_intervention,
                                             RiparianBufferAction(:buffer, buf;
                                                                  cn_reduction=15.0,
                                                                  cost=2.0)],
                                            [:normal => (; rainfall_mm=60.0),
                                             :storm => (; rainfall_mm=120.0)];
                                            cost_weight=1.0)
        @test dp_w isa DecisionAnalysis.DecisionProblem
        @test DecisionAnalysis.first_choice(DecisionAnalysis.decide(dp_w,
                                                                    DecisionAnalysis.MaxExpectedUtility())) in
              (:no_intervention, :buffer)
    end

    @testset "ResilienceCoreExt: derivation_ledger & coarsening_bound" begin
        # Wildfire arrival coarsening bound & ledger
        fl_fine = FireLandscape(fill(4, 16, 16); dx=30.0, dy=30.0)
        fl_coarse = coarsen_fire_landscape(fl_fine, 2)
        fire_fine = simulate_fire_arrival(fl_fine, (8, 4); wind_speed=5.0, wind_dir=0.0,
                                          max_time=4.0)
        fire_coarse = simulate_fire_arrival(fl_coarse, (4, 2); wind_speed=5.0, wind_dir=0.0,
                                            max_time=4.0)

        led_fire = ResilienceCore.derivation_ledger(fire_fine)
        @test led_fire isa ResilienceCore.ModelLedger
        @test length(ResilienceCore.derivation_events(fire_fine)) == 1

        cb_same = disturbance_coarsening_bound(fire_fine, fire_fine)
        @test cb_same isa ResilienceCore.CoarseningBound
        @test cb_same.error_bound == 0.0

        cb_fire = ResilienceCore.coarsening_bound(fire_fine, fire_coarse)
        @test cb_fire.error_bound >= 0.0
        @test isfinite(cb_fire.error_bound)
        @test cb_fire == disturbance_coarsening_bound(fire_fine, fire_coarse)

        # DEM flow-accumulation coarsening bound & ledgers
        Z = [150.0 + 2.5 * (16 - r) + 2.0 * abs(c - 8.5) for r in 1:16, c in 1:16]
        dem_fine = ElevationGrid(Z; dx=30.0, dy=30.0)
        dem_coarse = coarsen_dem(dem_fine, 2)
        cb_dem_same = ResilienceCore.coarsening_bound(dem_fine, dem_fine)
        @test cb_dem_same.error_bound == 0.0
        cb_dem = disturbance_coarsening_bound(dem_fine, dem_coarse)
        @test cb_dem isa ResilienceCore.CoarseningBound
        @test cb_dem.error_bound >= 0.0

        # StreamNetwork, MarkovLUCCModel, CLUESResult, WeibullFireRegime, RecoveryMetricsResult ledgers
        f8 = flow_direction_d8(fill_depressions(dem_fine))
        sn = delineate_streams(f8, flow_accumulation(f8); threshold=8.0)
        @test ResilienceCore.derivation_ledger(sn) isa ResilienceCore.ModelLedger

        mk = fit_markov_lucc([1 1; 2 2], [1 2; 2 1])
        @test ResilienceCore.derivation_ledger(mk) isa ResilienceCore.ModelLedger

        cl = simulate_clues_lucc([1 1; 2 2],
                                 [[0.8 0.6; 0.3 0.2], [0.2 0.4; 0.7 0.8]],
                                 [2.0, 2.0])
        @test ResilienceCore.derivation_ledger(cl) isa ResilienceCore.ModelLedger

        wf = fit_fire_regime_weibull([10.0, 20.0, 30.0, 45.0, 60.0])
        @test ResilienceCore.derivation_ledger(wf) isa ResilienceCore.ModelLedger

        rm = disturbance_recovery_metrics([10.0, 10.0, 4.0, 7.0, 9.8, 10.0], 3)
        @test ResilienceCore.derivation_ledger(rm) isa ResilienceCore.ModelLedger
    end
end
