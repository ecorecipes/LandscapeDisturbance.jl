# Verification of every categorical & algebraic law documented in docs/src/categorical.md.

@testset "Categorical & algebraic laws" begin
    @testset "Wildfire arrival time as an asymmetric Lawvere Cost-metric" begin
        ny, nx = 6, 6
        fids = [r <= 3 ? 4 : 1 for r in 1:ny, c in 1:nx]
        elev = [100.0 + 4.0 * (ny - r) + 1.5 * c for r in 1:ny, c in 1:nx]
        fl = FireLandscape(fids; elevation = elev, dx = 30.0, dy = 30.0)

        # Compute full all-pairs arrival matrix T[x, y] on 6 representative points
        pts = [(2, 2), (2, 5), (4, 2), (4, 5), (5, 3), (1, 4)]
        K = length(pts)
        T = Matrix{Float64}(undef, K, K)
        for i in 1:K
            res = simulate_fire_arrival(fl, pts[i]; wind_speed = 5.0, wind_dir = 0.4)
            for j in 1:K
                T[i, j] = res.arrival_time[pts[j]...]
            end
        end

        # 1. Identity law: T(x, x) == 0
        for i in 1:K
            @test T[i, i] == 0.0
        end

        # 2. Enriched composition / directed triangle inequality: T(x, z) <= T(x, y) + T(y, z)
        for i in 1:K, j in 1:K, k in 1:K
            @test T[i, k] <= T[i, j] + T[j, k] + 1.0e-12
        end

        # 3. Genuine asymmetry under wind + slope: T(x, y) != T(y, x)
        @test abs(T[1, 2] - T[2, 1]) > 0.1

        # 4. Monotone fuel-break & proportional prescribed-burn dominance
        base = simulate_fire_arrival(
            fl, (5, 2); wind_speed = 6.0, wind_dir = 0.25,
            max_time = 4.0
        )
        brk_mask = falses(ny, nx)
        brk_mask[2:5, 4] .= true
        fl_brk = apply_fuel_break(fl, brk_mask)
        res_brk = simulate_fire_arrival(
            fl_brk, (5, 2); wind_speed = 6.0, wind_dir = 0.25,
            max_time = 4.0
        )
        @test all(res_brk.arrival_time .>= base.arrival_time .- 1.0e-12)
        @test res_brk.burned_area <= base.burned_area

        rx_mask = falses(ny, nx)
        rx_mask[:, 3:6] .= true
        fl_rx = apply_prescribed_burn(fl, rx_mask; load_multiplier = 0.45)
        res_rx = simulate_fire_arrival(
            fl_rx, (5, 2); wind_speed = 6.0, wind_dir = 0.25,
            max_time = 4.0
        )
        @test all(res_rx.arrival_time .>= base.arrival_time .- 1.0e-12)
        @test res_rx.burned_area <= base.burned_area
    end

    @testset "Hydrological Priority-Flood closure operator & DAG mass conservation" begin
        rng = Xoshiro(77)
        Z1 = [
            80.0 + 2.0 * abs(r - 6) + 2.0 * abs(c - 6) + 8.0 * rand(rng)
                for r in 1:12, c in 1:12
        ]
        Z1[5, 5] -= 20.0
        Z1[7:8, 7:8] .-= 15.0
        Z2 = Z1 .+ 3.0 .* rand(rng, 12, 12)  # Z1 <= Z2 pointwise

        d1 = ElevationGrid(Z1; dx = 30.0, dy = 30.0)
        d2 = ElevationGrid(Z2; dx = 30.0, dy = 30.0)

        f1 = fill_depressions(d1; epsilon = 0.0)
        f1_twice = fill_depressions(f1; epsilon = 0.0)
        f2 = fill_depressions(d2; epsilon = 0.0)

        # 1. Extensivity: fill(Z) >= Z everywhere
        @test all(f1.elevation .>= d1.elevation)
        # 2. Exact idempotence: fill(fill(Z)) == fill(Z)
        @test f1_twice == f1
        # 3. Monotonicity: Z1 <= Z2 => fill(Z1) <= fill(Z2)
        @test all(f1.elevation .<= f2.elevation .+ 1.0e-12)

        # 4. Zero interior pits after depression filling
        ny, nx = size(f1.elevation)
        for c in 2:(nx - 1), r in 2:(ny - 1)
            z0 = f1.elevation[r, c]
            min_nb = minimum(
                f1.elevation[r + dr, c + dc]
                    for dr in -1:1, dc in -1:1 if !(dr == 0 && dc == 0)
            )
            @test min_nb <= z0 + 1.0e-12
        end

        # 5. Exact mass conservation for BOTH D8 and D-infinity (< 1e-11)
        fdir8 = flow_direction_d8(f1)
        fdir_inf = flow_direction_dinf(f1)
        acc8 = flow_accumulation(fdir8)
        acc_inf = flow_accumulation(fdir_inf)

        out8 = findall(==(0), fdir8.target)
        out_inf = findall(
            i -> fdir_inf.target1[i] == 0 && fdir_inf.target2[i] == 0,
            eachindex(fdir_inf.target1)
        )
        @test abs(sum(acc8[out8]) - ny * nx) < 1.0e-11
        @test abs(sum(acc_inf[out_inf]) - ny * nx) < 1.0e-11

        # Weighted mass conservation
        W = 0.5 .+ rand(rng, ny, nx)
        acc8_w = flow_accumulation(fdir8; weights = W)
        acc_inf_w = flow_accumulation(fdir_inf; weights = W)
        @test abs(sum(acc8_w[out8]) - sum(W)) < 1.0e-11
        @test abs(sum(acc_inf_w[out_inf]) - sum(W)) < 1.0e-11

        # 6. Strahler order is monotonically non-decreasing downstream along every channel edge
        sn = delineate_streams(fdir8, acc8; threshold = 4.0)
        for (u, v) in sn.reach_edges
            @test sn.reach_orders[v] >= sn.reach_orders[u]
        end

        # 7. Strahler order invariance under positive affine elevation rescaling
        f1_scaled = ElevationGrid(2.5 .* f1.elevation .+ 100.0; dx = 30.0, dy = 30.0)
        fdir8_s = flow_direction_d8(f1_scaled)
        acc8_s = flow_accumulation(fdir8_s)
        @test strahler_order(fdir8_s, acc8_s .>= 4.0) == sn.strahler
    end

    @testset "LUCC Markov semigroup & CLUE-S total-area conservation" begin
        P = [
            0.75 0.15 0.08 0.02;
            0.12 0.7 0.13 0.05;
            0.04 0.08 0.78 0.1;
            0.01 0.01 0.03 0.95
        ]
        s0 = [0.4, 0.25, 0.25, 0.1]

        # Chapman-Kolmogorov semigroup identity: P^(t1 + t2) = P^t1 * P^t2
        s_3_7 = project_markov_lucc(P, project_markov_lucc(P, s0, 3), 7)
        s_10 = project_markov_lucc(P, s0, 10)
        @test s_3_7 ≈ s_10 atol = 1.0e-13
        @test project_markov_lucc(P, s0, 0) == s0
        @test sum(s_10) ≈ sum(s0) atol = 1.0e-13

        # CLUE-S exact total-area conservation & demand convergence
        ny, nx = 10, 10
        init = repeat([1, 2, 3], outer = 34)[1:100]
        init_mat = reshape(init, ny, nx)
        rng = Xoshiro(2026)
        suit = [rand(rng, ny, nx) for _ in 1:3]
        demands = [30.0, 45.0, 25.0]
        cl = simulate_clues_lucc(init_mat, suit, demands; tol = 0.02)
        @test sum(cl.allocated_areas) == ny * nx
        @test cl.converged
        @test maximum(abs.(cl.allocated_areas .- demands)) <= 2.0
    end
end
