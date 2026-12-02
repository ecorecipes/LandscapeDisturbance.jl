@testset "Catchment hydrology, terrain routing, streams, SCS-CN & Green-Ampt" begin
    @testset "ElevationGrid & Horn (1981) terrain slope/aspect" begin
        Z = [100.0 - 2.0 * r - 1.5 * c for r in 1:8, c in 1:8]
        dem = ElevationGrid(Z; dx = 30.0, dy = 30.0, origin = (500.0, 1000.0), crs = "EPSG:32610")
        @test size(dem) == (8, 8)
        @test spatial_crs(dem) == "EPSG:32610"
        @test spatial_resolution(dem) == (; dx = 30.0, dy = 30.0)
        @test spatial_extent(dem) == (; xmin = 500.0, xmax = 740.0, ymin = 1000.0, ymax = 1240.0)
        @test spatial_orientation(dem) === :north_up
        @test occursin("ElevationGrid", sprint(show, MIME("text/plain"), dem))
        Z[1, 1] = -999.0
        @test dem.elevation[1, 1] != -999.0 # immutability check

        t_rad = terrain_slope_aspect(dem; units = :radians, border = :replicate)
        t_deg = terrain_slope_aspect(dem; units = :degrees, border = :nan)
        @test all(isfinite, t_rad.slope)
        @test isnan(t_deg.slope[1, 1])
        @test t_deg.slope[4, 4] ≈ rad2deg(t_rad.slope[4, 4])
        # Exact constant plane slope: dz/dx = -1.5/30 = -0.05, dz/dy = +2.0/30 = 0.0666667
        @test t_rad.dzdx[4, 4] ≈ -1.5 / 30.0 atol = 1.0e-12
        @test t_rad.dzdy[4, 4] ≈ 2.0 / 30.0 atol = 1.0e-12
        @test t_rad.slope[4, 4] ≈ atan(hypot(1.5 / 30.0, 2.0 / 30.0)) atol = 1.0e-12

        dem_c = coarsen_dem(dem, 2)
        @test size(dem_c) == (4, 4)
        @test dem_c.dx == 60.0

        @test_throws HydrologyError ElevationGrid(zeros(0, 0))
        @test_throws HydrologyError ElevationGrid([1.0 NaN; 2.0 3.0])
        @test_throws HydrologyError ElevationGrid(ones(3, 3); dx = -1.0)
    end

    @testset "Priority-Flood, D8, D-infinity, flow accumulation & TWI" begin
        Z = [100.0 + 3.0 * (10 - r) + 2.5 * abs(c - 5.5) for r in 1:10, c in 1:10]
        Z[4, 5] -= 15.0  # deep interior pit
        Z[6, 6] -= 10.0  # second pit
        dem = ElevationGrid(Z; dx = 30.0, dy = 30.0)
        filled = fill_depressions(dem; epsilon = 0.0)
        filled_eps = fill_depressions(dem; epsilon = 1.0e-4)

        @test all(filled.elevation .>= dem.elevation)
        @test filled.elevation[4, 5] > dem.elevation[4, 5]
        @test filled_eps.elevation[4, 5] > filled.elevation[4, 5]

        f8 = flow_direction_d8(filled)
        finf = flow_direction_dinf(filled)
        acc8 = flow_accumulation(f8)
        accinf = flow_accumulation(finf)
        acc8_area = flow_accumulation(f8; area = true)
        @test acc8_area ≈ acc8 .* 900.0

        # Exact outlet mass conservation
        out8 = findall(==(0), f8.target)
        outinf = findall(
            i -> finf.target1[i] == 0 && finf.target2[i] == 0,
            eachindex(finf.target1)
        )
        @test sum(acc8[out8]) ≈ 100.0 atol = 1.0e-12
        @test sum(accinf[outinf]) ≈ 100.0 atol = 1.0e-12

        # TWI is larger in valley bottom than ridge top
        terr = terrain_slope_aspect(filled)
        twi = topographic_wetness_index(accinf, terr.slope; dx = 30.0)
        @test twi[10, 5] > twi[1, 1]

        # ElevationGrid overload parity with explicit slope-matrix call (including anisotropic dx/dy)
        twi_dem = topographic_wetness_index(filled, accinf)
        @test twi_dem == twi
        twi_dem_ms = topographic_wetness_index(filled, accinf; min_slope = 1.0e-2)
        @test twi_dem_ms == topographic_wetness_index(
            accinf, terr.slope; dx = 30.0,
            min_slope = 1.0e-2
        )
        twi_dem_nan = topographic_wetness_index(filled, accinf; border = :nan)
        @test isnan(twi_dem_nan[1, 1])
        @test twi_dem_nan[5, 5] == twi[5, 5]
        dem_aniso = ElevationGrid(filled.elevation; dx = 25.0, dy = 40.0)
        terr_aniso = terrain_slope_aspect(dem_aniso; units = :radians)
        @test topographic_wetness_index(dem_aniso, accinf) ==
            topographic_wetness_index(accinf, terr_aniso.slope; dx = 25.0)
        @test_throws HydrologyError topographic_wetness_index(filled, ones(2, 2))
    end

    @testset "Stream delineation, Horton-Strahler ordering & watershed delineation" begin
        ny, nx = 15, 15
        Z = [
            200.0 + 3.0 * (ny - r) +
                2.5 * min(
                abs(c - 8),
                0.9 * abs((c - 4) - 0.5 * max(0, r - 4)) + 0.4,
                0.9 * abs((c - 12) + 0.5 * max(0, r - 4)) + 0.4
            ) +
                0.02 * c for r in 1:ny, c in 1:nx
        ]
        dem = fill_depressions(ElevationGrid(Z; dx = 30.0, dy = 30.0))
        f8 = flow_direction_d8(dem)
        acc = flow_accumulation(f8)
        sn = delineate_streams(f8, acc; threshold = 6.0)
        @test maximum(sn.strahler) >= 2
        @test length(sn.reach_lengths) >= 3
        @test all(>(0.0), sn.reach_lengths)
        @test !isempty(sn.reach_edges)
        @test !isempty(sn.reach_outlets)
        @test Tables.istable(typeof(sn))
        @test length(collect(Tables.rows(sn))) == length(sn.reach_lengths)
        @test occursin("StreamNetwork", sprint(show, MIME("text/plain"), sn))

        # Watershed draining to max-accumulation outlet cell
        _, max_idx = findmax(acc)
        ws = delineate_watershed(f8, max_idx)
        @test count(==(1), ws) == round(Int, acc[max_idx])
    end

    @testset "USDA NRCS SCS-CN runoff & Green-Ampt infiltration" begin
        @test scs_cn_retention(100.0) == 0.0
        @test scs_cn_runoff(50.0, 100.0) ≈ 50.0
        @test scs_cn_runoff(0.0, 75.0) == 0.0
        @test scs_cn_runoff(5.0, 60.0) == 0.0 # below initial abstraction Ia
        @test scs_cn_runoff(100.0, 85.0) > scs_cn_runoff(100.0, 65.0)

        # Post-fire curve number inflation increases storm runoff
        cn_post = post_fire_curve_number([65.0, 70.0], [0.0, 0.9]; delta_cn_max = 20.0)
        @test cn_post[1] == 65.0
        @test cn_post[2] == 88.0
        @test scs_cn_runoff(60.0, cn_post[2]) > scs_cn_runoff(60.0, 70.0)

        # Green-Ampt: no ponding when rainfall <= K
        g_no = green_ampt_infiltration(1.5, 15.0, 110.0, 0.25, 10.0)
        @test !g_no.ponded
        @test isinf(g_no.ponding_time)
        @test g_no.cumulative_infiltration ≈ 15.0
        @test g_no.cumulative_runoff == 0.0

        # Green-Ampt: ponding & post-ponding runoff
        gs = green_ampt_infiltration([0.05, 0.5, 1.0, 2.0], 6.5, 166.8, 0.3, 25.0)
        @test length(gs) == 4
        @test gs[4].ponded
        @test gs[4].cumulative_infiltration + gs[4].cumulative_runoff ≈ 50.0 atol = 1.0e-12
        @test gs[4].infiltration_rate < gs[3].infiltration_rate
        @test occursin("GreenAmptResult", sprint(show, MIME("text/plain"), gs[4]))

        @test_throws HydrologyError scs_cn_runoff(-1.0, 70.0)
        @test_throws HydrologyError scs_cn_runoff(50.0, 0.0)
        @test_throws HydrologyError scs_cn_runoff(50.0, 105.0)
        @test_throws HydrologyError green_ampt_infiltration(-1.0, 5.0, 100.0, 0.2, 20.0)
        @test_throws HydrologyError green_ampt_infiltration(1.0, 0.0, 100.0, 0.2, 20.0)
    end
end
