@testset "weak-dependency extension stubs (unloaded)" begin
    dem = ElevationGrid([5.0 4.0 3.0; 4.0 3.0 2.0; 3.0 2.0 1.0])
    fdir = flow_direction_d8(fill_depressions(dem))
    acc = flow_accumulation(fdir)
    sn = delineate_streams(fdir, acc; threshold = 2.0)
    fl = FireLandscape(fill(1, 3, 3))

    err1 = try
        hydrology_to_river_network(sn)
        nothing
    catch e
        e
    end
    @test err1 isa MissingDisturbanceExtensionError
    @test err1.fn === :hydrology_to_river_network
    @test err1.pkg === :LandscapeConnectivity
    @test occursin("LandscapeConnectivity", sprint(showerror, err1))

    err2 = try
        post_fire_resistance(nothing, zeros(3, 3))
        nothing
    catch e
        e
    end
    @test err2 isa MissingDisturbanceExtensionError
    @test err2.fn === :post_fire_resistance
    @test err2.pkg === :LandscapeConnectivity
    @test occursin("LandscapeConnectivity", sprint(showerror, err2))

    err3 = try
        disturbance_risk_scenarios(ones(4, 2), [zeros(4)])
        nothing
    catch e
        e
    end
    @test err3 isa MissingDisturbanceExtensionError
    @test err3.fn === :disturbance_risk_scenarios
    @test err3.pkg === :ConservationPlanning
    @test occursin("ConservationPlanning", sprint(showerror, err3))

    err4 = try
        disturbance_decision_problem(fl, [no_intervention], [(; wind_speed = 5.0)])
        nothing
    catch e
        e
    end
    @test err4 isa MissingDisturbanceExtensionError
    @test err4.fn === :disturbance_decision_problem
    @test err4.pkg === :DecisionAnalysis
    @test occursin("DecisionAnalysis", sprint(showerror, err4))

    err5 = try
        disturbance_coarsening_bound(dem, dem)
        nothing
    catch e
        e
    end
    @test err5 isa MissingDisturbanceExtensionError
    @test err5.fn === :disturbance_coarsening_bound
    @test err5.pkg === :ResilienceCore
    @test occursin("ResilienceCore", sprint(showerror, err5))

    err6 = try
        elevation_grid_from_raster(nothing)
        nothing
    catch e
        e
    end
    @test err6 isa MissingDisturbanceExtensionError
    @test err6.fn === :elevation_grid_from_raster
    @test err6.pkg === :Rasters
    @test occursin("Rasters", sprint(showerror, err6))

    err7 = try
        elevation_grid_to_raster(dem)
        nothing
    catch e
        e
    end
    @test err7 isa MissingDisturbanceExtensionError
    @test err7.fn === :elevation_grid_to_raster
    @test err7.pkg === :Rasters
    @test occursin("Rasters", sprint(showerror, err7))

    err8 = try
        fire_landscape_from_raster_stack(nothing)
        nothing
    catch e
        e
    end
    @test err8 isa MissingDisturbanceExtensionError
    @test err8.fn === :fire_landscape_from_raster_stack
    @test err8.pkg === :Rasters
    @test occursin("Rasters", sprint(showerror, err8))
end
