using Test
using LandscapeDisturbance
using EcologicalInterfaces
using Graphs
using LinearAlgebra
using Random
using SparseArrays
using Statistics
using Tables

@testset "LandscapeDisturbance" begin
    # Must run BEFORE loading weak-dependency packages so MissingDisturbanceExtensionError
    # stubs are genuinely exercised.
    include("test_extension_stubs.jl")

    using ConservationPlanning: ConservationPlanning
    using DecisionAnalysis: DecisionAnalysis
    using HiGHS: HiGHS
    using JSON: JSON
    using LandscapeConnectivity: LandscapeConnectivity
    using Rasters: Rasters
    using ResilienceCore: ResilienceCore

    include("test_wildfire.jl")
    include("test_hydrology.jl")
    include("test_hydrograph.jl")
    include("test_lucc.jl")
    include("test_extensions.jl")
    include("test_algebraic_laws.jl")
    include("test_validation.jl")
    include("test_docstrings.jl")
    include("test_aqua.jl")
    include("test_jet.jl")
end
