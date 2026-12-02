using JET
using LandscapeDisturbance
using Test

@testset "JET static analysis" begin
    JET.test_package(
        LandscapeDisturbance; target_modules = (LandscapeDisturbance,), toplevel_logger = nothing
    )
end
