# Every exported name this package owns has a docstring, no ecosystem-reserved names are
# defined, and no method contains a `Core.Box` captured-variable closure.

function owned_undocumented(M; allow = Symbol[])
    return filter(
        n -> Base.which(M, n) === M && n ∉ allow,
        Base.Docs.undocumented_names(M)
    )
end

@testset "docstrings on every exported name and ADR 0009 name hygiene" begin
    @test isempty(owned_undocumented(LandscapeDisturbance))
    @test length(names(LandscapeDisturbance)) > 45
    for reserved in (
            :regret, :regrets, :compose, :otimes, :id, :mcopy, :delete, :braid,
            :dom, :codom, :ConvergenceError,
        )
        @test reserved ∉ names(LandscapeDisturbance)
        @test !isdefined(LandscapeDisturbance, reserved)
    end
end

@testset "no closure writes to a captured variable (zero Core.Box)" begin
    boxed = String[]
    for name in names(LandscapeDisturbance; all = true)
        isdefined(LandscapeDisturbance, name) || continue
        f = getfield(LandscapeDisturbance, name)
        f isa Function || continue
        for method in methods(f)
            method.module === LandscapeDisturbance || continue
            code = try
                Base.uncompressed_ir(method)
            catch
                continue
            end
            for statement in code.code
                statement isa Expr && statement.head === :(=) || continue
                target = statement.args[1]
                target isa Core.SlotNumber || continue
                occursin("Core.Box", string(statement.args[2])) || continue
                push!(
                    boxed,
                    string(
                        method.name, " (", basename(string(method.file)), ":",
                        method.line, "): ", code.slotnames[target.id]
                    )
                )
            end
        end
    end
    @test isempty(unique(boxed))
    isempty(boxed) || foreach(println, sort(unique(boxed)))
end
