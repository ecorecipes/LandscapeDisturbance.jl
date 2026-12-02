# Typed exception hierarchy: domain errors raise concrete subtypes of
# `DisturbanceError`; invalid arguments raise `ArgumentError`; never call bare `error(...)`.

"""
    DisturbanceError <: Exception

Abstract root exception type for domain errors raised by `LandscapeDisturbance.jl`.
"""
abstract type DisturbanceError <: Exception end

"""
    FuelModelError(field::Symbol, value, message::AbstractString)

Raised when a [`FuelModel`](@ref), [`FireLandscape`](@ref), or Rothermel fire-spread query
violates physical or spatial domain invariants (for example negative fuel loads, missing
surface-area-to-volume ratio for a nonzero fuel class, unknown Anderson model identifier,
or out-of-bounds ignition coordinates).
"""
struct FuelModelError <: DisturbanceError
    field::Symbol
    value::Any
    message::String
    function FuelModelError(field::Symbol, value, message::AbstractString)
        return new(field, value, String(message))
    end
end

function Base.showerror(io::IO, e::FuelModelError)
    print(io, "FuelModelError(", e.field, "): ", e.message)
    return nothing
end

"""
    HydrologyError(message::AbstractString)

Raised when a digital elevation model ([`ElevationGrid`](@ref)), flow-routing grid,
stream-network delineation, curve number, or Green–Ampt infiltration specification violates
hydrological domain invariants.
"""
struct HydrologyError <: DisturbanceError
    message::String
    HydrologyError(message::AbstractString) = new(String(message))
end

function Base.showerror(io::IO, e::HydrologyError)
    print(io, "HydrologyError: ", e.message)
    return nothing
end

"""
    LUCCError(message::AbstractString)

Raised when a land-use / land-cover change dataset, Markov transition model, CLUE-S demand
allocation, or disturbance-recovery time series violates model invariants.
"""
struct LUCCError <: DisturbanceError
    message::String
    LUCCError(message::AbstractString) = new(String(message))
end

function Base.showerror(io::IO, e::LUCCError)
    print(io, "LUCCError: ", e.message)
    return nothing
end

"""
    MissingDisturbanceExtensionError(fn::Symbol, pkg::Symbol)

Raised when a weak-dependency extension entry point (`fn`) is called before its optional
companion package (`pkg`) has been loaded via `using`.
"""
struct MissingDisturbanceExtensionError <: DisturbanceError
    fn::Symbol
    pkg::Symbol
end

function Base.showerror(io::IO, e::MissingDisturbanceExtensionError)
    print(
        io, "MissingDisturbanceExtensionError: `", e.fn, "` requires optional package `",
        e.pkg, "`; run `using ", e.pkg, "` first."
    )
    return nothing
end
