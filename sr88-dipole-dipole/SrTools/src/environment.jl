"""
    Environment

Noise is its own axis, so any layer can switch it on.

- `Closed()`: Schrödinger evolution (`timeevolution.schroedinger_dynamic`), states are `Ket`s.
- `Lindblad(rates)`: master equation (`timeevolution.master_dynamic`), states are density operators.
  `rates` maps a name to (rate, jump-operator builder), defined by the layer.
- `ShotAveraged(sample, nshots)`: average over `nshots` closed runs, each with
  parameters drawn by `sample(rng)` (laser noise, temperature, ...).
"""
abstract type Environment end

struct Closed <: Environment end

struct Lindblad <: Environment
    rates::Dict{Symbol,Any}
end

struct ShotAveraged{F} <: Environment
    sample::F
    nshots::Int
end
