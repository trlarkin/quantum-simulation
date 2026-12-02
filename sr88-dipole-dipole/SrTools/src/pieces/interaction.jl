"""
    AbstractInteraction <: AbstractPiece

Two-body interaction that produces the conditional phase (dipole–dipole for this gate).

Required:
- `interaction_energy(int, levels::Tuple{Symbol,Symbol}, R₁, R₂)`: V(R₁ − R₂) when
  atom 1 is in `levels[1]` and atom 2 in `levels[2]`. Positive means repulsive.
- `interacting_levels(int)`: vector of level pairs for which the diagonal interaction is
  on (may be empty for a purely off-diagonal interaction).

Optional (off-diagonal, e.g. resonant dipole–dipole exchange |e g⟩ ↔ |g e⟩):
- `interaction_couplings(int)`: vector of `(from, to)` configuration pairs, e.g.
  `[((:e, Symbol("0")), (Symbol("1"), :f))]`. Default: none.
- `coupling_energy(int, from, to, R₁, R₂)`: ⟨to|V̂|from⟩ at positions R₁, R₂ (may be
  complex). The Hermitian conjugate is added for you, so list each pair once.

Both layers handle the off-diagonal part: `ClassicalBO` evaluates it at the mean of the
two branches' positions for each atom, the quantum reps on R̂₁, R̂₂.
"""
abstract type AbstractInteraction <: AbstractPiece end

interaction_energy(int::AbstractInteraction, levels::Tuple{Symbol,Symbol}, R₁, R₂) =
    notimplemented(:interaction_energy, int, levels, R₁, R₂)
interacting_levels(int::AbstractInteraction) = notimplemented(:interacting_levels, int)

const _ConfigPair = Tuple{Tuple{Symbol,Symbol},Tuple{Symbol,Symbol}}
interaction_couplings(::AbstractInteraction) = _ConfigPair[]
coupling_energy(int::AbstractInteraction, from, to, R₁, R₂) =
    notimplemented(:coupling_energy, int, from, to, R₁, R₂)
