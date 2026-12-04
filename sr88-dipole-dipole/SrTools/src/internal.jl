"""
    InternalModel

Which internal levels of each atom are kept. The first two levels are always the
qubit, `:g0` = ³P₂ m = −2 and `:g1` = ³P₂ m = +2.
"""
abstract type InternalModel end

"Qubit levels only: `[:g0, :g1]`."
struct QubitOnly <: InternalModel end

"Qubit plus extra levels, e.g. `InternalLevels([:g0, :g1, :e])`."
struct InternalLevels <: InternalModel
    labels::Vector{Symbol}
    function InternalLevels(labels::Vector{Symbol})
        labels[1:2] == [:g0, :g1] ||
            throw(ArgumentError("the first two levels must be :g0 and :g1"))
        new(labels)
    end
end

levels(::QubitOnly) = [:g0, :g1]
levels(m::InternalLevels) = m.labels
nlevels(m::InternalModel) = length(levels(m))

"Labels of the four computational inputs, in the order |00⟩, |01⟩, |10⟩, |11⟩."
computational_labels() = ["00", "01", "10", "11"]

"""
    config_label(a, b) -> String

Name of the two-atom configuration (atom 1 in `a`, atom 2 in `b`): the two labels joined,
`"g1f"` for (:g1, :f). Keys of `internal_populations` and the `labels` of
`two_level_view` use it. `config_levels` splits it back.
"""
config_label(a, b) = string(a, b)

"""
    config_levels(label, levels) -> (a, b)

The two levels (Symbols from `levels`) whose `config_label` is `label`. Throws if no
pair, or more than one pair, matches.
"""
function config_levels(s::AbstractString, lv)
    m = [(a, b) for a in lv for b in lv if config_label(a, b) == s]
    length(m) == 1 || throw(ArgumentError("configuration \"$s\" splits $(length(m)) ways over levels $lv"))
    return m[1]
end
