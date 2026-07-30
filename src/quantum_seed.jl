"""
    QuantumSeed

A quantum seed: a current [`CompatiblePair`](@ref) together with all `m`
current quantum cluster variables, each stored as an exact element of the
**initial** quantum torus (the quantum Laurent phenomenon made structural).
Fields: `pair` (current `(B̃, Λ)`), `torus` (the initial torus, fixed along
the whole mutation orbit), `variables`, `mutation_path`.

Construct the initial seed with `QuantumSeed(p::CompatiblePair)` (variables
are the torus generators) or [`quantum_seed`](@ref) for the canonical
principal quantization of a quiver.  Mutate with [`mutate`](@ref); `s[k]`
returns the `k`-th variable.
"""
struct QuantumSeed{FT, VT, CT}
    pair::CompatiblePair
    torus::QuantumTorus{FT, VT}
    variables::Vector{QuantumTorusElement{FT, VT, CT}}
    mutation_path::Vector{Int}

    function QuantumSeed(pair::CompatiblePair, torus::QuantumTorus{FT, VT},
                         variables::Vector{QuantumTorusElement{FT, VT, CT}},
                         mutation_path::Vector{Int}) where {FT, VT, CT}
        m = pair.quiver.n_mutable + pair.quiver.n_frozen
        length(variables) == m || throw(InvalidQuantization(
            "a seed on $m vertices needs $m variables, got $(length(variables))"))
        nvariables(torus) == m || throw(InvalidQuantization(
            "torus rank $(nvariables(torus)) does not match the $m vertices"))
        for x in variables
            x.torus == torus || throw(TorusMismatch(
                "seed variable from a different quantum torus"))
        end
        return new{FT, VT, CT}(pair, torus, variables, copy(mutation_path))
    end
end

function QuantumSeed(p::CompatiblePair)
    T = QuantumTorus(p.lambda)
    return QuantumSeed(p, T, gens(T), Int[])
end

"""
    quantum_seed(q::Quiver) → QuantumSeed

The canonical principal quantization of a fully-mutable quiver: extend `q` by
`n` frozen vertices with principal coefficients (`B̃ = [B; I]`) and equip it
with the compatible form

    Λ = [ 0   −D ]
        [ D   BᵀD ],   D = diag(d),

where `d` is the quiver's symmetrizer - giving `B̃ᵀΛ = (D | 0)`.  Works for
any skew-symmetrizable exchange matrix; for skew-symmetric `B` it reduces to
`Λ = [0 −I; I Bᵀ]`.

Quivers that already carry frozen vertices are refused
([`InvalidQuantization`](@ref)): the canonical formula assumes the principal
extension, so supply your own form via `CompatiblePair(q, Λ)` instead.
"""
function quantum_seed(q::Quiver)
    q.n_frozen == 0 || throw(InvalidQuantization(
        "quantum_seed builds the canonical principal quantization of a " *
        "fully-mutable quiver; for quivers with frozen vertices construct " *
        "a CompatiblePair(quiver, Λ) directly"))
    n = q.n_mutable
    B_ext = zeros(Int, 2n, 2n)
    B_ext[1:n, 1:n] = q.B
    for i in 1:n
        B_ext[n + i, i] = 1
        B_ext[i, n + i] = -1
    end
    labels_ext = vcat(q.labels, ["y_" * l for l in q.labels])
    lambda = zeros(Int, 2n, 2n)
    for i in 1:n
        lambda[i, n + i] = -q.d[i]
        lambda[n + i, i] = q.d[i]
    end
    for i in 1:n, j in 1:n
        lambda[n + i, n + j] = q.B[j, i] * q.d[j]     # (BᵀD)[i,j]
    end
    pair = CompatiblePair(Quiver(B_ext, n, q.d, labels_ext), lambda)
    return QuantumSeed(pair)
end

"""
    quantum_cluster_variables(s::QuantumSeed) → Vector{QuantumTorusElement}

The mutable (non-frozen) quantum cluster variables of the seed.
"""
quantum_cluster_variables(s::QuantumSeed) =
    s.variables[1:s.pair.quiver.n_mutable]

"""
    lambda_matrix(s::QuantumSeed) → Matrix{Int}

The current skew form `Λ` of the seed's compatible pair (a copy).
"""
lambda_matrix(s::QuantumSeed) = copy(s.pair.lambda)

"""
    initial_quiver(s::QuantumSeed) → ClusterAlgebras.Quiver

The quiver of the seed the orbit started from, recovered by replaying the
mutation path backwards (mutation is involutive).  The seed's torus is the
quantum torus of *this* quiver, so every exponent vector produced by the
package is read in the initial frame.
"""
function initial_quiver(s::QuantumSeed)
    q0 = s.pair.quiver
    for k in reverse(s.mutation_path)
        q0 = mutate(q0, k)
    end
    return q0
end

"""
    initial_pair(s::QuantumSeed) → CompatiblePair

The compatible pair of the initial seed: [`initial_quiver`](@ref) together with
the torus form `Λ` (which is fixed along the orbit).  Because `CompatiblePair`
validates on construction, every call re-checks `B̃ᵀΛ = (D | 0)` for the
un-mutated `B̃`.
"""
initial_pair(s::QuantumSeed) = CompatiblePair(initial_quiver(s), s.torus.lambda)

"""
    initial_exchange_matrix(s::QuantumSeed) → Matrix{Int}

The initial extended exchange matrix `B̃₀` (`m × n`, mutable columns of the
initial quiver).  Its `j`-th column is the exponent of the quantum ŷ-variable
`Ŷ_j` (see [`quantum_y_hat`](@ref)).
"""
initial_exchange_matrix(s::QuantumSeed) = exchange_matrix(initial_pair(s))

Base.getindex(s::QuantumSeed, k::Int) = s.variables[k]
Base.length(s::QuantumSeed)           = length(s.variables)
Base.iterate(s::QuantumSeed)          = iterate(s.variables)
Base.iterate(s::QuantumSeed, state)   = iterate(s.variables, state)
Base.eltype(::Type{QuantumSeed{FT, VT, CT}}) where {FT, VT, CT} =
    QuantumTorusElement{FT, VT, CT}
