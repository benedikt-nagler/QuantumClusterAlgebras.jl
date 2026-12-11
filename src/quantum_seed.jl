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
struct QuantumSeed{RT, VT}
    pair::CompatiblePair
    torus::QuantumTorus{RT, VT}
    variables::Vector{QuantumTorusElement{RT, VT}}
    mutation_path::Vector{Int}
    init_pair::CompatiblePair

    function QuantumSeed(pair::CompatiblePair, torus::QuantumTorus{RT, VT},
                         variables::Vector{QuantumTorusElement{RT, VT}},
                         mutation_path::Vector{Int},
                         init_pair::CompatiblePair) where {RT, VT}
        m = nvertices(pair.quiver)
        length(variables) == m || throw(InvalidQuantization(
            "a seed on $m vertices needs $m variables, got $(length(variables))"))
        nvariables(torus) == m || throw(InvalidQuantization(
            "torus rank $(nvariables(torus)) does not match the $m vertices"))
        for x in variables
            x.torus == torus || throw(TorusMismatch(
                "seed variable from a different quantum torus"))
        end
        return new{RT, VT}(pair, torus, copy(variables), copy(mutation_path), init_pair)
    end
end

function QuantumSeed(pair::CompatiblePair, torus::QuantumTorus{RT, VT},
                     variables::Vector{QuantumTorusElement{RT, VT}},
                     mutation_path::Vector{Int}) where {RT, VT}
    q0 = pair.quiver
    for k in reverse(mutation_path)
        q0 = mutate(q0, k)
    end
    init_pair = isempty(mutation_path) ? pair : CompatiblePair(q0, torus.lambda)
    return QuantumSeed(pair, torus, variables, mutation_path, init_pair)
end

function QuantumSeed(p::CompatiblePair)
    T = QuantumTorus(p.lambda)
    return QuantumSeed(p, T, gens(T), Int[], p)
end

Base.:(==)(a::QuantumSeed, b::QuantumSeed) =
    a.pair == b.pair && a.torus == b.torus && a.variables == b.variables &&
    a.init_pair == b.init_pair

Base.hash(s::QuantumSeed, h::UInt) =
    hash(s.init_pair, hash(s.variables, hash(s.torus, hash(s.pair, hash(:QuantumSeed, h)))))

pair(s::QuantumSeed) = s.pair
torus(s::QuantumSeed) = s.torus
ClusterAlgebras.quiver(s::QuantumSeed) = s.pair.quiver
ClusterAlgebras.mutation_path(s::QuantumSeed) = copy(s.mutation_path)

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
    n_frozen(q) == 0 || throw(InvalidQuantization(
        "quantum_seed builds the canonical principal quantization of a " *
        "fully-mutable quiver; for quivers with frozen vertices construct " *
        "a CompatiblePair(quiver, Λ) directly"))
    n = n_mutable(q)
    B = ClusterAlgebras.exchange_matrix(q)
    d = ClusterAlgebras.symmetrizers(q)
    qlabs = labels(q)
    B_ext = zeros(Int, 2n, 2n)
    B_ext[1:n, 1:n] = B
    for i in 1:n
        B_ext[n + i, i] = 1
        B_ext[i, n + i] = -1
    end
    labels_ext = vcat(qlabs, ["y_" * l for l in qlabs])
    lambda = zeros(Int, 2n, 2n)
    for i in 1:n
        lambda[i, n + i] = -d[i]
        lambda[n + i, i] = d[i]
    end
    for i in 1:n, j in 1:n
        lambda[n + i, n + j] = Base.checked_mul(B[j, i], d[j])     # (BᵀD)[i,j]
    end
    p = CompatiblePair(Quiver(B_ext, n, d, labels_ext), lambda)
    return QuantumSeed(p)
end

"""
    quantum_cluster_variables(s::QuantumSeed) → Vector{QuantumTorusElement}

The mutable (non-frozen) quantum cluster variables of the seed.
"""
quantum_cluster_variables(s::QuantumSeed) =
    s.variables[1:n_mutable(s.pair.quiver)]

"""
    lambda_matrix(s::QuantumSeed) → Matrix{Int}

The current skew form `Λ` of the seed's compatible pair (a copy).
"""
lambda_matrix(s::QuantumSeed) = copy(s.pair.lambda)

"""
    initial_quiver(s::QuantumSeed) → ClusterAlgebras.Quiver

The quiver of the seed the orbit started from (O(1), cached on the seed).
"""
initial_quiver(s::QuantumSeed) = s.init_pair.quiver

"""
    initial_pair(s::QuantumSeed) → CompatiblePair

The compatible pair of the initial seed (O(1), cached on the seed).
"""
initial_pair(s::QuantumSeed) = s.init_pair

"""
    initial_exchange_matrix(s::QuantumSeed) → Matrix{Int}

The initial extended exchange matrix `B̃₀` (`m × n`, mutable columns of the
initial quiver).  Its `j`-th column is the exponent of the quantum ŷ-variable
`Ŷ_j` (see [`quantum_y_hat`](@ref)).
"""
initial_exchange_matrix(s::QuantumSeed) = exchange_matrix(s.init_pair)

Base.getindex(s::QuantumSeed, k::Int) = s.variables[k]
Base.length(s::QuantumSeed)           = length(s.variables)
Base.firstindex(s::QuantumSeed)       = firstindex(s.variables)
Base.lastindex(s::QuantumSeed)        = lastindex(s.variables)
Base.eachindex(s::QuantumSeed)        = eachindex(s.variables)
Base.iterate(s::QuantumSeed)          = iterate(s.variables)
Base.iterate(s::QuantumSeed, state)   = iterate(s.variables, state)
Base.eltype(::Type{QuantumSeed{RT, VT}}) where {RT, VT} =
    QuantumTorusElement{RT, VT}
