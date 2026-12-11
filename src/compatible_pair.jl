# Berenstein–Zelevinsky compatible pairs (B̃, Λ) and their mutation. [BZ05] §3
# Convention ledger (each item pinned by an oracle in test_compatible_pair.jl):
#   • B̃ = quiver.B[:, 1:n] - the m×n extended exchange matrix in
#     ClusterAlgebras.jl's orientation (B[i,j] > 0 means arrows i → j; the
#     exchange relation reads column k).
#   • Compatibility: B̃ᵀΛ = (D | 0) with D = diag(d) positive - the standard
#     BZ sign.  D is DERIVED from the pair, and coincides with the quiver's
#     symmetrizer.
#   • Mutation: B̃' by Fomin–Zelevinsky matrix mutation (delegated to
#     ClusterAlgebras.mutate), Λ' = E_εᵀ Λ E_ε - independent of ε = ±1.
#   • The +D sign is kept deliberately, and does NOT have to agree with the skew
#     form the cluster core puts on the *charge* lattice (`ks_dilog.jl` uses
#     Λ = −D·B).  The two live on different lattices: D·B is skew for every
#     skew-symmetrizable B, whereas Bᵀ alone is skew only in the simply-laced
#     case, so +D is the convention that extends past B₂/G₂/F₄.  The bridge to
#     the core's ordered words is Φ = bar, an algebra isomorphism, so factor
#     order survives the crossing - nothing has to be reversed.

"""
    CompatiblePair(q::Quiver, Λ::Matrix{Int})

A compatible pair in the sense of Berenstein–Zelevinsky: the quiver's extended
exchange matrix `B̃` (all `m` vertices × the `n` mutable columns) together with
a skew-symmetric `m×m` integer form `Λ` satisfying `B̃ᵀΛ = (D | 0)` with `D` a
positive diagonal matrix.  `D` is derived and stored as the vector `d`; it
always symmetrizes the principal part of `B̃`.

Throws [`IncompatiblePair`](@ref) naming the violated condition.  Mutate with
[`mutate`](@ref); compatibility is preserved with the same `D`.
"""
struct CompatiblePair
    quiver::Quiver
    lambda::Matrix{Int}
    d::Vector{Int}

    function CompatiblePair(q::Quiver, lambda::Matrix{Int})
        err, P = _compatibility_check(q, lambda)
        err === nothing || throw(err)
        n = n_mutable(q)
        return new(q, copy(lambda), Int[Int(P[i, i]) for i in 1:n])
    end
end

function _compatibility_check(q::Quiver, lambda::Matrix{Int})
    m = nvertices(q)
    n = n_mutable(q)
    size(lambda) == (m, m) || return IncompatiblePair(
        "Λ must be $m×$m for a quiver on $m vertices, got $(size(lambda))"), nothing
    for i in 1:m, j in i:m
        lambda[i, j] == -lambda[j, i] || return IncompatiblePair(
            "Λ is not skew-symmetric at ($i,$j)"), nothing
    end
    B = exchange_matrix(q)
    P = transpose(Int128.(B[:, 1:n])) * Int128.(lambda)
    for i in 1:n, j in (n + 1):m
        P[i, j] == 0 || return IncompatiblePair(
            "(B̃ᵀΛ)[$i,$j] = $(P[i, j]) ≠ 0 on a frozen column - B̃ᵀΛ must be (D | 0)"), nothing
    end
    for i in 1:n, j in 1:n
        i == j && continue
        P[i, j] == 0 || return IncompatiblePair(
            "(B̃ᵀΛ)[$i,$j] = $(P[i, j]) ≠ 0 off the diagonal - B̃ᵀΛ must be (D | 0)"), nothing
    end
    for i in 1:n
        P[i, i] > 0 || return IncompatiblePair(
            "(B̃ᵀΛ)[$i,$i] = $(P[i, i]) ≤ 0 - D must be positive"), nothing
    end
    return nothing, P
end

_compatibility_violation(q::Quiver, lambda::Matrix{Int}) = _compatibility_check(q, lambda)[1]

"""
    is_compatible_pair(q::Quiver, Λ::Matrix{Int}) → Bool

Whether `(B̃, Λ)` is a Berenstein–Zelevinsky compatible pair
(see [`CompatiblePair`](@ref)).
"""
is_compatible_pair(q::Quiver, lambda::Matrix{Int}) =
    _compatibility_violation(q, lambda) === nothing

"""
    exchange_matrix(p::CompatiblePair) → Matrix{Int}

The `m×n` extended exchange matrix `B̃` (a copy).
"""
ClusterAlgebras.exchange_matrix(p::CompatiblePair) =
    ClusterAlgebras.exchange_matrix(p.quiver)[:, 1:n_mutable(p.quiver)]

"""
    lambda_matrix(p::CompatiblePair) → Matrix{Int}

The skew form `Λ` (a copy).
"""
lambda_matrix(p::CompatiblePair) = copy(p.lambda)

"""
    symmetrizers(p::CompatiblePair) → Vector{Int}

The diagonal of `D = B̃ᵀΛ` restricted to the mutable block - the positive
integers `d` that symmetrize the principal part of `B̃`.
"""
ClusterAlgebras.symmetrizers(p::CompatiblePair) = copy(p.d)

Base.:(==)(p::CompatiblePair, r::CompatiblePair) =
    p.quiver == r.quiver && p.lambda == r.lambda
Base.hash(p::CompatiblePair, h::UInt) = hash(p.lambda, hash(p.quiver, h))

# BZ elementary matrices: B̃' = E_ε B̃ F_ε and Λ' = E_εᵀ Λ E_ε, entries read
# from the CURRENT B̃.  E_ε is m×m (acts on rows/vertices), F_ε is n×n (acts
# on mutable columns).
function _bz_E(q::Quiver, k::Int, eps::Int)
    m = nvertices(q)
    B = ClusterAlgebras.exchange_matrix(q)
    E = zeros(Int, m, m)
    for i in 1:m
        E[i, i] = 1
    end
    E[k, k] = -1
    for i in 1:m
        i == k && continue
        E[i, k] = max(0, -eps * B[i, k])
    end
    return E
end

function _bz_F(q::Quiver, k::Int, eps::Int)
    n = n_mutable(q)
    B = ClusterAlgebras.exchange_matrix(q)
    Fm = zeros(Int, n, n)
    for j in 1:n
        Fm[j, j] = 1
    end
    Fm[k, k] = -1
    for j in 1:n
        j == k && continue
        Fm[k, j] = max(0, eps * B[k, j])
    end
    return Fm
end

function _checked_int_matrix(M::Matrix{Int128})
    out = Matrix{Int}(undef, size(M))
    for idx in eachindex(M)
        x = M[idx]
        (typemin(Int) <= x <= typemax(Int)) ||
            throw(OverflowError("mutated compatible-pair Λ entry $x exceeds Int"))
        out[idx] = Int(x)
    end
    return out
end

function ClusterAlgebras.mutate(p::CompatiblePair, k::Int)
    q_new = mutate(p.quiver, k)
    E = Int128.(_bz_E(p.quiver, k, 1))
    lam_new = _checked_int_matrix(transpose(E) * Int128.(p.lambda) * E)
    return CompatiblePair(q_new, lam_new)
end
