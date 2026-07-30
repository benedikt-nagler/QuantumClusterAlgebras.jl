# Quantum F-polynomials and the quantum separation formula (Tran,
# "F-polynomials in quantum cluster algebras", arXiv:0904.3291).
#
# For the canonical principal quantization the extended exchange matrix is
# B̃₀ = [B₀; I], so the ŷ-embedding ι: Ŷ^α ↦ X^{B̃₀α} sends α to (B₀α; α).  Pairing
# it with a g-vector monomial X^{g̃} (g̃ = (g; 0)) gives
#
#     ι(Ŷ^α) · X^{g̃} = v^{Λ(B̃₀α, g̃)} X^{(g + B₀α, α)} .
#
# Hence in the normalized basis the y-block of a term of a quantum cluster
# variable IS its ŷ-multidegree α, and the x-block is forced to g + B₀α.  The
# map term ↦ α is therefore injective on the support, the α = 0 term is the
# g-vector monomial, and the quantum separation formula is a relabelling of the
# quantum Laurent expansion the seed already carries: no separate recursion, no
# extra state on QuantumSeed, and no free normalization to guess.
#
# Normalization: f_α is the coefficient of the NORMALIZED basis monomial
# X^{B̃₀α + g̃}.  With that choice F^q is bar-invariant on the nose, because the
# quantum cluster variable is and `bar` acts coefficientwise.  Dividing instead
# by the g-vector monomial on the right (`divexact_right(X_k, X^{g̃})`) rescales
# f_α by v^{−Λ(B̃₀α, g̃)}, twisting bar-invariance; that variant is recorded as a
# cross-identity in the tests rather than as the definition.

# The canonical principal quantization has B̃₀ = [B₀; I] on 2n vertices.  Only
# then are g-vectors and F-polynomials defined (the classical layer refuses
# seeds with frozen vertices for the same reason).
function _principal_data(s::QuantumSeed)
    p = initial_pair(s)
    n = p.quiver.n_mutable
    m = n + p.quiver.n_frozen
    B0 = exchange_matrix(p)
    (m == 2n && B0[(n + 1):m, :] == [i == j ? 1 : 0 for i in 1:n, j in 1:n]) ||
        throw(InvalidQuantization(
            "quantum F-polynomials and g-vectors need the canonical principal " *
            "quantization (2n vertices with an identity coefficient block); " *
            "this seed has $m vertices with $n mutable"))
    return n, B0
end

# The unique term of X_k whose y-block vanishes: its exponent is the extended
# g-vector g̃_k = (g_k; 0).  Existence, uniqueness and coefficient 1 are the
# separation phenomenon, so they are checked rather than assumed.
function _g_exponent(s::QuantumSeed, k::Int, n::Int)
    x = s.variables[k]
    hits = [a for a in keys(x.terms) if all(iszero, @view a[(n + 1):(2n)])]
    length(hits) == 1 || throw(InvalidQuantization(
        "variable $k has $(length(hits)) terms of y-degree 0; the separation " *
        "phenomenon requires exactly one"))
    g = hits[1]
    isone(x.terms[g]) || throw(InvalidQuantization(
        "the y-degree-0 term of variable $k has coefficient $(x.terms[g]), " *
        "not 1; F^q would not have constant term 1"))
    return g
end

_check_mutable(s::QuantumSeed, k::Int, n::Int) =
    1 <= k <= n || throw(ClusterAlgebras.InvalidVertex(k, length(s.variables)))

"""
    quantum_g_vector(s::QuantumSeed, k::Int) → Vector{Int}
    quantum_g_vectors(s::QuantumSeed) → Vector{Vector{Int}}
    quantum_gmatrix(s::QuantumSeed) → Matrix{Int}

The g-vector of the `k`-th quantum cluster variable: the x-block of the unique
term of `X_k` with vanishing y-degree.  There is no `v` in it - a g-vector is an
exponent of the initial torus, and the whole quantum deformation sits in the
coefficients of [`quantum_f_polynomial`](@ref).  `quantum_gmatrix` collects the
g-vectors as columns, matching the classical `ClusterAlgebras.gmatrix`.

Requires the canonical principal quantization from [`quantum_seed`](@ref).
"""
function quantum_g_vector(s::QuantumSeed, k::Int)
    n, _ = _principal_data(s)
    _check_mutable(s, k, n)
    return _g_exponent(s, k, n)[1:n]
end

function quantum_g_vectors(s::QuantumSeed)
    n, _ = _principal_data(s)
    return [_g_exponent(s, k, n)[1:n] for k in 1:n]
end

function quantum_gmatrix(s::QuantumSeed)
    gs = quantum_g_vectors(s)
    return reduce(hcat, gs)
end

"""
    quantum_f_polynomial(s::QuantumSeed, k::Int) → QuantumTorusElement
    quantum_f_polynomials(s::QuantumSeed) → Vector{QuantumTorusElement}

The quantum F-polynomial of the `k`-th quantum cluster variable (Tran), as an
element of [`quantum_y_torus`](@ref)`(s)` supported in `ℤ_{≥0}^n` with constant
term 1.  Its `v → 1` limit is the classical F-polynomial of
`ClusterAlgebras.f_polynomial`, and together with [`quantum_g_vector`](@ref) it
reconstructs the variable through [`quantum_separation_formula`](@ref).

Polynomiality and the constant term are theorems, so they are verified while
reading the coefficients off and reported as [`InvalidQuantization`](@ref)
rather than silently accepted.  Requires the canonical principal quantization.
"""
function quantum_f_polynomial(s::QuantumSeed, k::Int)
    n, B0 = _principal_data(s)
    _check_mutable(s, k, n)
    return _f_polynomial(s, k, n, B0)
end

function quantum_f_polynomials(s::QuantumSeed)
    n, B0 = _principal_data(s)
    return [_f_polynomial(s, k, n, B0) for k in 1:n]
end

function _f_polynomial(s::QuantumSeed, k::Int, n::Int, B0::Matrix{Int})
    x  = s.variables[k]
    g  = _g_exponent(s, k, n)
    Bm = B0[1:n, :]
    terms = Dict{Vector{Int}, _coeff_type(x)}()
    for (a, c) in x.terms
        alpha = a[(n + 1):(2n)]
        all(>=(0), alpha) || throw(InvalidQuantization(
            "variable $k has a term of ŷ-degree $alpha; F^q would not be " *
            "polynomial in the ŷ's"))
        a[1:n] == g[1:n] + Bm * alpha || throw(InvalidQuantization(
            "variable $k has a term whose x-block $(a[1:n]) is not " *
            "g + B₀α = $(g[1:n] + Bm * alpha); the separation phenomenon fails"))
        terms[alpha] = c
    end
    return QuantumTorusElement(quantum_y_torus(s), terms)
end

"""
    quantum_separation_formula(s::QuantumSeed, k::Int) → QuantumTorusElement

Rebuild the `k`-th quantum cluster variable from its g-vector and quantum
F-polynomial,

    X_k = Σ_α f_α · X^{B̃₀ α + g̃_k}   (normalized basis, g̃_k = (g_k; 0)),

the quantum analogue of the Fomin-Zelevinsky separation of additions.  Equality
with `s.variables[k]` is the milestone's headline identity, and is exercised as
an oracle over whole mutation walks.
"""
function quantum_separation_formula(s::QuantumSeed, k::Int)
    n, B0 = _principal_data(s)
    _check_mutable(s, k, n)
    g = _g_exponent(s, k, n)
    f = _f_polynomial(s, k, n, B0)
    out = zero(s.torus)
    for (alpha, c) in f.terms
        out += c * monomial(s.torus, B0 * alpha + g)
    end
    return out
end
