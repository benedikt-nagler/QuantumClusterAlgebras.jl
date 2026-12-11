# Quantum ŷ-variables.
#
# The quantum seed quantizes the x-lattice: B̃ᵀΛ = (D | 0).  Restricting the
# form Λ to the sublattice spanned by the columns of B̃ gives
#
#     Λ_ŷ = B̃ᵀ Λ B̃ = (D | 0) · B̃ = D · B ,
#
# with B the mutable block of B̃.  `D·B` is skew for every skew-symmetrizable
# quiver (that is exactly the invariant d_i B_ij = −d_j B_ji), so it is a valid
# quantization of the ŷ-lattice in all types.
#
# Bridge to ClusterAlgebras' KS/dilogarithm layer: there the charge-lattice form
# is Λ_y = Bᵀ, which is skew only in the skew-symmetric case, where it equals
# −D·B.  The transport is Φ: X^α ↦ X^α, c(v) ↦ c(v⁻¹), an algebra *iso*
# T_Λ → T_{−Λ} (not an anti-iso: Φ(X^aX^b) = v^{−Λ(a,b)}X^{a+b} = Φ(X^a)Φ(X^b)),
# so factor order is preserved.  On this side Φ is exactly `bar`.
#
# Only the *initial* ŷ's are available.  At the initial seed every variable is a
# torus generator, so Ŷ_j = X^{B̃₀ e_j} is an exact monomial even though the
# exponent has mixed signs.  After mutation the frame variables are non-monomial
# Laurent elements, `inv` refuses them, and quantum FZ y-mutation would need
# (1 + v^a Ŷ_k)⁻¹; that needs a truncation or an Ore localization and is
# deliberately out of scope here.

"""
    lambda_matrix(T::QuantumTorus) → Matrix{Int}

The skew form `Λ` of the torus (a copy).
"""
lambda_matrix(T::QuantumTorus) = copy(T.lambda)

"""
    lattice_map(x::QuantumTorusElement, target::QuantumTorus, M::AbstractMatrix{Int})

Push `x` through the lattice map `α ↦ M α`: `X^α ↦ X^{Mα}` with coefficients
unchanged, from the torus of `x` into `target`.

This is an algebra homomorphism exactly when `Mᵀ Λ_target M = Λ_source`, since
`X^{Mα} X^{Mβ} = v^{αᵀ(MᵀΛ_target M)β} X^{M(α+β)}` must match
`X^α X^β = v^{Λ_source(α,β)} X^{α+β}`.  The identity is checked on every call and
violating it throws [`InvalidQuantization`](@ref) - which is what turns the
induced-form computation `B̃ᵀΛB̃ = D·B` into a runtime guarantee rather than only
a tested fact.
"""
function lattice_map(x::QuantumTorusElement, target::QuantumTorus,
                     M::AbstractMatrix{Int})
    size(M, 2) == nvariables(x.torus) || throw(TorusMismatch(
        "lattice map has $(size(M, 2)) columns; the source torus has rank " *
        "$(nvariables(x.torus))"))
    size(M, 1) == nvariables(target) || throw(TorusMismatch(
        "lattice map has $(size(M, 1)) rows; the target torus has rank " *
        "$(nvariables(target))"))
    transpose(M) * target.lambda * M == x.torus.lambda ||
        throw(InvalidQuantization(
            "MᵀΛM does not equal the source form, so α ↦ Mα is not an " *
            "algebra map"))
    out = Dict{Vector{Int}, _coeff_type(x)}()
    for (a, c) in x.terms
        g = M * a
        acc = get(out, g, nothing)
        newc = acc === nothing ? c : acc + c
        iszero(newc) ? delete!(out, g) : (out[g] = newc)
    end
    return _qt_elem(target, out)
end

"""
    quantum_y_torus(s::QuantumSeed) → QuantumTorus

The rank-`n` quantum torus of the ŷ-variables, with form `Λ_ŷ = D·B₀` (`D` the
symmetrizer, `B₀` the initial mutable exchange matrix).  It is the restriction
of the seed's form to the ŷ-sublattice, hence independent of the mutation path.
"""
function quantum_y_torus(s::QuantumSeed)
    p  = initial_pair(s)
    n  = n_mutable(p.quiver)
    B0 = exchange_matrix(p)[1:n, 1:n]
    return QuantumTorus([p.d[i] * B0[i, j] for i in 1:n, j in 1:n])
end

"""
    quantum_y_hat(s::QuantumSeed) → Vector{QuantumTorusElement}
    quantum_y_hat(s::QuantumSeed, j::Int) → QuantumTorusElement

The quantum ŷ-variables `Ŷ_j = X^{B̃₀ e_j}` of the **initial** seed, as exact
monomials of the seed's torus.  They q-commute by the induced form:
`Ŷ_i Ŷ_j = q^{(D·B₀)_{ij}} Ŷ_j Ŷ_i`, and their `v → 1` limit is the classical
`ŷ_j = ∏_i x_i^{B̃₀[i,j]}`.

Being read off the initial extended exchange matrix, they do not depend on the
mutation path; the ŷ's of a *mutated* seed are not available (see the module
comment).
"""
function quantum_y_hat(s::QuantumSeed)
    B0 = initial_exchange_matrix(s)
    return [monomial(s.torus, B0[:, j]) for j in axes(B0, 2)]
end

function quantum_y_hat(s::QuantumSeed, j::Int)
    B0 = initial_exchange_matrix(s)
    1 <= j <= size(B0, 2) || throw(ClusterAlgebras.InvalidVertex(j, size(B0, 2)))
    return monomial(s.torus, B0[:, j])
end

"""
    evaluate_y_hat(f::QuantumTorusElement, s::QuantumSeed) → QuantumTorusElement

Evaluate `f`, an element of [`quantum_y_torus`](@ref)`(s)`, at the quantum
ŷ-variables of `s`: the algebra map `Ŷ^α ↦ X^{B̃₀ α}` into the seed's torus.
It is a ring homomorphism because `B̃₀ᵀ Λ B̃₀ = Λ_ŷ` (checked by
[`lattice_map`](@ref)), which is what makes "a quantum F-polynomial evaluated at
the ŷ's" well defined.
"""
evaluate_y_hat(f::QuantumTorusElement, s::QuantumSeed) =
    lattice_map(f, s.torus, initial_exchange_matrix(s))
