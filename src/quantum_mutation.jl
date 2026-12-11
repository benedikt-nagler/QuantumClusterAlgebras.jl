# Quantum seed mutation (Berenstein–Zelevinsky).  The new variable comes from
# the quantum exchange relation
#
#     X'_k = M(−e_k + Σ_i [b_ik]_+ e_i) + M(−e_k + Σ_i [−b_ik]_+ e_i),
#
# with M the CURRENT toric frame.  Since the current variables pairwise
# q-commute with exponents given by the current Λ, the frame monomial M(p)
# for p ≥ 0 is the normalized ordered product
#
#     M(p) = v^{−Σ_{a<b} p_a p_b Λ_{ab}} · Y₁^{p₁} ⋯ Y_m^{p_m},
#
# and M(p − e_k) = v^{Λ(p, e_k)} · M(p) · Y_k⁻¹ (the frame is itself a based
# quantum torus for Λ).  The inverse Y_k⁻¹ sits on the RIGHT, so the sum N of
# the two positive parts is resolved by exact right division - whose success
# is precisely the quantum Laurent phenomenon.

"""
    mutate(s::QuantumSeed, k::Int) → QuantumSeed
    mutate(s::QuantumSeed, ks::AbstractVector{Int})
    mutate(s::QuantumSeed, label::String)

Berenstein–Zelevinsky quantum seed mutation at mutable vertex `k`: the
compatible pair mutates by `mutate(::CompatiblePair, k)`, and the `k`-th
variable is replaced via the quantum exchange relation, evaluated exactly in
the initial quantum torus by [`divexact_right`](@ref).  Mutation is
involutive and every produced variable is bar-invariant with Laurent
coefficients.  A vector applies mutations left to right; a string mutates at
the vertex with that label.
"""
function ClusterAlgebras.mutate(s::QuantumSeed, k::Int)
    pair_new = mutate(s.pair, k)              # validates k (quiver errors)
    q = s.pair.quiver
    m = nvertices(q)
    lam = s.pair.lambda
    b = ClusterAlgebras.exchange_matrix(q)[:, k]
    pplus  = [i == k ? 0 : max(b[i], 0)  for i in 1:m]
    pminus = [i == k ? 0 : max(-b[i], 0) for i in 1:m]
    v = s.torus.v
    N = v^_dot_col(lam, pplus, k)  * _frame_monomial(s, pplus) +
        v^_dot_col(lam, pminus, k) * _frame_monomial(s, pminus)
    xk = divexact_right(N, s.variables[k])
    variables = copy(s.variables)
    variables[k] = xk
    return QuantumSeed(pair_new, s.torus, variables, vcat(s.mutation_path, k), s.init_pair)
end

# Λ(p, e_k) = Σ_i p_i Λ[i, k]
function _dot_col(lam::Matrix{Int}, p::Vector{Int}, k::Int)
    s = Int128(0)
    for i in eachindex(p)
        s += Int128(p[i]) * Int128(lam[i, k])
    end
    return Int(s)
end

# Normalized (bar-invariant) toric-frame monomial on the current variables,
# for p ≥ 0:  X̃^p = v^{−Σ_{a<b} p_a p_b Λ_{ab}} · Y₁^{p₁} ⋯ Y_m^{p_m}.
function _frame_monomial(s::QuantumSeed, p::Vector{Int})
    lam = s.pair.lambda
    m = length(p)
    corr = Int128(0)
    for a in 1:m, b in (a + 1):m
        corr += Int128(p[a]) * Int128(p[b]) * Int128(lam[a, b])
    end
    z = one(s.torus)
    for i in 1:m
        p[i] == 0 && continue
        z = z * s.variables[i]^p[i]
    end
    return s.torus.v^(-Int(corr)) * z
end

ClusterAlgebras.mutate(x::Union{CompatiblePair, QuantumSeed},
                       ks::AbstractVector{<:Integer}) =
    foldl((acc, k) -> mutate(acc, Int(k)), ks; init = x)

function ClusterAlgebras.mutate(p::CompatiblePair, label::AbstractString)
    qlabs = labels(p.quiver)
    k = findfirst(==(label), qlabs)
    k === nothing && throw(ClusterAlgebras.InvalidArgument(
        "no vertex with label \"$label\"; valid labels: $qlabs"))
    return mutate(p, k)
end

function ClusterAlgebras.mutate(s::QuantumSeed, label::AbstractString)
    qlabs = labels(s.pair.quiver)
    k = findfirst(==(label), qlabs)
    k === nothing && throw(ClusterAlgebras.InvalidArgument(
        "no vertex with label \"$label\"; valid labels: $qlabs"))
    return mutate(s, k)
end
