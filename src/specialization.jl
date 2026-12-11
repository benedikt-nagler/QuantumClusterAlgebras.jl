function _eval_coeff_at_one(c, F)
    if c isa AbstractAlgebra.FracElem
        r1 = evaluate(denominator(c), 1)
        iszero(r1) && throw(InvalidQuantization("coefficient $c has a pole at v = 1"))
        p1 = evaluate(numerator(c), 1)
        return F(p1) / F(r1)
    end
    return F(evaluate(c, 1))
end

"""
    classical_limit(x::QuantumTorusElement, cluster::AbstractVector)

Specialize `v = q^{1/2} → 1`: map `Σ_a c_a X^a` to
`Σ_a c_a|_{v=1} · ∏_i cluster[i]^{a_i}` in the (commutative) parent of the
supplied `cluster` - typically the cluster variables of a
`ClusterAlgebras.Seed`.
"""
function classical_limit(x::QuantumTorusElement, cluster::AbstractVector)
    length(cluster) == nvariables(x.torus) || throw(InvalidQuantization(
        "cluster has length $(length(cluster)); the torus has rank " *
        "$(nvariables(x.torus))"))
    isempty(cluster) && return isempty(x.terms) ? 0 : Int(evaluate(first(values(x.terms)), 1))
    out = zero(cluster[1])
    F = parent(out)
    for (a, c) in x.terms
        c1 = _eval_coeff_at_one(c, F)
        iszero(c1) && continue
        mono = one(cluster[1])
        for i in eachindex(cluster)
            a[i] == 0 && continue
            mono *= cluster[i]^a[i]
        end
        out += mono * c1
    end
    return out
end

"""
    classical_limit(s::QuantumSeed, target_seed::Seed) → Vector
    classical_limit(s::QuantumSeed) → Vector

The `v → 1` specialization of every variable of `s`, expressed in the
classical cluster algebra of `target_seed` (or `Seed(initial_quiver(s))` when
omitted).  For any mutation path, this equals the classical cluster of
`mutate(Seed(q₀), path)` entrywise.
"""
function classical_limit(s::QuantumSeed, target_seed::Seed)
    cl = ClusterAlgebras.cluster(target_seed)
    return [classical_limit(x, cl) for x in s.variables]
end

classical_limit(s::QuantumSeed) = classical_limit(s, Seed(initial_quiver(s)))
