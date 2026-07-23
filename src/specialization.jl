"""
    classical_limit(x::QuantumTorusElement, cluster::Vector)

Specialize `v = q^{1/2} → 1`: map `Σ_a c_a X^a` to
`Σ_a c_a|_{v=1} · ∏_i cluster[i]^{a_i}` in the (commutative) parent of the
supplied `cluster` - typically the cluster variables of a
`ClusterAlgebras.Seed`.  Throws [`InvalidQuantization`](@ref) if a
coefficient has a pole at `v = 1` (never the case for genuine quantum
cluster variables, whose coefficients are Laurent in `v`).
"""
function classical_limit(x::QuantumTorusElement, cluster::Vector)
    length(cluster) == nvariables(x.torus) || throw(InvalidQuantization(
        "cluster has length $(length(cluster)); the torus has rank " *
        "$(nvariables(x.torus))"))
    out = zero(cluster[1])
    F = parent(out)
    for (a, c) in x.terms
        r1 = evaluate(denominator(c), 1)
        iszero(r1) && throw(InvalidQuantization(
            "coefficient $c has a pole at v = 1"))
        p1 = evaluate(numerator(c), 1)
        mono = one(cluster[1])
        for i in eachindex(cluster)
            a[i] == 0 && continue
            mono *= cluster[i]^a[i]
        end
        out += mono * F(p1) / F(r1)
    end
    return out
end

"""
    classical_limit(s::QuantumSeed) → Vector

The `v → 1` specialization of every variable of `s`, expressed in the
classical cluster algebra: builds `ClusterAlgebras.Seed` on the seed's
**initial** quiver (recovered by reversing the mutation path - mutation is
involutive) and maps each quantum variable through its initial cluster.  For
any mutation path, this equals the classical cluster of
`mutate(Seed(q₀), path)` entrywise.
"""
function classical_limit(s::QuantumSeed)
    q0 = s.pair.quiver
    for k in reverse(s.mutation_path)
        q0 = mutate(q0, k)
    end
    s_cl = Seed(q0)
    return [classical_limit(x, s_cl.cluster) for x in s.variables]
end
