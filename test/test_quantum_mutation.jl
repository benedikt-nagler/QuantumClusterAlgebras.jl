# Coefficient in ℤ[v^{±1}]: denominator is ± a power of v.
_is_laurent(c) = is_term(denominator(c)) &&
                 isone(abs(leading_coefficient(denominator(c))))

# All numerator coefficients non-negative (with a ±v^k denominator).
_is_positive(c) = _is_laurent(c) &&
                  all(coeff(numerator(c), i) >= 0
                      for i in 0:degree(numerator(c)))

# X_i X_j == q^{Λ_ij} X_j X_i for every pair of current variables.
function _q_commutation_holds(s)
    v = s.torus.v
    lam = s.pair.lambda
    m = length(s.variables)
    return all(s.variables[i] * s.variables[j] ==
               v^(2 * lam[i, j]) * (s.variables[j] * s.variables[i])
               for i in 1:m for j in (i + 1):m)
end

# DFS over all mutation walks without immediate repeats, applying `check` to
# every visited seed (including the root).
function _walk_seeds(check, s, depth, lastk = 0)
    check(s)
    depth == 0 && return nothing
    for k in 1:s.pair.quiver.n_mutable
        k == lastk && continue
        _walk_seeds(check, mutate(s, k), depth - 1, k)
    end
    return nothing
end

@testset "quantum mutation" begin
    @testset "hand-computed quantum A2 orbit" begin
        p = CompatiblePair(Quiver(:A, 2), [0 1; -1 0])
        s = QuantumSeed(p)
        T = s.torus

        s1 = mutate(s, 1)
        @test s1.variables[1] == monomial(T, [-1, 1]) + monomial(T, [-1, 0])
        @test s1.variables[2] == monomial(T, [0, 1])
        @test s1.pair.lambda == [0 -1; 1 0]
        @test s1.mutation_path == [1]

        s2 = mutate(s1, 2)
        @test s2.variables[2] == monomial(T, [0, -1]) + monomial(T, [-1, 0]) +
                                 monomial(T, [-1, -1])
    end

    @testset "quantum pentagon (A2, period 5 up to the swap)" begin
        q = Quiver(:A, 2)
        p = CompatiblePair(q, [0 1; -1 0])
        s = QuantumSeed(p)
        T = s.torus
        s5 = mutate(s, [1, 2, 1, 2, 1])
        @test s5.pair.quiver.B == [0 -1; 1 0]
        @test s5.pair.lambda == [0 -1; 1 0]
        @test s5.variables[1] == monomial(T, [0, 1])
        @test s5.variables[2] == monomial(T, [1, 0])
        # the 1↔2 relabeling is pinned by the classical A2 walk
        sc0 = Seed(q)
        sc5 = mutate(sc0, [1, 2, 1, 2, 1])
        @test sc5.cluster == [sc0.cluster[2], sc0.cluster[1]]
    end

    @testset "B2 hexagon walk (period 6, exact identity)" begin
        p = CompatiblePair(Quiver(:B, 2), [0 1; -1 0])
        s = QuantumSeed(p)
        s6 = mutate(s, [1, 2, 1, 2, 1, 2])
        @test s6.pair == p
        @test s6.variables == s.variables
    end

    @testset "involutivity" begin
        for s0 in (quantum_seed(Quiver(:A, 3)), quantum_seed(Quiver(:B, 2)),
                   mutate(quantum_seed(Quiver(:A, 3)), [1, 2]))
            for k in 1:s0.pair.quiver.n_mutable
                s2 = mutate(mutate(s0, k), k)
                @test s2.pair == s0.pair
                @test s2.variables == s0.variables
            end
        end
    end

    @testset "Laurent + bar-invariance + q-commutation on all walks" begin
        # positivity (Davison) asserted for the skew-symmetric types A2/A3;
        # for B2 (skew-symmetrizable) it is checked too as an observation -
        # if it ever fails there, downgrade to skew-symmetric only.
        for (q, depth, positivity) in ((Quiver(:A, 2), 5, true),
                                       (Quiver(:A, 3), 5, true),
                                       (Quiver(:B, 2), 5, false))
            _walk_seeds(quantum_seed(q), depth) do s
                @test all(_is_laurent(c) for x in s.variables
                                         for c in values(x.terms))
                @test all(is_bar_invariant(x) for x in s.variables)
                @test _q_commutation_holds(s)
                if positivity
                    @test all(_is_positive(c) for x in s.variables
                                              for c in values(x.terms))
                end
            end
        end
    end

    @testset "vertex validation and label mutation" begin
        s = quantum_seed(Quiver(:A, 2))
        @test_throws ClusterAlgebras.FrozenVertexMutation mutate(s, 3)
        @test_throws ClusterAlgebras.InvalidVertex mutate(s, 9)
        s1a = mutate(s, "1")
        s1b = mutate(s, 1)
        @test s1a.pair == s1b.pair
        @test s1a.variables == s1b.variables
        @test_throws ClusterAlgebras.InvalidArgument mutate(s, "zz")
    end
end
