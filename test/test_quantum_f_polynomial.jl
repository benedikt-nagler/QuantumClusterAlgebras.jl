# ClusterAlgebras.jl's principal seed on the same quiver and mutation path, for
# the classical limits.  The quantum seed carries the principal extension inside
# its quiver, so the comparison partner is `extend(Seed(q))`.
_classical_principal(q, path) = mutate(extend(Seed(q)), path)

# The generators y₁,…,yₙ of ClusterAlgebras.jl's F-polynomial ring, lifted to its
# fraction field (which is the parent `classical_limit` will build from them).
function _y_generators(sc)
    Fy = sc.coeffs.yring
    return [Fy(g) for g in gens(base_ring(Fy))]
end

@testset "quantum F-polynomials" begin

    # F1 - the base case.
    @testset "initial seed" begin
        for (letter, rank) in ((:A, 2), (:A, 3), (:B, 2), (:G, 2))
            q = Quiver(letter, rank)
            s = quantum_seed(q)
            n = q.n_mutable
            Ty = quantum_y_torus(s)
            for k in 1:n
                @test quantum_f_polynomial(s, k) == one(Ty)
                @test quantum_g_vector(s, k) == [i == k ? 1 : 0 for i in 1:n]
            end
            @test quantum_gmatrix(s) == [i == j ? 1 : 0 for i in 1:n, j in 1:n]
        end
    end

    # F2 - the headline theorem: the quantum separation formula reconstructs
    # every quantum cluster variable, over whole mutation walks.
    # F3 - F^q is a polynomial in the ŷ's with constant term 1.
    # F4 - and it is bar-invariant in this normalization.
    # F8 - its coefficients are Laurent, and positive in the A types.
    @testset "separation formula over mutation walks" begin
        for (letter, rank, depth) in ((:A, 2, 5), (:A, 3, 4), (:B, 2, 4))
            q = Quiver(letter, rank)
            s = quantum_seed(q)
            n = q.n_mutable
            Ty = quantum_y_torus(s)
            @testset "$letter$rank" begin
                _walk_seeds(s, depth) do t
                    fs = quantum_f_polynomials(t)
                    for k in 1:n
                        f = fs[k]
                        @test f == quantum_f_polynomial(t, k)
                        # F2
                        @test quantum_separation_formula(t, k) == t.variables[k]
                        # F3
                        @test all(α -> all(>=(0), α), keys(f.terms))
                        @test isone(f.terms[zeros(Int, n)])
                        # F4
                        @test is_bar_invariant(f)
                        # F8
                        @test all(_is_laurent, values(f.terms))
                        letter === :A && @test all(_is_positive, values(f.terms))
                    end
                end
            end
        end
    end

    # F5 / F6 - the classical limit reproduces ClusterAlgebras.jl's F-polynomials and g-vectors.
    @testset "classical limit vs ClusterAlgebras.jl" begin
        cases = ((:A, 2, [[1], [1, 2], [2, 1, 2], [1, 2, 1]]),
                 (:A, 3, [[2], [1, 2], [3, 2, 1], [2, 1, 3, 2]]),
                 (:B, 2, [[1], [2, 1], [1, 2, 1]]))
        for (letter, rank, paths) in cases
            q = Quiver(letter, rank)
            @testset "$letter$rank" begin
                for path in paths
                    s  = mutate(quantum_seed(q), path)
                    sc = _classical_principal(q, path)
                    yg = _y_generators(sc)
                    Fy = parent(yg[1])
                    for k in 1:q.n_mutable
                        # F5
                        @test classical_limit(quantum_f_polynomial(s, k), yg) ==
                              Fy(f_polynomial(sc, k))
                    end
                    # F6
                    @test quantum_gmatrix(s) == gmatrix(sc)
                end
            end
        end
    end

    # F7 - setting the y's to 1 leaves the coefficient-free cluster variable.
    @testset "y → 1 gives the classical cluster variable" begin
        for (letter, rank, path) in ((:A, 2, [1, 2]), (:A, 3, [2, 1, 3]),
                                     (:B, 2, [1, 2, 1]))
            q  = Quiver(letter, rank)
            n  = q.n_mutable
            s  = mutate(quantum_seed(q), path)
            s0 = Seed(q)
            cluster = vcat(s0.cluster, [one(s0.ring) for _ in 1:n])
            classical = mutate(s0, path)
            for k in 1:n
                @test classical_limit(s.variables[k], cluster) == classical[k]
            end
        end
    end

    # F9 - involutivity.
    @testset "involutive" begin
        q = Quiver(:A, 3)
        s = mutate(quantum_seed(q), [1, 3])
        for k in 1:3
            @test quantum_f_polynomials(mutate(mutate(s, k), k)) ==
                  quantum_f_polynomials(s)
        end
    end

    # F10 - the alternative normalization.  Dividing by the g-vector monomial on
    # the right rescales each coefficient by v^{−Λ(B̃₀α, g̃)}, which is why the
    # normalized-basis reading (and not this one) is bar-invariant.
    @testset "normalization bridge to right division" begin
        q  = Quiver(:A, 2)
        s  = mutate(quantum_seed(q), [1, 2])
        B̃  = initial_exchange_matrix(s)
        v  = s.torus.v
        lam = s.torus.lambda
        for k in 1:2
            f  = quantum_f_polynomial(s, k)
            g̃  = vcat(quantum_g_vector(s, k), zeros(Int, 2))
            qt = divexact_right(s.variables[k], monomial(s.torus, g̃))
            for (α, c) in f.terms
                twist = transpose(B̃ * α) * lam * g̃
                @test qt.terms[B̃ * α] == v^(-twist) * c
            end
        end
    end

    # F11 - error paths.
    @testset "errors" begin
        s = quantum_seed(Quiver(:A, 2))
        @test_throws ClusterAlgebras.FrozenVertexMutation quantum_f_polynomial(s, 3)
        @test_throws ClusterAlgebras.InvalidVertex quantum_f_polynomial(s, 5)
        @test_throws ClusterAlgebras.InvalidVertex quantum_g_vector(s, 0)
        # A pair that is not the canonical principal quantization.
        p = CompatiblePair(Quiver(:A, 2), [0 1; -1 0])
        t = QuantumSeed(p)
        @test_throws InvalidQuantization quantum_f_polynomial(t, 1)
        @test_throws InvalidQuantization quantum_g_vector(t, 1)
        @test_throws InvalidQuantization quantum_gmatrix(t)
    end
end
