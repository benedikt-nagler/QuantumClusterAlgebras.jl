@testset "classical limit (v → 1)" begin
    @testset "coefficient-free A2 against the classical seed" begin
        q = Quiver(:A, 2)
        p = CompatiblePair(q, [0 1; -1 0])
        for L in 0:5
            path = [isodd(t) ? 1 : 2 for t in 1:L]
            sq = mutate(QuantumSeed(p), path)
            sc = mutate(Seed(q), path)
            @test classical_limit(sq) == sc.cluster
        end
    end

    @testset "principal quantizations against the classical seed" begin
        for q in (Quiver(:A, 2), Quiver(:A, 3), Quiver(:B, 2))
            s0 = quantum_seed(q)
            qext = s0.pair.quiver
            for path in ([1], [1, 2], [2, 1, 2], [1, 2, 1, 2], [1, 2, 1, 2, 1])
                sq = mutate(s0, path)
                sc = mutate(Seed(qext), path)
                @test classical_limit(sq) == sc.cluster
            end
        end
    end

    @testset "element level" begin
        T = QuantumTorus([0 1; -1 0])
        v = T.v
        cluster = Seed(Quiver(:A, 2)).cluster
        @test classical_limit(v * monomial(T, [1, 0]), cluster) == cluster[1]
        @test classical_limit(v^(-3) * monomial(T, [-1, 2]), cluster) ==
              cluster[2]^2 / cluster[1]
        x = monomial(T, [1, 0]) + v^2 * monomial(T, [0, 1])
        @test classical_limit(x, cluster) == cluster[1] + cluster[2]

        # pole at v = 1 refused (for rational-function torus); Laurent torus excludes poles structurally
        R, vp = polynomial_ring(ZZ, "v")
        F = fraction_field(R)
        Tf = QuantumTorus([0 1; -1 0], F, F(vp))
        pole = divexact(one(F), F(vp) - 1)
        @test_throws InvalidQuantization classical_limit(
            pole * monomial(Tf, [1, 0]), cluster)
        # rank mismatch refused
        @test_throws InvalidQuantization classical_limit(
            monomial(T, [1, 0]), cluster[1:1])
    end
end
