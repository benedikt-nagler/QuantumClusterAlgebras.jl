@testset "quantum seeds" begin
    @testset "canonical principal quantization" begin
        s = quantum_seed(Quiver(:A, 2))
        @test s.pair.quiver.n_mutable == 2
        @test s.pair.quiver.n_frozen == 2
        @test s.pair.quiver.B[:, 1:2] == [0 1; -1 0; 1 0; 0 1]
        # Λ = [0 −I; I Bᵀ] for skew-symmetric B
        @test s.pair.lambda == [0 0 -1 0; 0 0 0 -1; 1 0 0 -1; 0 1 1 0]
        @test s.pair.d == [1, 1]
        @test s.pair.quiver.labels == ["1", "2", "y_1", "y_2"]

        # skew-symmetrizable: Λ = [0 −D; D BᵀD] with D = diag(2,1)
        sB = quantum_seed(Quiver(:B, 2))
        @test sB.pair.lambda == [0 0 -2 0; 0 0 0 -1; 2 0 0 -2; 0 1 2 0]
        @test sB.pair.d == [2, 1]

        for t in ((:A, 2), (:A, 3), (:B, 2), (:G, 2))
            q = Quiver(t...)
            @test quantum_seed(q).pair.d == q.d
        end
    end

    @testset "initial variables are the torus generators" begin
        s = quantum_seed(Quiver(:A, 2))
        @test s.variables == gens(s.torus)
        @test s.mutation_path == Int[]
        @test quantum_cluster_variables(s) == gens(s.torus)[1:2]
        @test lambda_matrix(s) == s.pair.lambda

        p = CompatiblePair(Quiver(:A, 2), [0 1; -1 0])
        s0 = QuantumSeed(p)
        @test s0.variables == gens(s0.torus)
        @test nvariables(s0.torus) == 2
    end

    @testset "indexing and iteration" begin
        s = quantum_seed(Quiver(:A, 2))
        @test length(s) == 4
        @test s[1] == s.variables[1]
        @test collect(s) == s.variables
        @test eltype(typeof(s)) == eltype(s.variables)
    end

    @testset "validation" begin
        # frozen input refused, pointed at CompatiblePair
        qf = Quiver([0 1 -1; -1 0 0; 1 0 0], 2)
        @test_throws InvalidQuantization quantum_seed(qf)

        p = CompatiblePair(Quiver(:A, 2), [0 1; -1 0])
        T = QuantumTorus(p.lambda)
        # wrong number of variables
        @test_throws InvalidQuantization QuantumSeed(p, T, gens(T)[1:1], Int[])
        # variables from a foreign torus
        S = QuantumTorus([0 2; -2 0])
        @test_throws TorusMismatch QuantumSeed(p, T, gens(S), Int[])
    end
end
