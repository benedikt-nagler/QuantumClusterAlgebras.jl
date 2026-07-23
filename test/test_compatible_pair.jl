# A quiver with one frozen vertex used across the pair tests:
# B̃ = [0 1; -1 0; 1 0], valid Λ derived by hand (d = [1, 1]).
const _FROZEN_B = [0 1 -1; -1 0 0; 1 0 0]
const _FROZEN_LAMBDA = [0 1 0; -1 0 0; 0 0 0]

@testset "compatible pairs" begin
    @testset "construction & derived d" begin
        pA2 = CompatiblePair(Quiver(:A, 2), [0 1; -1 0])
        @test pA2.d == [1, 1]
        @test symmetrizers(pA2) == [1, 1]
        @test exchange_matrix(pA2) == [0 1; -1 0]
        @test lambda_matrix(pA2) == [0 1; -1 0]

        # skew-symmetrizable: same Λ, but D = diag(2,1) = the B2 symmetrizer
        pB2 = CompatiblePair(Quiver(:B, 2), [0 1; -1 0])
        @test pB2.d == [2, 1]
        @test pB2.d == Quiver(:B, 2).d

        qf = Quiver(_FROZEN_B, 2)
        pf = CompatiblePair(qf, _FROZEN_LAMBDA)
        @test pf.d == [1, 1]

        @test is_compatible_pair(Quiver(:A, 2), [0 1; -1 0])
        @test !is_compatible_pair(Quiver(:A, 2), [0 -1; 1 0])
    end

    @testset "IncompatiblePair branches" begin
        q = Quiver(:A, 2)
        @test_throws IncompatiblePair CompatiblePair(q, zeros(Int, 3, 3))  # size
        @test_throws IncompatiblePair CompatiblePair(q, [0 1; 1 0])        # not skew
        @test_throws IncompatiblePair CompatiblePair(q, [0 -1; 1 0])       # D ≤ 0
        # off-diagonal violation on A3
        @test_throws IncompatiblePair CompatiblePair(
            Quiver(:A, 3), [0 0 0; 0 0 1; 0 -1 0])
        # frozen-column violation
        @test_throws IncompatiblePair CompatiblePair(
            Quiver(_FROZEN_B, 2), [0 1 1; -1 0 0; -1 0 0])
    end

    @testset "theorems: full rank, D symmetrizes B" begin
        for (q, lam) in ((Quiver(:A, 2), [0 1; -1 0]),
                         (Quiver(:B, 2), [0 1; -1 0]),
                         (Quiver(_FROZEN_B, 2), _FROZEN_LAMBDA))
            p = CompatiblePair(q, lam)
            n = q.n_mutable
            Bt = exchange_matrix(p)
            @test rank(matrix(ZZ, Bt)) == n
            @test all(p.d[i] * Bt[i, j] == -p.d[j] * Bt[j, i]
                      for i in 1:n, j in 1:n)
        end
    end

    @testset "BZ elementary matrices" begin
        # mutate(q, k).B̃ == E_ε B̃ F_ε for both ε, and Λ' is ε-independent
        for (q, lam) in ((Quiver(:A, 2), [0 1; -1 0]),
                         (Quiver(:A, 3), nothing),
                         (Quiver(:B, 2), [0 1; -1 0]),
                         (Quiver(_FROZEN_B, 2), _FROZEN_LAMBDA))
            n = q.n_mutable
            Bt = q.B[:, 1:n]
            for k in 1:n, eps in (1, -1)
                E = QuantumClusterAlgebras._bz_E(q, k, eps)
                F = QuantumClusterAlgebras._bz_F(q, k, eps)
                @test mutate(q, k).B[:, 1:n] == E * Bt * F
            end
            if lam !== nothing
                for k in 1:n
                    Ep = QuantumClusterAlgebras._bz_E(q, k, 1)
                    Em = QuantumClusterAlgebras._bz_E(q, k, -1)
                    @test transpose(Ep) * lam * Ep == transpose(Em) * lam * Em
                end
            end
        end
    end

    @testset "mutation preserves compatibility with the same D" begin
        for (q, lam) in ((Quiver(:A, 2), [0 1; -1 0]),
                         (Quiver(:B, 2), [0 1; -1 0]),
                         (Quiver(_FROZEN_B, 2), _FROZEN_LAMBDA))
            p = CompatiblePair(q, lam)
            for k in 1:q.n_mutable
                p2 = mutate(p, k)                       # constructor re-validates
                @test p2.d == p.d
                @test mutate(p2, k) == p                # involutivity
            end
            # a longer walk stays compatible
            @test mutate(p, [1, 2, 1, 2]).d == p.d
        end
    end

    @testset "vertex validation" begin
        pf = CompatiblePair(Quiver(_FROZEN_B, 2), _FROZEN_LAMBDA)
        @test_throws ClusterAlgebras.FrozenVertexMutation mutate(pf, 3)
        @test_throws ClusterAlgebras.InvalidVertex mutate(pf, 7)
        pA2 = CompatiblePair(Quiver(:A, 2), [0 1; -1 0])
        @test mutate(pA2, "1") == mutate(pA2, 1)
        @test_throws ClusterAlgebras.InvalidArgument mutate(pA2, "zz")
    end
end
