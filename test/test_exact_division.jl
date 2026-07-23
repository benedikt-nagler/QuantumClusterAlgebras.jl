@testset "exact division" begin
    T = QuantumTorus([0 1; -1 0])
    v = T.v
    X = gens(T)

    @testset "round trips z = (z·b)/b" begin
        samples = [
            one(T),
            X[1],
            X[1] + X[2],
            v * X[1] + v^(-1) * monomial(T, [-1, 2]),
            monomial(T, [2, -3]) + v^3 * one(T) + X[2],
        ]
        divisors = [
            X[1] + one(T),
            X[2] + v * X[1],
            monomial(T, [-1, 0]) + monomial(T, [0, -1]) + one(T),
        ]
        for z in samples, b in divisors
            @test divexact_right(z * b, b) == z
        end
    end

    @testset "rank 3" begin
        S = QuantumTorus([0 1 -2; -1 0 1; 2 -1 0])
        w = S.v
        Y = gens(S)
        z = Y[1] + w * monomial(S, [0, -1, 1])
        b = Y[2] + w^(-2) * Y[3] + one(S)
        @test divexact_right(z * b, b) == z
    end

    @testset "monomial divisor fast path" begin
        a = X[1] + v * X[2]
        @test divexact_right(a, X[1]) * X[1] == a
        @test divexact_right(a, v * monomial(T, [-1, 1])) * (v * monomial(T, [-1, 1])) == a
    end

    @testset "failures" begin
        # empty Newton box
        @test_throws ExactDivisionFailure divexact_right(X[2], X[1] + one(T))
        # remainder walks out of the box (commutative-flavor X₁² + 1 by X₁ + 1)
        @test_throws ExactDivisionFailure divexact_right(
            monomial(T, [2, 0]) + one(T), X[1] + one(T))
        @test_throws ExactDivisionFailure divexact_right(X[1], zero(T))
    end

    @testset "edge cases" begin
        @test divexact_right(zero(T), X[1] + one(T)) == zero(T)
        b = X[1] + one(T)
        @test divexact_right(b, b) == one(T)
    end
end
