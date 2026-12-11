@testset "quantum torus" begin
    T = QuantumTorus([0 1; -1 0])
    v = T.v
    X = gens(T)

    @testset "construction & basics" begin
        @test nvariables(T) == 2
        @test length(X) == 2
        @test X[1] == monomial(T, [1, 0])
        @test T == QuantumTorus([0 1; -1 0])
        @test T != QuantumTorus([0 2; -2 0])
        @test_throws InvalidQuantization QuantumTorus([0 1; 1 0])   # not skew
        @test_throws InvalidQuantization QuantumTorus(zeros(Int, 2, 3))
        @test_throws TorusMismatch monomial(T, [1])                 # wrong length
    end

    @testset "q-commutation and normal ordering" begin
        # X^a X^b = q^{Λ(a,b)} X^b X^a with q = v²
        @test X[1] * X[2] == v^2 * (X[2] * X[1])
        # normalized product: X^a · X^b = v^{Λ(a,b)} X^{a+b}
        @test X[1] * X[2] == v * monomial(T, [1, 1])
        @test X[2] * X[1] == v^(-1) * monomial(T, [1, 1])
        a = monomial(T, [2, -1])
        b = monomial(T, [-1, 3])
        # Λ([2,-1],[-1,3]) = 2·3·1 + (−1)(−1)(−1) = 5
        @test a * b == v^5 * monomial(T, [1, 2])
    end

    @testset "ring operations" begin
        x = X[1] + v * X[2]
        y = X[2] + monomial(T, [-1, 2])
        z = one(T) + v^(-2) * X[1]
        @test (x * y) * z == x * (y * z)
        @test x * (y + z) == x * y + x * z
        @test x - x == zero(T)
        @test iszero(x - x)
        @test isone(one(T))
        @test 2 * X[1] == X[1] + X[1]
        @test 0 * X[1] == zero(T)
        @test X[1] * v == v * X[1]
        @test x^3 == x * x * x
        @test x^0 == one(T)
    end

    @testset "inverses and powers" begin
        u = v * X[1]
        @test inv(u) * u == one(T)
        @test u * inv(u) == one(T)
        @test X[1]^(-2) == monomial(T, [-2, 0])
        @test_throws NotInvertible inv(X[1] + X[2])
        @test_throws NotInvertible (X[1] + X[2])^(-1)
    end

    @testset "torus mismatch" begin
        S = QuantumTorus([0 2; -2 0])
        @test_throws TorusMismatch X[1] + gens(S)[1]
        @test_throws TorusMismatch X[1] * gens(S)[1]
    end

    @testset "bar involution" begin
        @test bar(X[1]) == X[1]
        @test is_bar_invariant(monomial(T, [3, -2]))
        @test bar(v * X[1]) == v^(-1) * X[1]
        @test bar(v^2 * X[1] + v^(-2) * X[2]) == v^(-2) * X[1] + v^2 * X[2]
        # anti-automorphism: bar(x·y) = bar(y)·bar(x)
        x = X[1] + v * X[2]
        y = v^(-1) * X[2] + monomial(T, [1, 1])
        @test bar(x * y) == bar(y) * bar(x)
        @test bar(bar(x)) == x
        # (1+v)X₁ is not bar-invariant, (v⁻¹+v)X₁ is
        @test !is_bar_invariant((one(coeff_ring(T)) + v) * X[1])
        @test is_bar_invariant((v^(-1) + v) * X[1])
        # non-unit monomial is not invertible and non-Laurent right division is rejected
        @test_throws NotInvertible inv((one(coeff_ring(T)) + v) * X[1])
        @test_throws ExactDivisionFailure divexact_right(X[1], (one(coeff_ring(T)) + v) * X[1])
    end
end
