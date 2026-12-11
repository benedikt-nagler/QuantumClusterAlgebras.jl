@testset "show and error messages" begin
    T = QuantumTorus([0 1; -1 0])
    v = T.v

    @testset "show" begin
        @test sprint(show, T) == "QuantumTorus of rank 2 over ZZ[v, v^-1], v = q^(1/2)"
        @test sprint(show, zero(T)) == "0"
        @test sprint(show, one(T)) == "1"
        @test sprint(show, monomial(T, [1, 0])) == "X[1, 0]"
        @test sprint(show, v * monomial(T, [1, 0]) + one(T)) == "v*X[1, 0] + 1"
        @test occursin("(", sprint(show, v^(-1) * monomial(T, [0, 1])))

        p = CompatiblePair(Quiver(:A, 2), [0 1; -1 0])
        @test sprint(show, p) == "CompatiblePair on 2 vertices (2 mutable), d = [1, 1]"

        s = quantum_seed(Quiver(:A, 2))
        @test sprint(show, mutate(s, 1)) ==
              "QuantumSeed on 4 vertices (2 mutable), mutation path [1]"
    end

    @testset "showerror" begin
        @test sprint(showerror, IncompatiblePair("x")) == "IncompatiblePair: x"
        @test sprint(showerror, TorusMismatch("x")) == "TorusMismatch: x"
        @test sprint(showerror, NotInvertible("x")) == "NotInvertible: x"
        @test sprint(showerror, ExactDivisionFailure("x")) == "ExactDivisionFailure: x"
        @test sprint(showerror, InvalidQuantization("x")) == "InvalidQuantization: x"
    end
end
