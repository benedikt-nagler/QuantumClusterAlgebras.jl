using QuantumClusterAlgebras
using ClusterAlgebras
using AbstractAlgebra
using Test
using Aqua

@testset "QuantumClusterAlgebras.jl" begin
    @testset "Aqua" begin
        # persistent_tasks disabled: its subprocess re-resolves in an isolated
        # temp env, which cannot see the dev'd local-path entry for ClusterAlgebras.
        Aqua.test_all(QuantumClusterAlgebras; ambiguities = false, persistent_tasks = false)
        Aqua.test_ambiguities(QuantumClusterAlgebras)
    end
    include("helpers.jl")
    include("test_quantum_torus.jl")
    include("test_exact_division.jl")
    include("test_compatible_pair.jl")
    include("test_quantum_seed.jl")
    include("test_quantum_mutation.jl")
    include("test_quantum_y.jl")
    include("test_quantum_f_polynomial.jl")
    include("test_specialization.jl")
    include("test_show.jl")
end
