module QuantumClusterAlgebras

using ClusterAlgebras
using AbstractAlgebra
using PrecompileTools

import ClusterAlgebras: mutate
import AbstractAlgebra: gens, monomial, divexact_right

include("errors.jl")
include("quantum_torus.jl")
include("exact_division.jl")
include("compatible_pair.jl")
include("quantum_seed.jl")
include("quantum_mutation.jl")
include("specialization.jl")
include("show.jl")

export QuantumTorus, QuantumTorusElement, monomial, gens, nvariables
export bar, is_bar_invariant, divexact_right
export CompatiblePair, is_compatible_pair, exchange_matrix, lambda_matrix, symmetrizers
export QuantumSeed, quantum_seed, quantum_cluster_variables
export mutate, classical_limit
export QuantumClusterError, IncompatiblePair, TorusMismatch, NotInvertible,
       ExactDivisionFailure, InvalidQuantization

@setup_workload begin
    @compile_workload begin
        s = quantum_seed(Quiver(:A, 2))
        s2 = mutate(s, [1, 2])
        classical_limit(s2)
    end
end

end # module
