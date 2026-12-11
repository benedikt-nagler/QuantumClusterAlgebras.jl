module QuantumClusterAlgebras

using ClusterAlgebras
using AbstractAlgebra
using PrecompileTools

import ClusterAlgebras: mutate, exchange_matrix, symmetrizers, quiver, mutation_path
import AbstractAlgebra: gens, monomial, divexact_right

include("errors.jl")
include("quantum_torus.jl")
include("exact_division.jl")
include("compatible_pair.jl")
include("quantum_seed.jl")
include("quantum_mutation.jl")
include("quantum_y.jl")
include("quantum_f_polynomial.jl")
include("specialization.jl")
include("show.jl")

export QuantumTorus, QuantumTorusElement, monomial, gens, nvariables, coeff_ring, terms, torus
export bar, is_bar_invariant, divexact_right
export CompatiblePair, is_compatible_pair, exchange_matrix, lambda_matrix, symmetrizers
export QuantumSeed, quantum_seed, quantum_cluster_variables, pair, quiver, mutation_path
export initial_quiver, initial_pair, initial_exchange_matrix
export lattice_map, quantum_y_torus, quantum_y_hat, evaluate_y_hat
export quantum_g_vector, quantum_g_vectors, quantum_gmatrix
export quantum_f_polynomial, quantum_f_polynomials, quantum_separation_formula
export mutate, classical_limit
export QuantumClusterError, IncompatiblePair, TorusMismatch, NotInvertible,
       ExactDivisionFailure, InvalidQuantization

@setup_workload begin
    @compile_workload begin
        s = quantum_seed(Quiver(:A, 2))
        s2 = mutate(s, [1, 2])
        quantum_f_polynomials(s2)
        classical_limit(s2)
    end
end

end # module
