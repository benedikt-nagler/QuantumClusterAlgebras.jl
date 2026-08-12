# QuantumClusterAlgebras.jl

[![CI](https://github.com/benedikt-nagler/QuantumClusterAlgebras.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/benedikt-nagler/QuantumClusterAlgebras.jl/actions/workflows/CI.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Quantum cluster algebras in Julia, following Berenstein and Zelevinsky: compatible pairs,
quantum tori, quantum seed mutation, and the quantum separation formula.

A quantum cluster algebra deforms the cluster variables into $q$-commuting ones. A quantum
seed is a compatible pair $(\tilde{B}, \Lambda)$ satisfying
$\tilde{B}^{\mathsf{T}}\Lambda = (D \mid 0)$ for a positive diagonal $D$, together with the
based quantum torus it defines:

$$X^a X^b = q^{\Lambda(a,b)} X^b X^a.$$

Mutation updates $\tilde{B}$ by the Fomin–Zelevinsky rule, $\Lambda$ by the
Berenstein–Zelevinsky transformation, and each variable by a $q$-deformed exchange relation.

Results are exact over $\mathbb{Q}(v)$ with $v = q^{1/2}$, via
[AbstractAlgebra.jl](https://github.com/Nemocas/AbstractAlgebra.jl). Quantum seeds are
immutable.

## Installation

Not yet registered, but its core is, so Pkg resolves that by name.

```julia
pkg> add https://github.com/benedikt-nagler/QuantumClusterAlgebras.jl
```

Requires Julia 1.10 or later.

## Quick start

```julia
using QuantumClusterAlgebras, ClusterAlgebras

s = quantum_seed(Quiver(:A, 2))       # canonical principal quantization
s[1]                                  # a quantum cluster variable X^{(1,0,0,0)}

s2 = mutate(s, 1)                     # quantum mutation at vertex 1
s2[1]                                 # X^{(-1,1,0,0)} + X^{(-1,0,1,0)}, exact

classical_limit(s2)                   # set q = 1; matches the classical seed
```

Type $A_2$ has period five. Mutating $1,2,1,2,1$ returns the initial quantum seed with the two
vertices swapped, which is the quantum pentagon identity.

```julia
p  = CompatiblePair(Quiver(:A, 2), [0 1; -1 0])
s  = QuantumSeed(p)
s5 = mutate(s, [1, 2, 1, 2, 1])
quantum_cluster_variables(s5) == reverse(quantum_cluster_variables(s))   # true
```

Each quantum cluster variable splits into a g-vector and an F-polynomial:

```julia
s = mutate(quantum_seed(Quiver(:A, 2)), [1, 2])

quantum_gmatrix(s)                    # [-1 -1; 1 0]
quantum_f_polynomial(s, 2)            # X[1, 1] + X[1, 0] + 1
quantum_y_hat(s)[1]                   # the deformed ŷ₁

quantum_separation_formula(s, 2) == s[2]    # true
```

## Features

- **Quantum tori.** `QuantumTorus(Λ)` has elements as exact $\mathbb{Q}(v)$-combinations of
  monomials $X^a$, with arithmetic, monomial inversion, the bar involution `bar` and its fixed
  points, and `divexact_right`.
- **Compatible pairs.** `CompatiblePair(q, Λ)` validates
  $\tilde{B}^{\mathsf{T}}\Lambda = (D \mid 0)$ and derives the symmetrizer $D$, for
  skew-symmetrizable exchange matrices throughout. `mutate` preserves compatibility with the
  same $D$, and `is_compatible_pair` tests a pair without constructing it.
- **Quantum seeds.** `quantum_seed(q)` builds the canonical quantization of the principal
  extension. `mutate` at a vertex, a label or along a sequence stores every cluster variable
  as an exact element of the initial quantum torus. `classical_limit` sends $q \to 1$.
- **Quantum $\hat{y}$-variables.** `quantum_y_torus` carries the form
  $\Lambda_{\hat{y}} = D\tilde{B}$, which is skew for every symmetrizer.
  `quantum_y_hat(s)`, `evaluate_y_hat`, and `lattice_map` for the form-checked monomial map
  $X^\alpha \mapsto X^{M\alpha}$.
- **Quantum g-vectors and F-polynomials.** `quantum_g_vector` / `quantum_gmatrix` and
  `quantum_f_polynomial` / `quantum_f_polynomials` split each quantum cluster variable, and
  `quantum_separation_formula` puts it back. That is an identity in the initial quantum torus,
  checked exactly by the suite.

## Related packages

[ClusterAlgebras.jl](https://github.com/benedikt-nagler/ClusterAlgebras.jl) provides the
classical engine this package deforms. It is the only dependency.

## License

MIT
