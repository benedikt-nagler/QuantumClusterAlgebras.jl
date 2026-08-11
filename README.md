# QuantumClusterAlgebras.jl

[![CI](https://github.com/benedikt-nagler/QuantumClusterAlgebras.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/benedikt-nagler/QuantumClusterAlgebras.jl/actions/workflows/CI.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Quantum cluster algebras in Julia: compatible pairs, quantum tori, quantum seed mutation,
and the quantum separation formula - $q$-deformed $\hat{y}$-variables, g-vectors and
F-polynomials - following Berenstein and Zelevinsky.

A quantum cluster algebra deforms the cluster variables into $q$-commuting ones. A *quantum
seed* is a compatible pair $(\tilde{B}, \Lambda)$ - an exchange matrix and a skew-symmetric
form with $\tilde{B}^{\mathsf{T}}\Lambda = (D \mid 0)$ for a positive diagonal $D$ - together
with the based quantum torus it defines, where

$$X^a X^b = q^{\Lambda(a,b)} X^b X^a.$$

Mutation updates $\tilde{B}$ by the Fomin–Zelevinsky rule, $\Lambda$ by the
Berenstein–Zelevinsky transformation, and each variable by a $q$-deformed exchange relation,
so that every quantum cluster variable stays a Laurent polynomial in any initial cluster.

Results are exact: the package works over $\mathbb{Q}(v)$, $v = q^{1/2}$, via
[AbstractAlgebra.jl](https://github.com/Nemocas/AbstractAlgebra.jl), and quantum seeds are
immutable. The classical engine is
[ClusterAlgebras.jl](https://github.com/benedikt-nagler/ClusterAlgebras.jl); this package is
the $q$-deformation on top of it and depends on nothing else.

## Installation

Not yet registered in General, but its core is, so Pkg resolves that by name. From the
Julia REPL:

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

Type $A_2$ has period five: mutating $1,2,1,2,1$ returns the initial quantum seed with the
two vertices swapped, the quantum pentagon identity.

```julia
p = CompatiblePair(Quiver(:A, 2), [0 1; -1 0])
s = QuantumSeed(p)
s5 = mutate(s, [1, 2, 1, 2, 1])
quantum_cluster_variables(s5) == reverse(quantum_cluster_variables(s))   # true
```

Each quantum cluster variable splits into a g-vector and an F-polynomial, and the quantum
separation formula puts it back:

```julia
s = mutate(quantum_seed(Quiver(:A, 2)), [1, 2])

quantum_gmatrix(s)                    # [-1 -1; 1 0]
quantum_f_polynomial(s, 2)            # X[1, 1] + X[1, 0] + 1
quantum_y_hat(s)[1]                   # the deformed ŷ₁

quantum_separation_formula(s, 2) == s[2]    # true
```

## Functionality

**Quantum tori.** `QuantumTorus(Λ)` has elements as exact $\mathbb{Q}(v)$-combinations of
monomials $X^a$, with arithmetic, monomial inversion, the bar involution `bar` and its fixed
points, and `divexact_right` for the division that drives mutation.

**Compatible pairs.** `CompatiblePair(q, Λ)` validates
$\tilde{B}^{\mathsf{T}}\Lambda = (D \mid 0)$ and derives the symmetrizer $D$, for
skew-symmetrizable exchange matrices throughout; `mutate` preserves compatibility with the
same $D$, and `is_compatible_pair` tests a pair without constructing it.

**Quantum seeds.** `quantum_seed(q)` builds the canonical quantization of the principal
extension of a quiver. `mutate` at a vertex, a label, or along a sequence applies the quantum
exchange relation, storing every cluster variable as an exact element of the initial quantum
torus; `classical_limit` sends $q \to 1$ into the classical cluster algebra.

**Quantum $\hat{y}$-variables.** `quantum_y_torus` is the torus of the deformed y-variables,
carrying the form $\Lambda_{\hat{y}} = D\tilde{B}$ - skew for *every* symmetrizer, not just
in the simply-laced case. `quantum_y_hat(s)` gives the $\hat{y}_j$ themselves and
`evaluate_y_hat` substitutes them into an element, with `lattice_map` as the form-checked
monomial map $X^\alpha \mapsto X^{M\alpha}$ underneath.

**Quantum g-vectors and F-polynomials.** `quantum_g_vector` / `quantum_gmatrix` and
`quantum_f_polynomial` / `quantum_f_polynomials` split each quantum cluster variable the way
the classical separation formula does, and `quantum_separation_formula` puts it back together.
That last one is an identity in the initial quantum torus, so the suite checks it exactly
rather than asserting it.

## Related packages

[ClusterAlgebras.jl](https://github.com/benedikt-nagler/ClusterAlgebras.jl) provides the
cluster engine this package deforms: quivers, seed mutation, coefficients, exchange graphs,
and DT invariants. Part of a family of packages around cluster algebras and exact WKB.

## License

MIT
