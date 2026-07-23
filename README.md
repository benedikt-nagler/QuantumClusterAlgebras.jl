# QuantumClusterAlgebras.jl

[![CI](https://github.com/benedikt-nagler/QuantumClusterAlgebras.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/benedikt-nagler/QuantumClusterAlgebras.jl/actions/workflows/CI.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Quantum cluster algebras in Julia: compatible pairs, quantum tori, and quantum seed
mutation, following Berenstein and Zelevinsky.

A quantum cluster algebra deforms the cluster variables into $q$-commuting variables. A
*quantum seed* is a compatible pair $(\tilde{B}, \Lambda)$ — an exchange matrix $\tilde{B}$
and a skew-symmetric form $\Lambda$ with $\tilde{B}^{\mathsf{T}}\Lambda = (D \mid 0)$ for a
positive diagonal $D$ — together with the based quantum torus it defines, where the
monomials satisfy

$$X^a X^b = q^{\Lambda(a,b)} X^b X^a.$$

Mutation updates $\tilde{B}$ by the Fomin–Zelevinsky rule, $\Lambda$ by the
Berenstein–Zelevinsky elementary transformation, and each variable by a $q$-deformed
exchange relation. As in the classical case every quantum cluster variable is a Laurent
polynomial in any initial quantum cluster — the quantum Laurent phenomenon.

The package works over $\mathbb{Q}(v)$ with $v = q^{1/2}$ via
[AbstractAlgebra.jl](https://github.com/Nemocas/AbstractAlgebra.jl), so results are exact.
Quantum seeds are immutable and `mutate` returns a new seed. The classical engine —
quivers, matrix mutation, exchange relations — is
[ClusterAlgebras.jl](https://github.com/benedikt-nagler/ClusterAlgebras.jl); this package is
the $q$-deformation on top of it and depends on nothing else.

## Installation

Neither package is registered in General yet. From the Julia REPL:

```julia
pkg> add https://github.com/benedikt-nagler/ClusterAlgebras.jl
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

## Functionality

**Quantum tori.** `QuantumTorus(Λ)` is the based quantum torus on a skew-symmetric form,
with elements as exact $\mathbb{Q}(v)$-combinations of monomials $X^a$. Ordinary arithmetic,
inversion of monomials, the bar involution `bar` and its fixed points `is_bar_invariant`,
and `divexact_right` for the division that drives mutation.

**Compatible pairs.** `CompatiblePair(q, Λ)` validates
$\tilde{B}^{\mathsf{T}}\Lambda = (D \mid 0)$ and derives the symmetrizer $D$; skew-symmetrizable
exchange matrices are supported throughout. `mutate` transforms the pair and preserves
compatibility with the same $D$. `is_compatible_pair` tests a pair without constructing it.

**Quantum seeds.** `quantum_seed(q)` builds the canonical quantization of the principal
extension of a quiver, $\Lambda = \left(\begin{smallmatrix} 0 & -D \\ D & B^{\mathsf{T}}D \end{smallmatrix}\right)$.
`mutate` at a vertex, a label, or along a sequence applies the quantum exchange relation,
storing every cluster variable as an exact element of the initial quantum torus.
`classical_limit` sends $q \to 1$ into the classical cluster algebra of ClusterAlgebras.jl.

## Related packages

[ClusterAlgebras.jl](https://github.com/benedikt-nagler/ClusterAlgebras.jl) provides the
cluster engine this package deforms: quivers, seed mutation, coefficients, exchange graphs,
and DT invariants. Part of a family of packages around cluster algebras and exact WKB.

## License

MIT
