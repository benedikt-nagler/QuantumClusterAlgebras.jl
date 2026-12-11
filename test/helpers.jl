# Shared test helpers, included first by runtests.jl.

# Coefficient in ℤ[v^{±1}]: structural in LaurentPolyRing, or ±v^k denominator in Frac(ℤ[v]).
_is_laurent(c::AbstractAlgebra.FracElem) =
    is_term(denominator(c)) && isone(abs(leading_coefficient(denominator(c))))
_is_laurent(c) = true

# All coefficients non-negative.
_is_positive(c::AbstractAlgebra.FracElem) =
    _is_laurent(c) && all(coeff(numerator(c), i) >= 0 for i in 0:degree(numerator(c)))
_is_positive(c) =
    all(coeff(c.poly, i) >= 0 for i in 0:degree(c.poly))

# X_i X_j == q^{Λ_ij} X_j X_i for every pair of current variables.
function _q_commutation_holds(s)
    v = s.torus.v
    lam = s.pair.lambda
    m = length(s.variables)
    return all(s.variables[i] * s.variables[j] ==
               v^(2 * lam[i, j]) * (s.variables[j] * s.variables[i])
               for i in 1:m for j in (i + 1):m)
end

# DFS over all mutation walks without immediate repeats, applying `check` to
# every visited seed (including the root).
function _walk_seeds(check, s, depth, lastk = 0)
    check(s)
    depth == 0 && return nothing
    for k in 1:s.pair.quiver.n_mutable
        k == lastk && continue
        _walk_seeds(check, mutate(s, k), depth - 1, k)
    end
    return nothing
end
