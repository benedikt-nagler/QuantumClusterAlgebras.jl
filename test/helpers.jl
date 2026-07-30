# Shared test helpers, included first by runtests.jl.

# Coefficient in ℤ[v^{±1}]: denominator is ± a power of v.
_is_laurent(c) = is_term(denominator(c)) &&
                 isone(abs(leading_coefficient(denominator(c))))

# All numerator coefficients non-negative (with a ±v^k denominator).
_is_positive(c) = _is_laurent(c) &&
                  all(coeff(numerator(c), i) >= 0
                      for i in 0:degree(numerator(c)))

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
