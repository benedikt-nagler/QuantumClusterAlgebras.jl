# Exact division in the quantum torus.  Quantum mutation assembles the
# exchange relation as N · X_k⁻¹ with the inverse on the RIGHT (see
# quantum_mutation.jl), so right division is the matching inverse; the
# quantum Laurent phenomenon guarantees the quotient exists, which makes
# every successful division a runtime check of that theorem.

"""
    divexact_right(a::QuantumTorusElement, b::QuantumTorusElement)

The unique `z` with `z * b == a` in the quantum torus, if it exists; throws
[`ExactDivisionFailure`](@ref) otherwise.

Algorithm: leading-term elimination in the lexicographic order on exponent
vectors.  Because the order is translation-invariant and coefficients live in
a field, `lead(z·b) = lead(z) + lead(b)`; each step peels the lex-largest
remainder term.  Divisibility forces every quotient exponent into the
Minkowski box `min/max(support(a)) − min/max(support(b))` componentwise, and
the lex-largest remainder exponent strictly decreases inside a finite set, so
the loop always terminates - either with a zero remainder or by leaving the
box (no exact quotient).
"""
function divexact_right(a::QuantumTorusElement, b::QuantumTorusElement)
    _same_torus(a, b)
    iszero(b) && throw(ExactDivisionFailure("division by zero"))
    T = a.torus
    iszero(a) && return zero(T)
    # Monomial divisor: multiply by the inverse monomial (always exact).
    length(b.terms) == 1 && return a * inv(b)

    m = nvariables(T)
    bkeys = collect(keys(b.terms))
    bstar = maximum(bkeys)               # Vector{Int} isless is lexicographic
    dstar = b.terms[bstar]
    akeys = collect(keys(a.terms))
    lo = [minimum(k[i] for k in akeys) - minimum(k[i] for k in bkeys) for i in 1:m]
    hi = [maximum(k[i] for k in akeys) - maximum(k[i] for k in bkeys) for i in 1:m]

    quotient = Dict{Vector{Int}, _coeff_type(a)}()
    R = a
    while !iszero(R)
        astar = maximum(keys(R.terms))
        g = astar - bstar
        (all(lo .<= g) && all(g .<= hi)) || throw(ExactDivisionFailure(
            "no exact right quotient - quantum Laurent phenomenon violated: " *
            "convention bug or invalid input"))
        haskey(quotient, g) && throw(ExactDivisionFailure(
            "quotient exponent revisited - no exact right quotient"))
        # z_g X^g · d* X^{β*} = z_g d* v^{Λ(g,β*)} X^{α*}
        zg = divexact(R.terms[astar], dstar * T.v^_lambda_form(T, g, bstar))
        quotient[g] = zg
        R = R - QuantumTorusElement(T, Dict(g => zg)) * b
    end
    return QuantumTorusElement(T, quotient)
end
