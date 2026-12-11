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
function _divexact_coeff(num, den)
    try
        return divexact(num, den)
    catch e
        e isa ArgumentError || rethrow()
        throw(ExactDivisionFailure(
            "coefficient $num is not divisible by $den in ZZ[v, v^-1]"))
    end
end

function divexact_right(a::QuantumTorusElement{RT, VT},
                        b::QuantumTorusElement{RT, VT}) where {RT, VT}
    _same_torus(a, b)
    iszero(b) && throw(ExactDivisionFailure("division by zero"))
    T = a.torus
    iszero(a) && return zero(T)
    # Monomial divisor: fast path.
    if length(b.terms) == 1
        (beta, db) = first(b.terms)
        if is_unit(db)
            return a * inv(b)
        end
        quot = Dict{Vector{Int}, VT}()
        for (alpha, ca) in a.terms
            g = alpha - beta
            quot[g] = _divexact_coeff(ca, db * T.v^_lambda_form(T, g, beta))
        end
        return _qt_elem(T, quot)
    end

    m = nvariables(T)
    bkeys = collect(keys(b.terms))
    bstar = maximum(bkeys)               # Vector{Int} isless is lexicographic
    dstar = b.terms[bstar]
    akeys = collect(keys(a.terms))
    lo = [minimum(k[i] for k in akeys) - minimum(k[i] for k in bkeys) for i in 1:m]
    hi = [maximum(k[i] for k in akeys) - maximum(k[i] for k in bkeys) for i in 1:m]

    quotient = Dict{Vector{Int}, VT}()
    R = Dict{Vector{Int}, VT}(copy(k) => v for (k, v) in a.terms)
    while !isempty(R)
        astar = maximum(keys(R))
        g = astar - bstar
        (all(lo .<= g) && all(g .<= hi)) || throw(ExactDivisionFailure(
            "no exact right quotient - quantum Laurent phenomenon violated: " *
            "convention bug or invalid input"))
        haskey(quotient, g) && throw(ExactDivisionFailure(
            "quotient exponent revisited - no exact right quotient"))
        # z_g X^g · d* X^{β*} = z_g d* v^{Λ(g,β*)} X^{α*}
        zg = _divexact_coeff(R[astar], dstar * T.v^_lambda_form(T, g, bstar))
        quotient[g] = zg
        # Subtract zg X^g * b from R in place without allocating intermediate elements.
        for (beta, cb) in b.terms
            key = g + beta
            sub = zg * cb * T.v^_lambda_form(T, g, beta)
            acc = get(R, key, nothing)
            newc = acc === nothing ? -sub : acc - sub
            if iszero(newc)
                delete!(R, key)
            else
                R[key] = newc
            end
        end
    end
    return _qt_elem(T, quotient)
end
