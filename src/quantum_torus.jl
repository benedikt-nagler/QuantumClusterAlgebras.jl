# The based quantum torus over Frac(ℤ[v]), v = q^{1/2}.  Conventions (shared
# with ClusterAlgebras.jl's quantum-dilogarithm module): monomials are
# bar-invariant normalized, X^a · X^b = v^{Λ(a,b)} X^{a+b} with Λ(a,b) = aᵀΛb,
# equivalently X^a X^b = q^{Λ(a,b)} X^b X^a.  Elements are exact - no
# truncation anywhere.

"""
    QuantumTorus(Λ::Matrix{Int})

The based quantum torus on the skew-symmetric integer form `Λ`: the
`ℤ[q^{±1/2}]`-algebra with basis `X^a`, `a ∈ ℤᵐ`, and multiplication
`X^a · X^b = v^{Λ(a,b)} X^{a+b}` where `v = q^{1/2}` and `Λ(a,b) = aᵀΛb`,
so that `X^a X^b = q^{Λ(a,b)} X^b X^a`.  Coefficients are represented in
`Frac(ℤ[v])`; genuine quantum cluster variables always have Laurent
coefficients (denominator a power of `v`).

Build elements with [`monomial`](@ref) and [`gens`](@ref) and ordinary
arithmetic.  Two tori are `==` iff their `Λ` agree.
"""
struct QuantumTorus{FT <: AbstractAlgebra.Field, VT <: AbstractAlgebra.FieldElem}
    lambda::Matrix{Int}
    field::FT
    v::VT

    function QuantumTorus(lambda::Matrix{Int})
        size(lambda, 1) == size(lambda, 2) || throw(InvalidQuantization(
            "Λ must be square, got size $(size(lambda))"))
        transpose(lambda) == -lambda || throw(InvalidQuantization(
            "Λ must be skew-symmetric"))
        R, v0 = polynomial_ring(ZZ, "v")
        F = fraction_field(R)
        v = F(v0)
        return new{typeof(F), typeof(v)}(copy(lambda), F, v)
    end
end

"""
    nvariables(T::QuantumTorus) → Int

The rank of the exponent lattice (the size of `Λ`).
"""
nvariables(T::QuantumTorus) = size(T.lambda, 1)

Base.:(==)(S::QuantumTorus, T::QuantumTorus) = S.lambda == T.lambda
Base.hash(T::QuantumTorus, h::UInt) = hash(T.lambda, hash(:QuantumTorus, h))

# Λ(a, b) = aᵀ Λ b
_lambda_form(T::QuantumTorus, a::Vector{Int}, b::Vector{Int}) =
    sum(a[i] * T.lambda[i, j] * b[j] for i in eachindex(a), j in eachindex(b))

"""
    QuantumTorusElement

An exact element of a [`QuantumTorus`](@ref): a finite sum
`Σ_a c_a X^a` stored as a `Dict` from exponent vectors to coefficients in
`Frac(ℤ[v])`.  Zero coefficients are stripped on construction, so `==` is
structural equality of the normal form.
"""
struct QuantumTorusElement{FT, VT, CT <: AbstractAlgebra.FieldElem}
    torus::QuantumTorus{FT, VT}
    terms::Dict{Vector{Int}, CT}

    function QuantumTorusElement(T::QuantumTorus{FT, VT},
                                 terms::Dict{Vector{Int}, CT}) where
                                 {FT, VT, CT <: AbstractAlgebra.FieldElem}
        m = nvariables(T)
        clean = Dict{Vector{Int}, CT}()
        for (a, c) in terms
            length(a) == m || throw(TorusMismatch(
                "exponent vector of length $(length(a)) in a rank-$m quantum torus"))
            parent(c) == T.field || throw(TorusMismatch(
                "coefficient from a foreign field; use the torus's own field"))
            iszero(c) || (clean[copy(a)] = c)
        end
        return new{FT, VT, CT}(T, clean)
    end
end

_same_torus(x::QuantumTorusElement, y::QuantumTorusElement) =
    x.torus == y.torus || throw(TorusMismatch(
        "elements of different quantum tori (Λ differ)"))

_coeff_type(x::QuantumTorusElement) = valtype(x.terms)

"""
    monomial(T::QuantumTorus, a::Vector{Int}) → QuantumTorusElement

The basis monomial `X^a`.
"""
monomial(T::QuantumTorus, a::Vector{Int}) =
    QuantumTorusElement(T, Dict(a => one(T.field)))

"""
    gens(T::QuantumTorus) → Vector{QuantumTorusElement}

The generators `X^{e_1}, …, X^{e_m}` of the quantum torus.
"""
gens(T::QuantumTorus) =
    [monomial(T, [Int(i == j) for j in 1:nvariables(T)]) for i in 1:nvariables(T)]

Base.zero(T::QuantumTorus) =
    QuantumTorusElement(T, Dict{Vector{Int}, elem_type(T.field)}())
Base.one(T::QuantumTorus) = monomial(T, zeros(Int, nvariables(T)))
Base.zero(x::QuantumTorusElement) = zero(x.torus)
Base.one(x::QuantumTorusElement)  = one(x.torus)
Base.iszero(x::QuantumTorusElement) = isempty(x.terms)
Base.isone(x::QuantumTorusElement)  = x == one(x.torus)

Base.:(==)(x::QuantumTorusElement, y::QuantumTorusElement) =
    x.torus == y.torus && x.terms == y.terms
Base.hash(x::QuantumTorusElement, h::UInt) = hash(x.terms, hash(x.torus, h))

function Base.:+(x::QuantumTorusElement, y::QuantumTorusElement)
    _same_torus(x, y)
    terms = copy(x.terms)
    for (a, c) in y.terms
        acc = get(terms, a, nothing)
        newc = acc === nothing ? c : acc + c
        iszero(newc) ? delete!(terms, a) : (terms[a] = newc)
    end
    return QuantumTorusElement(x.torus, terms)
end

Base.:-(x::QuantumTorusElement) = QuantumTorusElement(x.torus,
    Dict{Vector{Int}, _coeff_type(x)}(a => -c for (a, c) in x.terms))
Base.:-(x::QuantumTorusElement, y::QuantumTorusElement) = x + (-y)

function Base.:*(x::QuantumTorusElement, y::QuantumTorusElement)
    _same_torus(x, y)
    T = x.torus
    terms = Dict{Vector{Int}, _coeff_type(x)}()
    for (a, ca) in x.terms, (b, cb) in y.terms
        c = ca * cb * T.v^_lambda_form(T, a, b)
        g = a + b
        acc = get(terms, g, nothing)
        newc = acc === nothing ? c : acc + c
        iszero(newc) ? delete!(terms, g) : (terms[g] = newc)
    end
    return QuantumTorusElement(T, terms)
end

function _scale(x::QuantumTorusElement, c)
    cf = x.torus.field(c)
    iszero(cf) && return zero(x.torus)
    return QuantumTorusElement(x.torus,
        Dict{Vector{Int}, _coeff_type(x)}(a => cf * w for (a, w) in x.terms))
end

Base.:*(c::Integer, x::QuantumTorusElement) = _scale(x, c)
Base.:*(x::QuantumTorusElement, c::Integer) = _scale(x, c)
Base.:*(c::AbstractAlgebra.FieldElem, x::QuantumTorusElement) = _scale(x, c)
Base.:*(x::QuantumTorusElement, c::AbstractAlgebra.FieldElem) = _scale(x, c)

function Base.inv(x::QuantumTorusElement)
    length(x.terms) == 1 || throw(NotInvertible(
        "only monomials are units in the quantum torus; this element has " *
        "$(length(x.terms)) terms"))
    (a, c) = first(x.terms)
    # (c X^a)⁻¹ = c⁻¹ X^{−a}: the normal-ordering power vanishes since Λ(a,a) = 0.
    return QuantumTorusElement(x.torus, Dict(-a => inv(c)))
end

function Base.:^(x::QuantumTorusElement, n::Integer)
    n == 0 && return one(x.torus)
    n < 0 && return inv(x)^(-n)
    acc = x
    for _ in 2:n
        acc = acc * x
    end
    return acc
end

# Bar involution on a Frac(ℤ[v]) coefficient: v ↦ v⁻¹.
function _bar_coeff(T::QuantumTorus, c)
    F, v = T.field, T.v
    p, r = numerator(c), denominator(c)
    barp = sum(F(coeff(p, i)) * v^(-i) for i in 0:degree(p))
    barr = sum(F(coeff(r, i)) * v^(-i) for i in 0:degree(r))
    return divexact(barp, barr)
end

"""
    bar(x::QuantumTorusElement) → QuantumTorusElement

The bar involution: the `ℤ`-algebra anti-automorphism with `q^{1/2} ↦ q^{−1/2}`
and `X^a ↦ X^a`.  In the bar-invariant normalized basis it acts
coefficientwise by `v ↦ v⁻¹`, and `bar(x·y) == bar(y)·bar(x)`.  Quantum
cluster variables are bar-invariant (see [`is_bar_invariant`](@ref)).
"""
bar(x::QuantumTorusElement) = QuantumTorusElement(x.torus,
    Dict{Vector{Int}, _coeff_type(x)}(a => _bar_coeff(x.torus, c)
                                      for (a, c) in x.terms))

"""
    is_bar_invariant(x::QuantumTorusElement) → Bool

Whether `bar(x) == x`.
"""
is_bar_invariant(x::QuantumTorusElement) = bar(x) == x
