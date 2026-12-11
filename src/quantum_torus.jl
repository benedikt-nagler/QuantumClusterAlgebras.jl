# The based quantum torus over ℤ[v, v⁻¹], v = q^{1/2}.  Conventions (shared
# with ClusterAlgebras.jl's quantum-dilogarithm module): monomials are
# bar-invariant normalized, X^a · X^b = v^{Λ(a,b)} X^{a+b} with Λ(a,b) = aᵀΛb,
# equivalently X^a X^b = q^{Λ(a,b)} X^b X^a.  Elements are exact - no
# truncation anywhere - and Laurent-ness of coefficients is structural.

"""
    QuantumTorus(Λ::Matrix{Int})

The based quantum torus on the skew-symmetric integer form `Λ`: the
`ℤ[q^{±1/2}]`-algebra with basis `X^a`, `a ∈ ℤᵐ`, and multiplication
`X^a · X^b = v^{Λ(a,b)} X^{a+b}` where `v = q^{1/2}` and `Λ(a,b) = aᵀΛb`,
so that `X^a X^b = q^{Λ(a,b)} X^b X^a`.  Coefficients live structurally in the
Laurent polynomial ring `ℤ[v, v⁻¹]`.

Build elements with [`monomial`](@ref) and [`gens`](@ref) and ordinary
arithmetic.  Two tori are `==` iff their `Λ` agree.
"""
struct QuantumTorus{RT <: AbstractAlgebra.Ring, VT <: AbstractAlgebra.RingElem}
    lambda::Matrix{Int}
    ring::RT
    v::VT

    function QuantumTorus(lambda::Matrix{Int}, ring::RT, v::VT) where
                         {RT <: AbstractAlgebra.Ring, VT <: AbstractAlgebra.RingElem}
        size(lambda, 1) == size(lambda, 2) || throw(InvalidQuantization(
            "Λ must be square, got size $(size(lambda))"))
        transpose(lambda) == -lambda || throw(InvalidQuantization(
            "Λ must be skew-symmetric"))
        parent(v) == ring || throw(InvalidQuantization(
            "generator v does not belong to the supplied coefficient ring"))
        return new{RT, VT}(copy(lambda), ring, v)
    end
end

function QuantumTorus(lambda::Matrix{Int})
    R, v = laurent_polynomial_ring(ZZ, "v")
    return QuantumTorus(lambda, R, v)
end

"""
    nvariables(T::QuantumTorus) → Int

The rank of the exponent lattice (the size of `Λ`).
"""
nvariables(T::QuantumTorus) = size(T.lambda, 1)

"""
    coeff_ring(T::QuantumTorus)

The Laurent polynomial coefficient ring `ℤ[v, v⁻¹]` of `T`.
"""
coeff_ring(T::QuantumTorus) = T.ring

Base.:(==)(S::QuantumTorus, T::QuantumTorus) = S.lambda == T.lambda
Base.hash(T::QuantumTorus, h::UInt) = hash(T.lambda, hash(:QuantumTorus, h))

# Λ(a, b) = aᵀ Λ b, accumulated in Int128 to prevent silent overflow.
function _lambda_form(T::QuantumTorus, a::AbstractVector{Int}, b::AbstractVector{Int})
    s = Int128(0)
    lam = T.lambda
    for j in eachindex(b)
        bj = Int128(b[j])
        iszero(bj) && continue
        for i in eachindex(a)
            s += Int128(a[i]) * Int128(lam[i, j]) * bj
        end
    end
    return Int(s)
end

"""
    QuantumTorusElement

An exact element of a [`QuantumTorus`](@ref): a finite sum
`Σ_a c_a X^a` stored as a `Dict` from exponent vectors to coefficients in
`ℤ[v, v⁻¹]`.  Zero coefficients are stripped on construction, so `==` is
structural equality of the normal form.
"""
struct QuantumTorusElement{RT, VT}
    torus::QuantumTorus{RT, VT}
    terms::Dict{Vector{Int}, VT}

    function QuantumTorusElement(T::QuantumTorus{RT, VT},
                                 terms::Dict{Vector{Int}, VT}) where {RT, VT}
        m = nvariables(T)
        clean = Dict{Vector{Int}, VT}()
        for (a, c) in terms
            length(a) == m || throw(TorusMismatch(
                "exponent vector of length $(length(a)) in a rank-$m quantum torus"))
            parent(c) == T.ring || throw(TorusMismatch(
                "coefficient from a foreign ring; use the torus's own Laurent ring"))
            iszero(c) || (clean[copy(a)] = c)
        end
        return new{RT, VT}(T, clean)
    end

    # Trusted internal constructor for already-cleaned, freshly allocated Dicts.
    global function _qt_elem(T::QuantumTorus{RT, VT},
                             terms::Dict{Vector{Int}, VT}) where {RT, VT}
        return new{RT, VT}(T, terms)
    end
end

"""
    torus(x::QuantumTorusElement) → QuantumTorus

The ambient quantum torus of `x`.
"""
torus(x::QuantumTorusElement) = x.torus

"""
    terms(x::QuantumTorusElement) → Dict{Vector{Int}, elem}

A copy of the exponent-to-coefficient dictionary of `x`.
"""
terms(x::QuantumTorusElement) = Dict(copy(a) => c for (a, c) in x.terms)

_same_torus(x::QuantumTorusElement, y::QuantumTorusElement) =
    x.torus == y.torus || throw(TorusMismatch(
        "elements of different quantum tori (Λ differ)"))

_coeff_type(x::QuantumTorusElement{RT, VT}) where {RT, VT} = VT

"""
    monomial(T::QuantumTorus, a::AbstractVector{<:Integer}) → QuantumTorusElement

The basis monomial `X^a`.
"""
function monomial(T::QuantumTorus{RT, VT}, a::AbstractVector{<:Integer}) where {RT, VT}
    m = nvariables(T)
    length(a) == m || throw(TorusMismatch(
        "exponent vector of length $(length(a)) in a rank-$m quantum torus"))
    return _qt_elem(T, Dict{Vector{Int}, VT}(collect(Int, a) => one(T.ring)))
end

"""
    gens(T::QuantumTorus) → Vector{QuantumTorusElement}

The generators `X^{e_1}, …, X^{e_m}` of the quantum torus.
"""
gens(T::QuantumTorus) =
    [monomial(T, [Int(i == j) for j in 1:nvariables(T)]) for i in 1:nvariables(T)]

Base.zero(T::QuantumTorus{RT, VT}) where {RT, VT} =
    _qt_elem(T, Dict{Vector{Int}, VT}())
Base.one(T::QuantumTorus{RT, VT}) where {RT, VT} =
    _qt_elem(T, Dict{Vector{Int}, VT}(zeros(Int, nvariables(T)) => one(T.ring)))
Base.zero(x::QuantumTorusElement) = zero(x.torus)
Base.one(x::QuantumTorusElement)  = one(x.torus)
Base.iszero(x::QuantumTorusElement) = isempty(x.terms)
function Base.isone(x::QuantumTorusElement)
    length(x.terms) == 1 || return false
    (a, c) = first(x.terms)
    return all(iszero, a) && isone(c)
end

Base.:(==)(x::QuantumTorusElement, y::QuantumTorusElement) =
    x.torus == y.torus && x.terms == y.terms
Base.hash(x::QuantumTorusElement, h::UInt) = hash(x.terms, hash(x.torus, h))

function Base.:+(x::QuantumTorusElement{RT, VT}, y::QuantumTorusElement{RT, VT}) where {RT, VT}
    _same_torus(x, y)
    d = Dict{Vector{Int}, VT}(copy(a) => c for (a, c) in x.terms)
    for (a, c) in y.terms
        acc = get(d, a, nothing)
        newc = acc === nothing ? c : acc + c
        if iszero(newc)
            delete!(d, a)
        elseif acc === nothing
            d[copy(a)] = newc
        else
            d[a] = newc
        end
    end
    return _qt_elem(x.torus, d)
end

Base.:-(x::QuantumTorusElement{RT, VT}) where {RT, VT} = _qt_elem(x.torus,
    Dict{Vector{Int}, VT}(copy(a) => -c for (a, c) in x.terms))

function Base.:-(x::QuantumTorusElement{RT, VT}, y::QuantumTorusElement{RT, VT}) where {RT, VT}
    _same_torus(x, y)
    d = Dict{Vector{Int}, VT}(copy(a) => c for (a, c) in x.terms)
    for (a, c) in y.terms
        acc = get(d, a, nothing)
        newc = acc === nothing ? -c : acc - c
        if iszero(newc)
            delete!(d, a)
        elseif acc === nothing
            d[copy(a)] = newc
        else
            d[a] = newc
        end
    end
    return _qt_elem(x.torus, d)
end

function Base.:*(x::QuantumTorusElement{RT, VT}, y::QuantumTorusElement{RT, VT}) where {RT, VT}
    _same_torus(x, y)
    T = x.torus
    d = Dict{Vector{Int}, VT}()
    for (a, ca) in x.terms, (b, cb) in y.terms
        c = ca * cb * T.v^_lambda_form(T, a, b)
        g = a + b
        acc = get(d, g, nothing)
        newc = acc === nothing ? c : acc + c
        iszero(newc) ? delete!(d, g) : (d[g] = newc)
    end
    return _qt_elem(T, d)
end

function _scale(x::QuantumTorusElement{RT, VT}, c) where {RT, VT}
    cf = x.torus.ring(c)
    iszero(cf) && return zero(x.torus)
    return _qt_elem(x.torus,
        Dict{Vector{Int}, VT}(copy(a) => cf * w for (a, w) in x.terms))
end

Base.:*(c::Integer, x::QuantumTorusElement) = _scale(x, c)
Base.:*(x::QuantumTorusElement, c::Integer) = _scale(x, c)
Base.:*(c::AbstractAlgebra.RingElem, x::QuantumTorusElement) = _scale(x, c)
Base.:*(x::QuantumTorusElement, c::AbstractAlgebra.RingElem) = _scale(x, c)

function Base.inv(x::QuantumTorusElement{RT, VT}) where {RT, VT}
    length(x.terms) == 1 || throw(NotInvertible(
        "only monomials are units in the quantum torus; this element has " *
        "$(length(x.terms)) terms"))
    (a, c) = first(x.terms)
    is_unit(c) || throw(NotInvertible(
        "monomial coefficient $c is not a unit in ZZ[v, v^-1]"))
    # (c X^a)⁻¹ = c⁻¹ X^{−a}: the normal-ordering power vanishes since Λ(a,a) = 0.
    return _qt_elem(x.torus, Dict{Vector{Int}, VT}(-a => inv(c)))
end

function Base.:^(x::QuantumTorusElement{RT, VT}, n::Integer) where {RT, VT}
    n == 0 && return one(x.torus)
    n == 1 && return x
    n < 0 && return inv(x)^(-n)
    # O(1) fast path for monomials: Λ(a, a) = 0 so (c X^a)^n = c^n X^{n*a}.
    if length(x.terms) == 1
        (a, c) = first(x.terms)
        return _qt_elem(x.torus, Dict{Vector{Int}, VT}(Int(n) .* a => c^n))
    end
    return Base.power_by_squaring(x, Int(n))
end

# Bar involution on a coefficient: v ↦ v⁻¹.
function _bar_coeff(T::QuantumTorus, c)
    if c isa AbstractAlgebra.FracElem
        F, v = T.ring, T.v
        p, r = numerator(c), denominator(c)
        barp = sum(F(coeff(p, i)) * v^(-i) for i in 0:degree(p); init = zero(F))
        barr = sum(F(coeff(r, i)) * v^(-i) for i in 0:degree(r); init = zero(F))
        return divexact(barp, barr)
    end
    return evaluate(c, T.v^(-1))
end

"""
    bar(x::QuantumTorusElement) → QuantumTorusElement

The bar involution: the `ℤ`-algebra anti-automorphism with `q^{1/2} ↦ q^{−1/2}`
and `X^a ↦ X^a`.  In the bar-invariant normalized basis it acts
coefficientwise by `v ↦ v⁻¹`, and `bar(x·y) == bar(y)·bar(x)`.  Quantum
cluster variables are bar-invariant (see [`is_bar_invariant`](@ref)).
"""
bar(x::QuantumTorusElement{RT, VT}) where {RT, VT} = _qt_elem(x.torus,
    Dict{Vector{Int}, VT}(copy(a) => _bar_coeff(x.torus, c) for (a, c) in x.terms))

"""
    is_bar_invariant(x::QuantumTorusElement) → Bool

Whether `bar(x) == x`.
"""
is_bar_invariant(x::QuantumTorusElement) = bar(x) == x
