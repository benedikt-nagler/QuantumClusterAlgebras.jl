abstract type QuantumClusterError <: Exception end

# The pair (B̃, Λ) fails the Berenstein–Zelevinsky compatibility condition
# B̃ᵀΛ = (D | 0) with D a positive diagonal matrix.
struct IncompatiblePair <: QuantumClusterError
    reason::String
end

# Arithmetic mixing elements of different quantum tori (different Λ), or an
# exponent vector of the wrong length.
struct TorusMismatch <: QuantumClusterError
    msg::String
end

# Inverse (or negative power) of a quantum-torus element that is not a single
# monomial - only monomials are units in the quantum torus.
struct NotInvertible <: QuantumClusterError
    msg::String
end

# Exact division found no quotient. For quantum exchange relations this cannot
# happen (the quantum Laurent phenomenon); if it does, a convention is wrong
# or the input was not a genuine exchange relation.
struct ExactDivisionFailure <: QuantumClusterError
    msg::String
end

# Input outside the scope of the canonical quantization (or another
# constructor's contract).
struct InvalidQuantization <: QuantumClusterError
    msg::String
end

Base.showerror(io::IO, e::IncompatiblePair) =
    print(io, "IncompatiblePair: $(e.reason)")

Base.showerror(io::IO, e::TorusMismatch) =
    print(io, "TorusMismatch: $(e.msg)")

Base.showerror(io::IO, e::NotInvertible) =
    print(io, "NotInvertible: $(e.msg)")

Base.showerror(io::IO, e::ExactDivisionFailure) =
    print(io, "ExactDivisionFailure: $(e.msg)")

Base.showerror(io::IO, e::InvalidQuantization) =
    print(io, "InvalidQuantization: $(e.msg)")
