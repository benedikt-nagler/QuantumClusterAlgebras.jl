function Base.show(io::IO, T::QuantumTorus)
    print(io, "QuantumTorus of rank ", nvariables(T),
          " over Frac(ZZ[v]), v = q^(1/2)")
end

function Base.show(io::IO, x::QuantumTorusElement)
    if iszero(x)
        print(io, "0")
        return
    end
    ks = sort!(collect(keys(x.terms)); rev = true)
    parts = String[]
    for a in ks
        c = x.terms[a]
        mono = all(iszero, a) ? "" : "X" * string(a)
        cs = string(c)
        piece = if isempty(mono)
            cs
        elseif isone(c)
            mono
        else
            needs_parens = occursin('+', cs) || occursin('-', cs) || occursin('/', cs)
            (needs_parens ? "($cs)" : cs) * "*" * mono
        end
        push!(parts, piece)
    end
    print(io, join(parts, " + "))
end

function Base.show(io::IO, p::CompatiblePair)
    m = p.quiver.n_mutable + p.quiver.n_frozen
    print(io, "CompatiblePair on ", m, " vertices (", p.quiver.n_mutable,
          " mutable), d = ", p.d)
end

function Base.show(io::IO, s::QuantumSeed)
    m = length(s.variables)
    print(io, "QuantumSeed on ", m, " vertices (", s.pair.quiver.n_mutable,
          " mutable), mutation path ", s.mutation_path)
end
