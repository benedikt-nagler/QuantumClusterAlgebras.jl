using LinearAlgebra: Diagonal

# ClusterAlgebras.jl's scalar quantum-dilogarithm coefficients, harvested through
# public API.  The factors 𝔼(ŷ^γ) of ks_dilog have charge-independent
# coefficients, so the rank-1 word on A₁ (single charge [1]) exposes the bare
# series.
function _ks_dilog_coeffs(d::Int)
    c = ks_dilog_product(quantum_dilog_word(Quiver(:A, 1), [1]);
                         truncation_degree = d)
    return [c[[n]] for n in 0:d]
end

# ClusterAlgebras.jl's factor 𝔼(ŷ^γ), transported into this package's y-torus by
# Φ = bar.
function _transported_factor(Ty, cs, γ, d)
    terms = Dict(n .* γ => cs[n + 1] for n in 0:(d ÷ sum(γ)))
    return bar(QuantumTorusElement(Ty, terms))
end

_trunc(x, d) = Dict(a => c for (a, c) in x.terms if sum(a) <= d)

@testset "quantum y-variables" begin

    # ─── The gate: Λ-sign reconciliation against the ks_dilog layer ──────────
    #
    # This package quantizes the x-lattice with the standard BZ sign
    # B̃ᵀΛ = (+D | 0), so the induced form on the ŷ-sublattice is Λ_ŷ = B̃ᵀΛB̃ = D·B.
    # ClusterAlgebras.jl's charge lattice carries Λ_y = Bᵀ.  These agree up to an
    # overall sign exactly in the skew-symmetric case, and only D·B is a skew
    # form in general.
    @testset "Λ-sign reconciliation (ks_dilog bridge)" begin

        # G1 - the induced form is D·B, and it is skew in every type.
        @testset "induced form B̃ᵀΛB̃ = D·B" begin
            for (letter, rank) in ((:A, 2), (:A, 3), (:B, 2), (:G, 2))
                q  = Quiver(letter, rank)
                s  = quantum_seed(q)
                n  = q.n_mutable
                B̃  = s.pair.quiver.B[:, 1:n]
                DB = Matrix(Diagonal(q.d) * q.B)
                @test transpose(B̃) * s.pair.lambda * B̃ == DB
                @test DB == -transpose(DB)              # skew in every type
                @test lambda_matrix(quantum_y_torus(s)) == DB
                # Path-independence: the ŷ-form is read off the initial seed.
                for path in ([1], [1, 2], [2, 1, 2])
                    all(<=(n), path) || continue
                    @test lambda_matrix(quantum_y_torus(mutate(s, path))) == DB
                end
            end
        end

        # G2 - the sign, and the fact that Bᵀ is simply-laced only while D·B is not.
        @testset "sign vs ClusterAlgebras.jl, Bᵀ not skew outside simply-laced" begin
            for (letter, rank) in ((:B, 2), (:G, 2))
                Bᵀ = permutedims(Quiver(letter, rank).B)
                @test Bᵀ != -transpose(Bᵀ)              # not a skew form
            end
            # ClusterAlgebras.jl carries Λ = −D·B, so the identity below is not
            # simply-laced-only: it holds wherever the symmetrizer does.
            for (letter, rank) in ((:A, 2), (:A, 3), (:B, 2), (:G, 2))
                q   = Quiver(letter, rank)
                seq = first(maximal_green_sequences(Seed(q)))
                w   = quantum_dilog_word(q, seq)
                @test w.skew == -transpose(w.skew)
                @test lambda_matrix(quantum_y_torus(quantum_seed(q))) == -w.skew
                @test -w.skew == Matrix(Diagonal(q.d) * q.B)
            end
        end

        # G3 - the running oracle: ClusterAlgebras.jl's dilogarithm product, transported by
        # Φ = bar, equals the same ordered product formed in this package's
        # y-torus.  Φ is an algebra ISOmorphism T_Λ → T_{−Λ}, so the factor order
        # is preserved.
        @testset "transported ks_dilog product agrees" begin
            d  = 6
            q  = Quiver(:A, 2)
            Ty_laurent = quantum_y_torus(quantum_seed(q))
            cs = _ks_dilog_coeffs(d)
            F = parent(cs[2])
            vf = F(gen(base_ring(F)))
            Ty = QuantumTorus(lambda_matrix(Ty_laurent), F, vf)
            @test parent(cs[2]) === coeff_ring(Ty)
            for seq in maximal_green_sequences(Seed(q))
                γs = ordered_c_vectors(q, seq)
                P4 = one(Ty)
                for γ in γs
                    P4 = P4 * _transported_factor(Ty, cs, γ, d)
                end
                P1 = ks_dilog_product(quantum_dilog_word(q, seq);
                                      truncation_degree = d)
                @test _trunc(P4, d) == bar(QuantumTorusElement(Ty, P1)).terms
            end
        end

        @testset "non-injective lattice_map accumulates colliding exponents" begin
            Tsrc = QuantumTorus(zeros(Int, 2, 2))
            Tdst = QuantumTorus(zeros(Int, 1, 1))
            X = gens(Tsrc)
            M = [1 1]
            y = lattice_map(X[1] + X[2], Tdst, M)
            @test y == 2 * gens(Tdst)[1]
            @test iszero(lattice_map(X[1] - X[2], Tdst, M))
        end
    end

    # ─── The ŷ-variables themselves ──────────────────────────────────────────
    @testset "quantum ŷ" begin
        for (letter, rank) in ((:A, 2), (:A, 3), (:B, 2), (:G, 2))
            q  = Quiver(letter, rank)
            s  = quantum_seed(q)
            n  = q.n_mutable
            B̃  = initial_exchange_matrix(s)
            Ty = quantum_y_torus(s)
            v  = s.torus.v
            Ŷ  = quantum_y_hat(s)

            # Y1 - three routes to the same object.
            @testset "$letter$rank: routes agree" begin
                for j in 1:n
                    @test Ŷ[j] == monomial(s.torus, B̃[:, j])
                    @test Ŷ[j] == quantum_y_hat(s, j)
                    @test Ŷ[j] == evaluate_y_hat(gens(Ty)[j], s)
                end
            end

            # Y2 - the induced form, verified by multiplying rather than by a
            # matrix identity:  Ŷ_i Ŷ_j = q^{(DB)_ij} Ŷ_j Ŷ_i.
            @testset "$letter$rank: ŷ q-commutation is D·B" begin
                DB = Matrix(Diagonal(q.d) * q.B)
                for i in 1:n, j in 1:n
                    @test Ŷ[i] * Ŷ[j] == v^(2 * DB[i, j]) * (Ŷ[j] * Ŷ[i])
                end
            end

            # Y3 - the ŷ-embedding is a ring homomorphism.  This is what makes
            # "F^q evaluated at the ŷ's" well defined.
            @testset "$letter$rank: evaluate_y_hat is a ring map" begin
                g = gens(Ty)
                fs = n >= 2 ?
                     [g[1] + one(Ty), g[1] * g[2] + g[2], g[1]^2 - g[2]] :
                     [g[1] + one(Ty)]
                for a in fs, b in fs
                    @test evaluate_y_hat(a * b, s) ==
                          evaluate_y_hat(a, s) * evaluate_y_hat(b, s)
                    @test evaluate_y_hat(a + b, s) ==
                          evaluate_y_hat(a, s) + evaluate_y_hat(b, s)
                end
                @test evaluate_y_hat(one(Ty), s) == one(s.torus)
            end

            # Y6 - the ŷ's are read off the initial seed, so the mutation path
            # cannot change them.
            @testset "$letter$rank: path-independent" begin
                _walk_seeds(s, 3) do t
                    @test quantum_y_hat(t) == Ŷ
                    @test initial_exchange_matrix(t) == B̃
                end
            end
        end
    end

    # Y5 / G4 - the classical shadow: the quantum ŷ specializes to
    # ClusterAlgebras.jl's ŷ, and the frozen quantum variables to its geometric
    # y's.
    @testset "classical limit vs ClusterAlgebras.jl's ŷ" begin
        for (letter, rank) in ((:A, 2), (:A, 3), (:B, 2))
            q  = Quiver(letter, rank)
            s  = quantum_seed(q)
            n  = q.n_mutable
            sg = extend_geometric(Seed(initial_quiver(s)))
            yh = y_hat(sg)
            yv = y_variables(sg; semifield = :geometric)
            for j in 1:n
                @test classical_limit(quantum_y_hat(s, j), sg.cluster) == yh[j]
                @test classical_limit(s.variables[n + j], sg.cluster) == yv[j]
            end
        end
    end

    # ─── Error paths ─────────────────────────────────────────────────────────
    @testset "errors" begin
        s  = quantum_seed(Quiver(:A, 2))
        Ty = quantum_y_torus(s)
        B̃  = initial_exchange_matrix(s)

        # Y4 - a lattice map that does not intertwine the forms: doubling the
        # lattice map scales the pulled-back form by 4.
        @test_throws InvalidQuantization lattice_map(gens(Ty)[1], s.torus, 2 .* B̃)
        # Shape mismatches.
        @test_throws TorusMismatch lattice_map(gens(Ty)[1], s.torus, B̃[:, 1:1])
        @test_throws TorusMismatch lattice_map(gens(Ty)[1], Ty, B̃)
        # Vertex out of range.
        @test_throws ClusterAlgebras.InvalidVertex quantum_y_hat(s, 3)
    end
end
