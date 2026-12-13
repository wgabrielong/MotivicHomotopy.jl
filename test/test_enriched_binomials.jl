# Virtual Grothendieck-Witt classes and the enriched binomial coefficients of
# Brazelton-Spitz, "Operations on G-sets and the Dress map" [BS26], §2.
#
# Unlike the M2-ported test files, these tests are not ports: expected values
# come from the statements of [BS26] (Prop 2.13, Thms 2.8/2.11/2.14) and from
# hand-checked Grothendieck-Witt arithmetic.
#
# The prime 2 enters every formula through τ_α = ⟨2,α⟩ - ⟨1,2α⟩, so the
# agreement of the two independent descriptions of b_t — the 4-periodic closed
# form (Prop 2.13), which the implementation uses on rank one, and the defining
# quotient b_t = a_t/a_{t²} (Def 2.9) — is verified explicitly below, over QQ
# (α = 2 included) and over finite fields, rather than assumed.

using Test
using Oscar
using MotivicHomotopy

# the zero element of GW(k) as a virtual class, via public API
_zero_virtual(kk) = diagonal_form(kk, 1) - diagonal_form(kk, 1)

# a fixed nonsquare of a finite field of odd order
_a_nonsquare(kk) = first(x for x in kk if !iszero(x) && !is_square(x))

# Definition 2.9 rearranged without series division: a_t(x) = b_t(x)·a_{t²}(x),
# i.e. aⁿ(x) = Σ_{0 ≤ j ≤ n/2} b^{n-2j}(x)·aʲ(x) for every n. Returns the
# first n ≤ N where the identity fails in GW(k), or -1 if it holds throughout.
function _first_def29_failure(x, N)
    for n in 0:N
        rhs = nothing
        for j in 0:div(n, 2)
            term = enriched_binomial(x, n - 2 * j) * pajwani_pal_power(x, j)
            rhs = rhs === nothing ? term : rhs + term
        end
        is_isomorphic_form(pajwani_pal_power(x, n), rhs) || return n
    end
    -1
end

# PL3 for a pre-λ operation: λⁿ(x + y) = Σ_j λʲ(x)λ^{n-j}(y). Returns the
# first n ≤ N where it fails in GW(k), or -1.
function _first_pl3_failure(op, x, y, N)
    for n in 0:N
        rhs = nothing
        for j in 0:n
            term = op(x, j) * op(y, n - j)
            rhs = rhs === nothing ? term : rhs + term
        end
        is_isomorphic_form(op(x + y, n), rhs) || return n
    end
    -1
end

# first irreducible monic degree-n polynomial in t, searching coefficient
# tuples in iteration order (constant and linear coefficients vary first, so
# the trinomial family is exhausted before larger supports)
function _irreducible_poly(t, kk, n)
    n == 1 && return t
    for coeffs in Iterators.product(ntuple(_ -> collect(kk), n)...)
        f = t^n + sum(coeffs[i] * t^(i - 1) for i in 1:n)
        is_irreducible(f) && return f
    end
    error("no irreducible polynomial of degree $n found")
end

@testset "GWVirtualClass — construction, accessors, literal equality" begin
    b2 = diagonal_form(QQ, 2)
    b6 = diagonal_form(QQ, 6)
    v = b2 - b6
    @test v isa GWVirtualClass
    @test gw_positive_part(v) == b2
    @test gw_negative_part(v) == b6
    @test gw_base_field(v) == QQ
    @test v == b2 - b6                       # literal equality on both parts
    @test v != b6 - b2
    @test hash(v) == hash(b2 - b6)
    @test -v == b6 - b2
    @test sprint(show, v) == "[2] ⊖ [6]"
    # one-argument constructor: empty (rank-zero) negative part
    w = GWVirtualClass(b2)
    @test gw_positive_part(w) == b2
    @test form_rank(gw_negative_part(w)) == 0
    # different base fields cannot be mixed
    @test_throws ErrorException diagonal_form(QQ, 1) - diagonal_form(GF(5), 1)
end

@testset "GWVirtualClass — ring operations and invariants" begin
    v = diagonal_form(QQ, 2) - diagonal_form(QQ, 6)
    @test form_rank(v) == 0
    @test form_signature(v) == 0
    @test form_rank(-diagonal_form(QQ, (1, 2, 3))) == -3
    # (⟨2⟩-⟨6⟩) + ⟨6⟩ = ⟨2⟩ (mixed GWClass/virtual arithmetic)
    @test is_isomorphic_form(v + diagonal_form(QQ, 6), diagonal_form(QQ, 2))
    @test is_isomorphic_form(diagonal_form(QQ, 6) + v, diagonal_form(QQ, 2))
    # (⟨2⟩-⟨6⟩)² = ⟨4⟩ + ⟨36⟩ - 2⟨12⟩ = 2⟨1⟩ - 2⟨3⟩
    @test is_isomorphic_form(v * v,
        diagonal_form(QQ, (1, 1)) - diagonal_form(QQ, (3, 3)))
    @test is_isomorphic_form(v - v, _zero_virtual(QQ))
    # named functions are canonical; operators are aliases
    @test gw_direct_sum(v, v) == v + v
    @test gw_tensor_product(v, v) == v * v
    # is_isomorphic_form is Witt-cancellation equality: ⟨1,1⟩-⟨1⟩ = ⟨1⟩
    @test is_isomorphic_form(diagonal_form(QQ, (1, 1)) - diagonal_form(QQ, 1),
                             diagonal_form(QQ, 1))
    @test !is_isomorphic_form(v, _zero_virtual(QQ))   # ⟨2⟩ ≇ ⟨6⟩ over QQ
    # float backends
    vf = hyperbolic_form(Float64) - diagonal_form(Float64, 1)
    @test form_rank(vf) == 1
    @test is_isomorphic_form(vf, diagonal_form(Float64, -1))
    vc = GWClass(ComplexF64[2 0; 0 3]) - GWClass(ComplexF64[5;;])
    @test is_isomorphic_form(vc, diagonal_form(ComplexF64, 1))
end

@testset "[BS26] Notation 2.7 — the class τ_α" begin
    t3 = gw_tau(QQ, 3)
    # the parts are literally the defining forms ⟨2,α⟩ and ⟨1,2α⟩
    @test gw_positive_part(t3) == diagonal_form(QQ, (2, 3))
    @test gw_negative_part(t3) == diagonal_form(QQ, (1, 6))
    @test form_rank(t3) == 0
    @test form_signature(t3) == 0
    # τ_α = 0 iff ⟨2,α⟩ ≅ ⟨1,2α⟩; over QQ this depends on α — the α = 2 case
    # (τ_2 = ⟨2,2⟩ - ⟨1,4⟩ = 0, i.e. ⟨2,2⟩ ≅ ⟨1,1⟩) is a purely 2-adic fact
    @test is_isomorphic_form(gw_tau(QQ, 1), _zero_virtual(QQ))
    @test is_isomorphic_form(gw_tau(QQ, 2), _zero_virtual(QQ))
    @test is_isomorphic_form(gw_tau(QQ, 7), _zero_virtual(QQ))
    @test !is_isomorphic_form(gw_tau(QQ, 3), _zero_virtual(QQ))
    @test !is_isomorphic_form(gw_tau(QQ, 5), _zero_virtual(QQ))
    # 2τ_α = 0 in GW(k) ([PP25, §3]; forced by the period-4 table of Prop 2.13)
    @test is_isomorphic_form(t3 + t3, _zero_virtual(QQ))
    # over a finite field binary forms of equal discriminant are isomorphic,
    # so τ_α = 0 for every α
    for q in (3, 5, 7, 9)
        kk = GF(q)
        @test is_isomorphic_form(gw_tau(kk, 1), _zero_virtual(kk))
        @test is_isomorphic_form(gw_tau(kk, _a_nonsquare(kk)), _zero_virtual(kk))
    end
    @test is_isomorphic_form(gw_tau(Float64, -2.0), _zero_virtual(Float64))
    @test is_isomorphic_form(gw_tau(ComplexF64, 2.0 + 0im), _zero_virtual(ComplexF64))
    @test_throws ErrorException gw_tau(QQ, 0)
    @test_throws ErrorException gw_tau(GF(2), 1)
end

@testset "[BS26] Theorem 2.8 — aⁿ(⟨α⟩) = ⟨α^(n mod 2)⟩ + C(n,2)τ_α" begin
    for alpha in (1, 2, 3, 5, -1, -2, 6//5)
        for n in 0:6
            expected = GWVirtualClass(diagonal_form(QQ, isodd(n) ? alpha : 1))
            for _ in 1:binomial(n, 2)
                expected = expected + gw_tau(QQ, alpha)
            end
            @test is_isomorphic_form(
                pajwani_pal_power(diagonal_form(QQ, alpha), n), expected)
        end
    end
    # over a finite field τ vanishes, so aⁿ(⟨α⟩) ≅ ⟨α^(n mod 2)⟩
    kk = GF(7)
    ns = _a_nonsquare(kk)
    for n in 0:8
        @test is_isomorphic_form(pajwani_pal_power(diagonal_form(kk, ns), n),
                                 diagonal_form(kk, isodd(n) ? ns : 1))
    end
end

@testset "[BS26] Proposition 2.13 — literal 4-periodic table over QQ" begin
    b3 = diagonal_form(QQ, 3)
    @test enriched_binomial(b3, 0) == GWVirtualClass(diagonal_form(QQ, 1))
    @test enriched_binomial(b3, 1) == GWVirtualClass(b3)
    for n in (2, 6, 10)
        @test enriched_binomial(b3, n) == diagonal_form(QQ, 2) - diagonal_form(QQ, 6)
    end
    for n in (3, 7)
        @test enriched_binomial(b3, n) == diagonal_form(QQ, 6) - diagonal_form(QQ, 2)
    end
    for n in (4, 8)
        @test enriched_binomial(b3, n) == diagonal_form(QQ, 1) - diagonal_form(QQ, 3)
    end
    for n in (5, 9)
        @test enriched_binomial(b3, n) == diagonal_form(QQ, 3) - diagonal_form(QQ, 1)
    end
    # α = 2: entries are square-class-normalized, ⟨2α⟩ = ⟨4⟩ → ⟨1⟩
    @test enriched_binomial(diagonal_form(QQ, 2), 2) ==
        diagonal_form(QQ, 2) - diagonal_form(QQ, 1)
    # α a square: every coefficient with n ≥ 2 cancels to 0 (b_t(⟨1⟩) = 1 + t)
    w = enriched_binomial(diagonal_form(QQ, 4), 3)
    @test form_rank(gw_positive_part(w)) == 0
    @test form_rank(gw_negative_part(w)) == 0
    # PL2 holds up to square-class normalization of the entries
    @test enriched_binomial(diagonal_form(QQ, 12), 1) ==
        GWVirtualClass(diagonal_form(QQ, 3))
end

@testset "[BS26] Definition 2.9 — a_t = b_t·a_{t²} in GW(k)" begin
    # This is the cross-check of the two descriptions of b_t: the implementation
    # evaluates b on rank one by the Prop 2.13 table, while aⁿ comes from the
    # independent closed form of Thm 2.8; the identity relates them exactly as
    # in Def 2.9 (using 2τ_α = 0, which is invisible to formal bookkeeping, so
    # the comparison must be — and is — up to isomorphism in GW(k)).
    @test _first_def29_failure(diagonal_form(QQ, 3), 9) == -1
    @test _first_def29_failure(diagonal_form(QQ, 2), 9) == -1     # 2-adic case
    @test _first_def29_failure(diagonal_form(QQ, -5), 8) == -1
    @test _first_def29_failure(diagonal_form(QQ, (2, 10)), 6) == -1
    @test _first_def29_failure(GWClass(QQ[1 2; 2 1]), 6) == -1    # non-diagonal Gram
    @test _first_def29_failure(diagonal_form(QQ, 2) - diagonal_form(QQ, 6), 6) == -1
    @test _first_def29_failure(-diagonal_form(QQ, 3), 6) == -1    # series reciprocal
    for q in (3, 5, 9)
        kk = GF(q)
        @test _first_def29_failure(diagonal_form(kk, (1, _a_nonsquare(kk))), 8) == -1
    end
    @test _first_def29_failure(hyperbolic_form(Float64), 6) == -1
    @test _first_def29_failure(GWClass(ComplexF64[1 0; 0 1]), 6) == -1
end

@testset "Pre-λ axioms PL1-PL3 for a_t and b_t" begin
    xs = (diagonal_form(QQ, (2, 3)), GWClass(QQ[1 2; 2 1]),
          diagonal_form(QQ, 2) - diagonal_form(QQ, 6))
    for op in (enriched_binomial, pajwani_pal_power)
        for x in xs
            @test is_isomorphic_form(op(x, 0), diagonal_form(QQ, 1))   # PL1
            @test is_isomorphic_form(op(x, 1), x)                      # PL2
        end
        # PL3 on mixed honest/virtual inputs, including a non-diagonal Gram
        @test _first_pl3_failure(op, xs[1], xs[2], 5) == -1
        @test _first_pl3_failure(op, xs[1], xs[3], 4) == -1
        kk = GF(5)
        @test _first_pl3_failure(op, diagonal_form(kk, (1, 2)),
                                 diagonal_form(kk, 3), 5) == -1
    end
end

@testset "Well-definedness on isomorphism classes" begin
    # ⟨2,2⟩ ≅ ⟨1,1⟩ over QQ (a 2-adic isomorphism), with entries in different
    # square classes, and a congruent non-diagonal Gram of ⟨2,10⟩ — the
    # operations must agree on all presentations of the same class
    for n in 0:5
        @test is_isomorphic_form(enriched_binomial(diagonal_form(QQ, (2, 2)), n),
                                 enriched_binomial(diagonal_form(QQ, (1, 1)), n))
    end
    beta = diagonal_form(QQ, (2, 10))
    congruent = GWClass(QQ[2 2; 2 12])   # Pᵀ·diag(2,10)·P for P = [1 1; 0 1]
    for n in 0:4
        @test is_isomorphic_form(enriched_binomial(beta, n),
                                 enriched_binomial(congruent, n))
        @test is_isomorphic_form(pajwani_pal_power(beta, n),
                                 pajwani_pal_power(congruent, n))
    end
end

@testset "[BS26] Theorems 2.8/2.11 — Dress compatibility over QQ" begin
    S, (t,) = polynomial_ring(QQ, ["t"])
    # quadratic étale algebras E = QQ[t]/(t² - d), Galois set X = two points
    # swapped by C₂: tr_E ≅ ⟨2,2d⟩; (X choose 2) is a fixed point, so
    # b²(tr_E) ≅ ⟨1⟩; σ²(X) = pt ⊔ X, so a²(tr_E) ≅ ⟨1⟩ + tr_E
    for d in (5, 2, -1, -7, 1, 12)
        A, _ = quo(S, ideal(S, [t^2 - d]))
        tr = algebra_trace_form(A)
        @test is_isomorphic_form(tr, diagonal_form(QQ, (2, 2 * d)))
        @test is_isomorphic_form(enriched_binomial(tr, 1), tr)
        @test is_isomorphic_form(enriched_binomial(tr, 2), diagonal_form(QQ, 1))
        @test form_rank(enriched_binomial(tr, 3)) == 0
        @test is_isomorphic_form(pajwani_pal_power(tr, 2),
                                 diagonal_form(QQ, 1) + tr)
    end
    # cyclic cubic E = QQ[t]/(t³ - 3t - 1) (Galois, group C₃), X = C₃/e:
    # (X choose 2) ≅ X (Example 1.3, no 2-torsion), (X choose 3) = pt,
    # σ²(X) = X ⊔ X
    A3, _ = quo(S, ideal(S, [t^3 - 3 * t - 1]))
    tr3 = algebra_trace_form(A3)
    @test gw_matrix(tr3) == matrix(QQ, [3 0 6; 0 6 3; 6 3 18])
    @test is_isomorphic_form(enriched_binomial(tr3, 2), tr3)
    @test is_isomorphic_form(enriched_binomial(tr3, 3), diagonal_form(QQ, 1))
    @test is_isomorphic_form(pajwani_pal_power(tr3, 2), tr3 + tr3)
    # E = QQ(√2) × QQ(√3), X = X₂ ⊔ X₃ (four points, G = C₂ × C₂): the pair
    # inside each Xᵢ is a fixed point and the four mixed pairs form one free
    # orbit, so b²(tr_E) ≅ ⟨1,1⟩ + tr_L with L = QQ(√2,√3); a 3-subset is the
    # complement of a point, so b³(tr_E) ≅ tr_E, and b⁴(tr_E) ≅ ⟨1⟩
    A22, _ = quo(S, ideal(S, [(t^2 - 2) * (t^2 - 3)]))
    trE = algebra_trace_form(A22)
    S2, (u, v) = polynomial_ring(QQ, ["u", "v"])
    L, _ = quo(S2, ideal(S2, [u^2 - 2, v^2 - 3]))
    trL = algebra_trace_form(L)
    @test is_isomorphic_form(trL, diagonal_form(QQ, (1, 2, 3, 6)))
    @test is_isomorphic_form(enriched_binomial(trE, 2),
                             diagonal_form(QQ, (1, 1)) + trL)
    @test is_isomorphic_form(enriched_binomial(trE, 3), trE)
    @test is_isomorphic_form(enriched_binomial(trE, 4), diagonal_form(QQ, 1))
end

@testset "[BS26] Theorem 2.14 — binomials of F_{q^n}/F_q ([CW24])" begin
    for (q, nmax) in ((3, 5), (5, 5), (7, 4), (9, 3), (13, 4))
        kk = GF(q)
        u = _a_nonsquare(kk)
        S, (t,) = polynomial_ring(kk, ["t"])
        for n in 1:nmax
            A, _ = quo(S, ideal(S, [_irreducible_poly(t, kk, n)]))
            tr = algebra_trace_form(A)
            # trace form of F_{q^n}/F_q: n⟨1⟩ for n odd, (n-1)⟨1⟩ + ⟨u⟩ for n even
            expected_tr = isodd(n) ? diagonal_form(kk, ntuple(_ -> 1, n)) :
                diagonal_form(kk, (ntuple(_ -> 1, n - 1)..., u))
            @test is_isomorphic_form(tr, expected_tr)
            for j in 0:(n + 1)
                if isodd(n)
                    c1, cu = binomial(n, j), 0
                else
                    c1 = binomial(n - 1, j) + binomial(n - 2, j - 2)
                    cu = binomial(n - 2, j - 1)
                end
                rhs = c1 + cu == 0 ? _zero_virtual(kk) :
                    diagonal_form(kk, (ntuple(_ -> 1, c1)..., ntuple(_ -> u, cu)...))
                @test is_isomorphic_form(enriched_binomial(tr, j), rhs)
            end
        end
        # τ = 0 over F_q, so the period-4 table collapses to period 2 for n ≥ 2
        for n in 2:5
            @test is_isomorphic_form(enriched_binomial(diagonal_form(kk, u), n),
                                     enriched_binomial(diagonal_form(kk, u), n + 2))
        end
    end
end

@testset "Classical degeneration over RR and CC" begin
    # over CC a form is its rank, so bⁿ is the classical binomial and aⁿ the
    # classical multichoose ("with repetition") coefficient
    c4 = GWClass(ComplexF64[1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1])
    for n in 0:5
        @test form_rank(enriched_binomial(c4, n)) == binomial(4, n)
        @test form_rank(pajwani_pal_power(c4, n)) == binomial(4 + n - 1, n)
    end
    # positive-definite forms over RR behave the same way
    r3 = diagonal_form(Float64, (1, 1, 1))
    for n in 0:4
        @test form_rank(enriched_binomial(r3, n)) == binomial(3, n)
        @test form_signature(enriched_binomial(r3, n)) == binomial(3, n)
    end
    # b²(⟨1,-1⟩) = b¹(⟨1⟩)b¹(⟨-1⟩) + b²(⟨-1⟩) = ⟨-1⟩ + (⟨2⟩-⟨-2⟩) ≅ ⟨1⟩ over RR
    @test is_isomorphic_form(enriched_binomial(hyperbolic_form(Float64), 2),
                             diagonal_form(Float64, 1))
end

@testset "Enriched operations — unsupported inputs" begin
    @test_throws ErrorException enriched_binomial(diagonal_form(QQ, 3), -1)
    @test_throws ErrorException pajwani_pal_power(diagonal_form(QQ, 3), -2)
    # classes over an étale algebra (not a field) are rejected
    S, (t,) = polynomial_ring(QQ, ["t"])
    A, _ = quo(S, ideal(S, [t^2 - 1]))
    beta_etale = diagonal_form(A, A(1))
    @test_throws ErrorException enriched_binomial(beta_etale, 1)
    # so is an étale algebra as the base of τ_α, for a unit or a zero divisor
    @test_throws ErrorException gw_tau(A, 1)
    @test_throws ErrorException gw_tau(A, A(t - 1))
    # non-étale algebra has a degenerate trace form
    B, _ = quo(S, ideal(S, [t^2]))
    @test_throws ErrorException algebra_trace_form(B)
end
