# Quadratically enriched binomial coefficients: §2 of Brazelton–Spitz,
# "Operations on G-sets and the Dress map" [BS26], building on the power
# structure of Pajwani–Pál [PP25].
#
# The operations implemented here:
#   gw_tau            τ_α = ⟨2,α⟩ - ⟨1,2α⟩                       [BS26, Notation 2.7]
#   pajwani_pal_power aⁿ, from a_t(⟨α⟩) = 1/(1-⟨α⟩t) + τ_α t²/(1-t)³
#                                                                 [BS26, Theorem 2.8]
#   enriched_binomial bⁿ, from b_t = a_t/a_{t²}                   [BS26, Definition 2.9]
#   algebra_trace_form  the trace form of a finite étale algebra  [BS26, §2.1]
#
# Both a_t and b_t are pre-λ structures: λ⁰(x) = 1, λ¹(x) = x, and
# λ_t(x+y) = λ_t(x)λ_t(y) (PL1–PL3), so their values on arbitrary virtual
# classes are determined by the rank-one values via products and reciprocals
# of power series. On rank one, bⁿ is evaluated through the eventually
# 4-periodic closed form of [BS26, Proposition 2.13]; the test suite checks it
# against the defining quotient b_t = a_t/a_{t²} coefficient by coefficient
# (the prime 2 enters through every τ_α, so this equality is tested, not
# assumed).
#
# Internal representation: a series coefficient is a formal difference of
# diagonal forms, stored as a pair of entry multisets. Every entry is kept as
# a square-class representative (squarefree integer over ℚ; 1 or a fixed
# nonsquare over 𝔽_q; ±1 over ℝ; 1 over ℂ), and literally equal entries on the
# two sides cancel — both are exact identities in GW(k), not simplifications
# up to isomorphism. Consequently the pre-λ identities PL2/PL3 hold on the
# returned values up to is_isomorphic_form, not literal equality.

# --- square-class representatives ---------------------------------------------------

const _ENRICHED_FIELD_ERR = "the enriched pre-λ operations are implemented over QQ, " *
    "finite fields of odd characteristic, RR (Float64), and CC (ComplexF64)"

_square_class_rep(kk::QQField, a::QQFieldElem) = kk(_squarefree_part(a))

function _square_class_rep(kk::FinField, a::FinFieldElem)
    characteristic(kk) != 2 || error(_ENRICHED_FIELD_ERR)
    is_square(a) ? one(kk) : _nonsquare_rep(kk)
end

_square_class_rep(::Type{Float64}, a::Float64) = a > 0 ? 1.0 : -1.0
_square_class_rep(::Type{ComplexF64}, ::ComplexF64) = ComplexF64(1)
_square_class_rep(::Any, ::Any) = error(_ENRICHED_FIELD_ERR)

# fixed nonsquare representative: -1 when it is a nonsquare, otherwise the first
# nonsquare in the field's iteration order (deterministic per field)
function _nonsquare_rep(kk::FinField)
    is_square(kk(-1)) || return kk(-1)
    for y in kk
        iszero(y) || is_square(y) || return y
    end
    error("finite field of odd characteristic has no nonsquare — unreachable")
end

_entry_type(kk::Ring) = elem_type(kk)
_entry_type(::Type{T}) where {T <: Union{Float64, ComplexF64}} = T

_one_entry(kk) = _square_class_rep(kk, _coerce_into_or_error(kk, 1))
_two_entry(kk) = _square_class_rep(kk, _coerce_into_or_error(kk, 2))

# --- virtual series coefficients ----------------------------------------------------
# A coefficient is a virtual class pos - neg with both parts diagonal, stored as
# entry multisets of square-class representatives.

struct _VirtCoeff{S}
    pos::Vector{S}
    neg::Vector{S}
end

# cancel literally equal entries between the two multisets (⟨x⟩ - ⟨x⟩ = 0 in GW(k))
function _multiset_difference(pos::Vector{S}, neg::Vector{S}) where {S}
    p = copy(pos)
    n = S[]
    for x in neg
        i = findfirst(y -> y == x, p)
        i === nothing ? push!(n, x) : deleteat!(p, i)
    end
    _VirtCoeff{S}(p, n)
end

_vc_zero(kk) = (S = _entry_type(kk); _VirtCoeff{S}(S[], S[]))
_vc_one(kk) = (S = _entry_type(kk); _VirtCoeff{S}([_one_entry(kk)], S[]))

_vc_add(a::_VirtCoeff{S}, b::_VirtCoeff{S}) where {S} =
    _multiset_difference(vcat(a.pos, b.pos), vcat(a.neg, b.neg))
_vc_neg(a::_VirtCoeff{S}) where {S} = _VirtCoeff{S}(a.neg, a.pos)

# ⟨x⟩⟨y⟩ = ⟨xy⟩ on entries; products are re-normalized to square-class reps
function _vc_mul(kk, a::_VirtCoeff{S}, b::_VirtCoeff{S}) where {S}
    pos = S[]
    neg = S[]
    for x in a.pos, y in b.pos
        push!(pos, _square_class_rep(kk, x * y))
    end
    for x in a.neg, y in b.neg
        push!(pos, _square_class_rep(kk, x * y))
    end
    for x in a.pos, y in b.neg
        push!(neg, _square_class_rep(kk, x * y))
    end
    for x in a.neg, y in b.pos
        push!(neg, _square_class_rep(kk, x * y))
    end
    _multiset_difference(pos, neg)
end

# --- truncated power series over virtual coefficients -------------------------------
# A series is a Vector of coefficients for t⁰, …, t^N (index n+1 ↔ degree n).

_series_of_one(kk, N::Int) = [n == 0 ? _vc_one(kk) : _vc_zero(kk) for n in 0:N]

function _series_mul(kk, A::Vector, B::Vector)
    N = length(A) - 1
    map(0:N) do n
        acc = _vc_zero(kk)
        for i in 0:n
            acc = _vc_add(acc, _vc_mul(kk, A[i + 1], B[n - i + 1]))
        end
        acc
    end
end

# reciprocal of a series with constant coefficient 1 (both rank-one series below
# have λ⁰ = 1 by PL1): tₙ = -∑_{j=1}^{n} aⱼ t_{n-j}
function _series_inv(kk, A::Vector)
    N = length(A) - 1
    T = similar(A)
    T[1] = _vc_one(kk)
    for n in 1:N
        acc = _vc_zero(kk)
        for j in 1:n
            acc = _vc_add(acc, _vc_mul(kk, A[j + 1], T[n - j + 1]))
        end
        T[n + 1] = _vc_neg(acc)
    end
    T
end

# --- rank-one series ----------------------------------------------------------------

# a_t(⟨α⟩) = 1/(1-⟨α⟩t) + τ_α t²/(1-t)³ [BS26, Theorem 2.8], expanded:
# aⁿ(⟨α⟩) = ⟨α^(n mod 2)⟩ + binomial(n,2)·τ_α, with τ_α = ⟨2,α⟩ - ⟨1,2α⟩.
# `alpha` must already be a square-class representative.
function _pp_rank1_series(kk, alpha, N::Int)
    S = _entry_type(kk)
    r1 = _one_entry(kk)
    r2 = _two_entry(kk)
    r2a = _square_class_rep(kk, _coerce_into_or_error(kk, 2) * alpha)
    map(0:N) do n
        pos = S[isodd(n) ? alpha : r1]
        neg = S[]
        for _ in 1:binomial(n, 2)
            push!(pos, r2)
            push!(pos, alpha)
            push!(neg, r1)
            push!(neg, r2a)
        end
        _multiset_difference(pos, neg)
    end
end

# b_t(⟨α⟩) by the eventually 4-periodic closed form [BS26, Proposition 2.13]:
#   b⁰ = 1,   b¹ = ⟨α⟩,   and for n ≥ 2
#   bⁿ = ⟨2⟩-⟨2α⟩ (n ≡ 2), ⟨2α⟩-⟨2⟩ (n ≡ 3), 1-⟨α⟩ (n ≡ 0), ⟨α⟩-1 (n ≡ 1) mod 4.
# `alpha` must already be a square-class representative.
function _eb_rank1_series(kk, alpha, N::Int)
    S = _entry_type(kk)
    r1 = _one_entry(kk)
    r2 = _two_entry(kk)
    r2a = _square_class_rep(kk, _coerce_into_or_error(kk, 2) * alpha)
    map(0:N) do n
        n == 0 && return _vc_one(kk)
        n == 1 && return _VirtCoeff{S}([alpha], S[])
        m = n % 4
        m == 2 && return _multiset_difference([r2], [r2a])
        m == 3 && return _multiset_difference([r2a], [r2])
        m == 0 && return _multiset_difference([r1], [alpha])
        return _multiset_difference([alpha], [r1])
    end
end

# --- pre-λ series of an arbitrary virtual class -------------------------------------
# PL3: λ_t(x + y) = λ_t(x)λ_t(y), so λ_t(P - N) = ∏ λ_t(⟨p⟩) · ∏ λ_t(⟨q⟩)⁻¹ over
# diagonalizations P ≅ ⟨p₁, …⟩, N ≅ ⟨q₁, …⟩.
function _prelambda_series(v::GWVirtualClass, N::Int, rank1_series)
    kk = gw_algebra(gw_positive_part(v))
    S = _series_of_one(kk, N)
    for e in diagonal_entries(gw_positive_part(v))
        S = _series_mul(kk, S, rank1_series(kk, _square_class_rep(kk, e), N))
    end
    for e in diagonal_entries(gw_negative_part(v))
        S = _series_mul(kk, S, _series_inv(kk, rank1_series(kk, _square_class_rep(kk, e), N)))
    end
    S
end

function _prelambda_value(x::Union{GWClass, GWVirtualClass}, n::Integer, rank1_series,
                          name::String)
    n >= 0 || error(name * " is defined for nonnegative indices only")
    v = x isa GWClass ? GWVirtualClass(x) : x
    kk = gw_algebra(gw_positive_part(v))
    c = _prelambda_series(v, Int(n), rank1_series)[Int(n) + 1]
    GWVirtualClass(GWClass(_diag_gram(kk, c.pos)), GWClass(_diag_gram(kk, c.neg)))
end

# --- public operations --------------------------------------------------------------

"""
    gw_tau(kk, alpha)

The rank-zero virtual class ``τ_α = ⟨2, α⟩ - ⟨1, 2α⟩ ∈ \\text{GW}(k)`` attached to a
unit ``α`` of the field `kk` ([PP25, §3]; [BS26, Notation 2.7]; denoted ``t_α``
in [PP25]). The parts of the returned [`GWVirtualClass`](@ref) are literally
the two defining diagonal forms.

``τ_α`` measures the failure of ``⟨1, 2α⟩ ≅ ⟨2, α⟩``: it vanishes in ``\\text{GW}(k)``
whenever these binary forms are isomorphic — always over finite fields, ``\\mathbb{R}``,
and ``\\mathbb{C}``, but not over ``\\mathbb{Q}`` (e.g. ``τ_3 ≠ 0``). It is the correction term in the
Pajwani–Pál structure [`pajwani_pal_power`](@ref) and thereby enters
[`enriched_binomial`](@ref); the prime 2 in its definition is what makes
these operations sensitive to 2-adic behavior.

# Examples
```julia-repl
julia> gw_tau(QQ, 3)
[2   0]
[0   3]
 ⊖
[1   0]
[0   6]

julia> form_rank(gw_tau(QQ, 3))
0

julia> is_isomorphic_form(gw_tau(QQ, 1), diagonal_form(QQ, 1) - diagonal_form(QQ, 1))
true

julia> is_isomorphic_form(gw_tau(GF(5), 2), hyperbolic_form(GF(5)) - hyperbolic_form(GF(5)))
true
```

# References
- [BS26] T. Brazelton and B. Spitz, *Operations on G-sets and the Dress map*, 2026. arXiv:2610.23758.
- [PP25] J. Pajwani and A. Pál, *Power structures on the Grothendieck–Witt ring and the motivic Euler characteristic*, Ann. K-Theory 10 (2025), no. 2, 123–152.

See also [`pajwani_pal_power`](@ref), [`enriched_binomial`](@ref),
[`GWVirtualClass`](@ref).
"""
function gw_tau(kk, alpha)
    kk isa Ring && characteristic(kk) == 2 &&
        error("gw_tau requires characteristic not 2")
    c = _coerce_into_or_error(kk, alpha)
    iszero(c) && error("gw_tau requires alpha to be a unit")
    # the diagonal-form builders accept a finite étale algebra, so nothing below
    # would refuse one; reject an unsupported base here, as the other enriched
    # operations do
    _square_class_rep(kk, c)
    two = _coerce_into_or_error(kk, 2)
    GWVirtualClass(diagonal_form(kk, (2, c)), diagonal_form(kk, (1, two * c)))
end

"""
    pajwani_pal_power(beta, n)

The ``n``-th Pajwani–Pál operation ``a^n(β) ∈ \\text{GW}(k)`` of a [`GWClass`](@ref)
or [`GWVirtualClass`](@ref) `beta`, returned as a [`GWVirtualClass`](@ref).

The operations ``a^n`` form the pre-λ structure ``a_t(x) = ∑_n a^n(x) t^n`` on
``\\text{GW}(k)`` constructed in [PP25], determined by PL1–PL3
(``a_t(x + y) = a_t(x)a_t(y)``) together with the rank-one values

```math
a_t(⟨α⟩) = \\frac{1}{1 - ⟨α⟩t} + τ_α \\frac{t^2}{(1 - t)^3},
```

that is, ``a^n(⟨α⟩) = ⟨α^{n \\bmod 2}⟩ + \\binom{n}{2} τ_α`` with ``τ_α`` as in
[`gw_tau`](@ref). For a finite Galois extension ``L/k`` with group ``G``, the
Dress map ``A(G) → \\text{GW}(k)`` intertwines symmetric powers of finite ``G``-sets
with these operations ([BS26, Theorem 2.8]): on the trace form of a finite
étale algebra ``E`` (see [`algebra_trace_form`](@ref)), ``a^n(\\text{tr}_E)`` is the
trace form of the ``n``-th symmetric power. Its binomial counterpart is
[`enriched_binomial`](@ref).

Entries of the result are square-class representatives (squarefree over ``\\mathbb{Q}``;
1 or a fixed nonsquare over ``\\mathbb{F}_q``; ``±1`` over ``\\mathbb{R}``; 1 over ``\\mathbb{C}``) and literally
equal entries of the two parts are canceled, so the pre-λ identities hold on
the returned values up to [`is_isomorphic_form`](@ref) rather than literal
equality. Supported base fields: ``\\mathbb{Q}``, finite fields of odd characteristic,
``\\mathbb{R}`` (`Float64`), ``\\mathbb{C}`` (`ComplexF64`).

# Examples

``a^2(⟨α⟩) = 1 + τ_α``, and the trace form of ``\\mathbb{Q}[t]/(t^2 - d)`` is
``⟨2, 2d⟩``, whose second power is the trace form of ``k × k[\\sqrt{d}]``:

```julia-repl
julia> pajwani_pal_power(diagonal_form(QQ, 5), 2)
[2   0]
[0   5]
 ⊖
[10]

julia> beta = diagonal_form(QQ, (2, 10));    # trace form of QQ[t]/(t² - 5)

julia> is_isomorphic_form(pajwani_pal_power(beta, 2),
                          gw_direct_sum(diagonal_form(QQ, 1), beta))
true
```

# References
- [BS26] T. Brazelton and B. Spitz, *Operations on G-sets and the Dress map*, 2026. arXiv:2610.23758.
- [PP25] J. Pajwani and A. Pál, *Power structures on the Grothendieck–Witt ring and the motivic Euler characteristic*, Ann. K-Theory 10 (2025), no. 2, 123–152.

See also [`enriched_binomial`](@ref), [`gw_tau`](@ref),
[`algebra_trace_form`](@ref).
"""
pajwani_pal_power(beta::Union{GWClass, GWVirtualClass}, n::Integer) =
    _prelambda_value(beta, n, _pp_rank1_series, "pajwani_pal_power")

"""
    enriched_binomial(beta, j)

The quadratically enriched binomial coefficient ``b^j(β) ∈ \\text{GW}(k)`` of a
[`GWClass`](@ref) or [`GWVirtualClass`](@ref) `beta`, returned as a
[`GWVirtualClass`](@ref).

The operations ``b^j`` form the pre-λ structure
``b_t(x) = a_t(x)/a_{t^2}(x)`` on ``\\text{GW}(k)`` of [BS26, Definition 2.9], where
``a_t`` is the Pajwani–Pál structure ([`pajwani_pal_power`](@ref)). They
extend the quadratically enriched binomial coefficients of
Brugallé–Wickelgren from trace forms to arbitrary (virtual)
Grothendieck–Witt classes: for a finite étale ``k``-algebra ``E``
corresponding to a Galois set ``X``,

```math
b^j(\\text{tr}_E) = \\binom{E/k}{j}
```

is the trace form of the étale algebra of the ``j``-element-subsets set
``\\binom{X}{j}`` ([BS26, Theorem 2.11]; [BW25]). In particular it depends only
on the trace form of ``E``, not on ``E`` itself ([BS26, Corollary 2.12]), and
over a finite field it recovers the closed formula of Chen–Wickelgren
([CW24]; [BS26, Theorem 2.14]). Over ``\\mathbb{C}`` (every form is determined by its
rank) it degenerates to the classical binomial:
``b^j`` of a rank-``r`` form has rank ``\\binom{r}{j}``.

On rank-one classes ``b_t`` is evaluated by the eventually 4-periodic closed
form of [BS26, Proposition 2.13],

```math
b^n(⟨α⟩) = 1,\\ ⟨α⟩\\ (n = 0, 1),\\qquad
⟨2⟩ - ⟨2α⟩,\\ ⟨2α⟩ - ⟨2⟩,\\ 1 - ⟨α⟩,\\ ⟨α⟩ - 1\\quad (n ≡ 2, 3, 0, 1 \\bmod 4,\\ n ≥ 2),
```

and extended to arbitrary classes by PL3; the test suite verifies this
against the defining quotient ``a_t/a_{t^2}``. Entry normalization and the
supported base fields are as described in [`pajwani_pal_power`](@ref).

# Examples
```julia-repl
julia> enriched_binomial(diagonal_form(QQ, 3), 6)    # n ≡ 2 mod 4: ⟨2⟩ - ⟨6⟩
[2]
 ⊖
[6]

julia> beta = diagonal_form(QQ, (2, 10));    # trace form of E = QQ[t]/(t² - 5)

julia> enriched_binomial(beta, 2)            # binom(E/QQ, 2): the point ⟨X choose 2⟩
[2   0]
[0   2]
 ⊖
[1]

julia> is_isomorphic_form(enriched_binomial(beta, 2), diagonal_form(QQ, 1))
true

julia> form_rank(enriched_binomial(hyperbolic_form(Float64, 6), 2))
15
```

# References
- [BS26] T. Brazelton and B. Spitz, *Operations on G-sets and the Dress map*, 2026. arXiv:2610.23758.
- [BW25] E. Brugallé and K. Wickelgren, *A quadratic Abramovich–Bertram formula*, 2025. arXiv:2506.17854.
- [CW24] C. Chen and K. Wickelgren, *Quadratically enriched binomial coefficients over a finite field*, 2024. arXiv:2412.14277.
- [PP25] J. Pajwani and A. Pál, *Power structures on the Grothendieck–Witt ring and the motivic Euler characteristic*, Ann. K-Theory 10 (2025), no. 2, 123–152.

See also [`pajwani_pal_power`](@ref), [`gw_tau`](@ref),
[`algebra_trace_form`](@ref), [`GWVirtualClass`](@ref).
"""
enriched_binomial(beta::Union{GWClass, GWVirtualClass}, j::Integer) =
    _prelambda_value(beta, j, _eb_rank1_series, "enriched_binomial")

"""
    algebra_trace_form(A)

The trace form of a finite étale algebra `A` over its coefficient field
``k``, as a [`GWClass`](@ref) over ``k``: the symmetric bilinear form
``(e_1, e_2) ↦ \\text{Tr}_{A/k}(e_1 e_2)`` on the monomial basis of `A` (the Gram
matrix of [`algebra_trace`](@ref) values). Errors if the algebra is not
finite étale over a field — equivalently, if this form is degenerate.

Under the Galois correspondence the trace form is the image of the
``G``-set corresponding to ``A`` under the Dress map ``A(G) → \\text{GW}(k)``
([BS26, §2.1]), which makes it the natural input for
[`enriched_binomial`](@ref) and [`pajwani_pal_power`](@ref): for example
``b^j(\\text{tr}_A)`` is the Brugallé–Wickelgren binomial coefficient
``\\binom{A/k}{j}``.

# Examples
```julia-repl
julia> S, (t,) = polynomial_ring(QQ, ["t"]);

julia> A, _ = quo(S, ideal(S, [t^2 - 5]));

julia> algebra_trace_form(A)
[2    0]
[0   10]
```

# References
- [BS26] T. Brazelton and B. Spitz, *Operations on G-sets and the Dress map*, 2026. arXiv:2610.23758.

See also [`algebra_trace`](@ref), [`transfer_gw`](@ref),
[`enriched_binomial`](@ref).
"""
function algebra_trace_form(A::MPolyQuoRing)
    kk = coefficient_ring(base_ring(A))
    kk isa Field || error("algebra_trace_form requires an algebra over a field")
    dim(modulus(A)) == 0 ||
        error("algebra_trace_form requires a finite (zero-dimensional) algebra")
    B = reverse(monomial_basis(A))
    n = length(B)
    T = zero_matrix(kk, n, n)
    for i in 1:n, j in i:n
        v = algebra_trace(A, A(B[i]) * A(B[j]))
        T[i, j] = v
        T[j, i] = v
    end
    iszero(det(T)) &&
        error("the trace form is degenerate, so the algebra is not finite étale")
    GWClass(T)
end
