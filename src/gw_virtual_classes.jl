# Virtual Grothendieck–Witt classes: formal differences of GWClasses.
#
# A GWClass is an honest (effective) form; the Grothendieck–Witt ring also
# contains formal differences of forms, which arise as values of the pre-λ
# operations of enriched_binomials.jl (already τ_α = ⟨2,α⟩ - ⟨1,2α⟩ has rank
# zero). A GWVirtualClass stores an ordered pair of GWClasses (plus, minus)
# over the same base field, representing plus - minus. There is no canonical
# reduced representative, so — as everywhere in this package — `==` is literal
# (both Gram matrices) and mathematical equality is is_isomorphic_form, which
# is justified by Witt cancellation: P₁ - N₁ = P₂ - N₂ in GW(k) if and only
# if P₁ ⊕ N₂ ≅ P₂ ⊕ N₁ as forms.
#
# The empty (0×0) Gram matrix is a valid GWClass and serves as the zero form,
# so every GWClass β embeds as β ⊖ 0.

"""
    GWVirtualClass(beta, gamma)
    GWVirtualClass(beta)

The virtual Grothendieck–Witt class ``β ⊖ γ``: the formal difference of two
[`GWClass`](@ref)es over the same base field, i.e. an arbitrary element of
the Grothendieck–Witt *ring* ``\\text{GW}(k)`` rather than of the monoid of honest
forms. With one argument the negative part is the empty (rank-zero) form.
`beta - gamma` and `-gamma` are aliases.

Virtual classes appear as values of the enriched pre-λ operations
([`gw_tau`](@ref), [`pajwani_pal_power`](@ref),
[`enriched_binomial`](@ref)): already the class ``τ_α`` has rank zero, so it
is not represented by any Gram matrix.

The positive and negative parts are recovered with
[`gw_positive_part`](@ref) and [`gw_negative_part`](@ref). Addition,
subtraction, and multiplication extend the Grothendieck–Witt ring operations
([`gw_direct_sum`](@ref), [`gw_tensor_product`](@ref)) part-wise; `+`, `-`,
and `*` are aliases, and honest `GWClass`es mix freely with virtual ones.

Equality `==` compares both Gram matrices literally. Mathematical equality
in ``\\text{GW}(k)`` is tested with [`is_isomorphic_form`](@ref), which compares
``β_1 ⊕ γ_2`` with ``β_2 ⊕ γ_1`` — equivalent by Witt cancellation.
[`form_rank`](@ref) and [`form_signature`](@ref) extend additively (and may
be negative).

# Examples
```julia-repl
julia> v = diagonal_form(QQ, 2) - diagonal_form(QQ, 6)
[2]
 ⊖
[6]

julia> form_rank(v)
0

julia> gw_positive_part(v)
[2]

julia> is_isomorphic_form(v + diagonal_form(QQ, 6), diagonal_form(QQ, 2))
true
```

See also [`gw_tau`](@ref), [`enriched_binomial`](@ref).
"""
struct GWVirtualClass{T}
    plus::GWClass{T}
    minus::GWClass{T}

    function GWVirtualClass(plus::GWClass{T}, minus::GWClass{T}) where {T}
        Mm = _virtual_align_second(gw_matrix(plus), gw_matrix(minus))
        new{T}(plus, Mm === gw_matrix(minus) ? minus : GWClass(Mm))
    end
end

# Two GWClasses with different matrix backends live over different fields.
GWVirtualClass(::GWClass, ::GWClass) = error(_FIELD_MISMATCH_ERR)

# Same-backend classes still need the same base field; _align_second reuses the
# gw_direct_sum rule (same-order finite fields are transferred into the first).
# Float backends of equal type are already over the same field (ℝ or ℂ).
_virtual_align_second(A::MatElem, B::MatElem) = _align_second(A, B)
_virtual_align_second(::Matrix{T}, B::Matrix{T}) where {T <: Union{Float64, ComplexF64}} = B

GWVirtualClass(beta::GWClass) =
    GWVirtualClass(beta, _empty_gw_class(_algebra_of(gw_matrix(beta))))

# the empty (0×0) form: the zero element of GW(k)
_empty_gw_class(kk::Ring) = GWClass(zero_matrix(kk, 0, 0))
_empty_gw_class(::Type{Float64}) = GWClass(zeros(Float64, 0, 0))
_empty_gw_class(::Type{ComplexF64}) = GWClass(zeros(ComplexF64, 0, 0))

# --- accessors --------------------------------------------------------------------

"""
    gw_positive_part(v::GWVirtualClass)

The positive part of a virtual class ``β ⊖ γ``: the [`GWClass`](@ref) ``β``.

# Examples
```julia-repl
julia> gw_positive_part(diagonal_form(QQ, 2) - diagonal_form(QQ, 6))
[2]
```

See also [`gw_negative_part`](@ref), [`GWVirtualClass`](@ref).
"""
gw_positive_part(v::GWVirtualClass) = v.plus

"""
    gw_negative_part(v::GWVirtualClass)

The negative part of a virtual class ``β ⊖ γ``: the [`GWClass`](@ref) ``γ``.

# Examples
```julia-repl
julia> gw_negative_part(diagonal_form(QQ, 2) - diagonal_form(QQ, 6))
[6]
```

See also [`gw_positive_part`](@ref), [`GWVirtualClass`](@ref).
"""
gw_negative_part(v::GWVirtualClass) = v.minus

gw_algebra(v::GWVirtualClass) = gw_algebra(v.plus)
gw_base_field(v::GWVirtualClass) = gw_base_field(v.plus)

# --- equality (literal, as everywhere in the package) ------------------------------

Base.:(==)(v::GWVirtualClass, w::GWVirtualClass) =
    v.plus == w.plus && v.minus == w.minus
Base.hash(v::GWVirtualClass, h::UInt) =
    hash(v.minus, hash(v.plus, hash(:GWVirtualClass, h)))

function Base.show(io::IO, v::GWVirtualClass)
    show(io, v.plus)
    print(io, " ⊖ ")
    show(io, v.minus)
end

function Base.show(io::IO, mime::MIME"text/plain", v::GWVirtualClass)
    show(io, mime, v.plus)
    print(io, "\n ⊖\n")
    show(io, mime, v.minus)
end

# --- ring operations ---------------------------------------------------------------

function gw_direct_sum(v::GWVirtualClass, w::GWVirtualClass)
    GWVirtualClass(gw_direct_sum(v.plus, w.plus), gw_direct_sum(v.minus, w.minus))
end

# (P₁ - N₁)(P₂ - N₂) = (P₁P₂ + N₁N₂) - (P₁N₂ + N₁P₂)
function gw_tensor_product(v::GWVirtualClass, w::GWVirtualClass)
    GWVirtualClass(
        gw_direct_sum(gw_tensor_product(v.plus, w.plus),
                      gw_tensor_product(v.minus, w.minus)),
        gw_direct_sum(gw_tensor_product(v.plus, w.minus),
                      gw_tensor_product(v.minus, w.plus)))
end

gw_direct_sum(v::GWVirtualClass, beta::GWClass) = gw_direct_sum(v, GWVirtualClass(beta))
gw_direct_sum(beta::GWClass, v::GWVirtualClass) = gw_direct_sum(GWVirtualClass(beta), v)
gw_tensor_product(v::GWVirtualClass, beta::GWClass) =
    gw_tensor_product(v, GWVirtualClass(beta))
gw_tensor_product(beta::GWClass, v::GWVirtualClass) =
    gw_tensor_product(GWVirtualClass(beta), v)

# Optional operator aliases; the named functions (and the constructor, for
# differences) are canonical.
Base.:+(v::GWVirtualClass, w::GWVirtualClass) = gw_direct_sum(v, w)
Base.:+(v::GWVirtualClass, beta::GWClass) = gw_direct_sum(v, beta)
Base.:+(beta::GWClass, v::GWVirtualClass) = gw_direct_sum(beta, v)
Base.:*(v::GWVirtualClass, w::GWVirtualClass) = gw_tensor_product(v, w)
Base.:*(v::GWVirtualClass, beta::GWClass) = gw_tensor_product(v, beta)
Base.:*(beta::GWClass, v::GWVirtualClass) = gw_tensor_product(beta, v)

Base.:-(v::GWVirtualClass) = GWVirtualClass(v.minus, v.plus)
Base.:-(beta::GWClass) = GWVirtualClass(_empty_gw_class(_algebra_of(gw_matrix(beta))), beta)
Base.:-(beta::GWClass, gamma::GWClass) = GWVirtualClass(beta, gamma)
Base.:-(v::GWVirtualClass, w::GWVirtualClass) = gw_direct_sum(v, -w)
Base.:-(v::GWVirtualClass, beta::GWClass) = gw_direct_sum(v, -beta)
Base.:-(beta::GWClass, v::GWVirtualClass) = gw_direct_sum(GWVirtualClass(beta), -v)

# --- invariants --------------------------------------------------------------------

form_rank(v::GWVirtualClass) = form_rank(v.plus) - form_rank(v.minus)
form_signature(v::GWVirtualClass) = form_signature(v.plus) - form_signature(v.minus)

# P₁ - N₁ = P₂ - N₂ in GW(k) iff P₁ ⊕ N₂ ≅ P₂ ⊕ N₁ (Witt cancellation)
function is_isomorphic_form(v::GWVirtualClass, w::GWVirtualClass;
                            linear_tolerance::Real = 1e-6)
    is_isomorphic_form(gw_direct_sum(v.plus, w.minus),
                       gw_direct_sum(w.plus, v.minus);
                       linear_tolerance = linear_tolerance)
end

is_isomorphic_form(v::GWVirtualClass, beta::GWClass; linear_tolerance::Real = 1e-6) =
    is_isomorphic_form(v, GWVirtualClass(beta); linear_tolerance = linear_tolerance)
is_isomorphic_form(beta::GWClass, v::GWVirtualClass; linear_tolerance::Real = 1e-6) =
    is_isomorphic_form(GWVirtualClass(beta), v; linear_tolerance = linear_tolerance)
