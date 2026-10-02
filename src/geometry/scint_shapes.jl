# scint_shapes.jl
#
# The cross-section shapes a scintillator tile can have. A `ScintEntry` holds
# one `ScintShape`; everything shape-specific dispatches on it.
#
# A shape is described in the tile's local frame and must be centred in its
# bounding box there (the box spans ±bounding_dims/2 about the local origin):
# `extent`, `face_center` and the OBB overlap checks rely on it.
#
# Adding a shape = one struct plus these methods:
#   here:                  `_make_shape(::Val{:name}; kw...)` (builds it from
#                          `add_scint!(b; shape=:name, kw...)`), `:name` in
#                          `_KNOWN_SHAPES`, `_shape_keywords(::Val{:name})`
#                          (its valid `add_scint!` keywords), `bounding_dims`,
#                          `_shape_keys` (manifest keys after `sensitive=`),
#                          `validate`, `_contains` (point-in-tile, used to pick a
#                          fibre segment's mother), and optionally `_warn_shape`
#   geometry_helpers.jl:   `_check_face_axis` (which local axes have flat faces)
#   display.jl:            `_show_shape` (REPL lines), `_shape_tag` (one-line tag)
#   geometry_check.jl:     `_in_hole`, only if the shape has a hole its bounding
#                          box hides (so tiles inside it are not flagged as
#                          overlapping); `_in_hole(::RingShape, …)` also special-
#                          cases a coaxial ring `b` by its own radius
# The C++ side must read the same manifest keys.
#
# All values are plain Float64 in Geant4 internal units (mm, radian).

"""
    ScintShape

Abstract supertype for a scintillator tile's shape: [`BoxShape`](@ref) or
[`RingShape`](@ref). Every shape is described in the tile's own (local) frame.
"""
abstract type ScintShape end

"""
    BoxShape(dims)

A rectangular tile of full size `dims = (x, y, z)`: plain numbers in mm, or
unitful lengths. This is the default shape of a [`ScintEntry`](@ref).
"""
struct BoxShape <: ScintShape
    dims::NTuple{3,Float64}                    # full extents (x,y,z), mm
    BoxShape(dims) = new(_to_mm3(dims))
end

"""
    RingShape(; rmin, rmax, thickness, flats=(), flat_width=nothing)

An annulus about the tile's local z axis, with inner and outer radii `rmin` and
`rmax` and full `thickness` along z. Lengths are unitful or plain numbers (mm).
`flats` places flats cut into the outer rim, each `flat_width` wide (required
when there are any). It is either a list of angles (radian, or unitful angles)
measured about local z from local +x, or an integer `N` for `N` flats evenly
spaced from 0 (angles `k·2π/N`, `k = 0, …, N-1`). Orient the ring with the
tile's `rot`.

In a design, build a ring tile with `add_scint!(b; name, shape=:ring, rmin=…, …)`.
"""
struct RingShape <: ScintShape
    rmin::Float64                              # inner radius, mm
    rmax::Float64                              # outer radius, mm
    thickness::Float64                         # full thickness along local z, mm
    flats::Tuple{Vararg{Float64}}              # flat angles (radian), may be empty
    flat_width::Float64                        # flat chord width, mm (NaN = no flats)
    function RingShape(rmin, rmax, thickness, flats, flat_width)
        r = new(_to_mm(rmin), _to_mm(rmax), _to_mm(thickness),
                _flat_angles(flats),
                flat_width === nothing ? NaN : _to_mm(flat_width))
        validate(r)
        return r
    end
end

RingShape(; rmin, rmax, thickness, flats=(), flat_width=nothing) =
    RingShape(rmin, rmax, thickness, flats, flat_width)

# Flat angles in radian: an integer N means N flats evenly spaced from 0.
function _flat_angles(n::Integer)
    n >= 0 || error("RingShape: flats=$n must be >= 0 (an integer flats is a count)")
    return Tuple(k * 2π / n for k in 0:(n - 1))
end
_flat_angles(x::Number) = error("RingShape: flats=$x is neither a count nor a list " *
    "of angles; give an integer count, or a list such as flats=($x,) for one flat")
_flat_angles(flats) = Tuple(Float64(_to_rad(a)) for a in flats)

# All fields are immutable values, so the default `==`, `isequal` and `hash`
# compare RingShapes (and the ScintEntrys holding them) structurally.

# Angle in radian: a bare number is taken as radian, a unitful angle converted.
_to_rad(v::Real) = Float64(v)
_to_rad(v)       = Float64(ustrip(u"rad", v))

"""
    bounding_dims(shape::ScintShape) -> NTuple{3,Float64}
    bounding_dims(s::ScintEntry)     -> NTuple{3,Float64}

The full (x, y, z) size, in mm, of the shape's bounding box in the tile's local
frame: `dims` for a box, `(2rmax, 2rmax, thickness)` for a ring. This is the
`dims=` written to the manifest.
"""
bounding_dims(b::BoxShape)  = b.dims
bounding_dims(r::RingShape) = (2 * r.rmax, 2 * r.rmax, r.thickness)

# The shape's manifest keys, written after `sensitive=` (mirrors
# ManifestFile::Write). A box writes none, so box tiles stay byte-identical.
_shape_keys(::IO, ::BoxShape) = nothing
function _shape_keys(io::IO, r::RingShape)
    print(io,
        " shape=ring",
        " rmin=", _numstr(r.rmin),
        " rmax=", _numstr(r.rmax),
        " thickness=", _numstr(r.thickness),
        " flats=", join((_numstr(a) for a in r.flats), ","))
    isnan(r.flat_width) || print(io, " flat_width=", _numstr(r.flat_width))
    return nothing
end

# True if point `q` (tile-local coordinates, mm) lies inside the tile, its
# surface included.
_contains(b::BoxShape, q) =
    abs(q[1]) <= b.dims[1] / 2 && abs(q[2]) <= b.dims[2] / 2 && abs(q[3]) <= b.dims[3] / 2
function _contains(r::RingShape, q)
    abs(q[3]) <= r.thickness / 2 || return false
    rho = hypot(q[1], q[2])
    r.rmin <= rho <= r.rmax || return false
    isempty(r.flats) && return true
    d = sqrt(r.rmax^2 - (r.flat_width / 2)^2)            # flat plane's distance from the axis
    return all(q[1] * cos(a) + q[2] * sin(a) <= d for a in r.flats)
end

"""
    validate(shape::ScintShape, what="...") -> nothing

Error if `shape` is not buildable. Run by the shape's constructor, and again
for every tile by `to_manifest` (a cheap safety net for entries built by hand).
`what` prefixes the error message.
"""
validate(::BoxShape, what::AbstractString="BoxShape") = nothing
function validate(r::RingShape, what::AbstractString="RingShape")
    bad(msg) = error("$what $msg")
    (isfinite(r.rmin) && isfinite(r.rmax) && isfinite(r.thickness)) ||
        bad("needs finite rmin, rmax and thickness")
    0 <= r.rmin < r.rmax || bad("needs 0 <= rmin < rmax (got rmin=$(r.rmin), rmax=$(r.rmax) mm)")
    r.thickness > 0 || bad("needs thickness > 0")
    if !isempty(r.flats)
        isnan(r.flat_width) && bad("has flats but no flat_width")
        0 < r.flat_width < 2 * r.rmax || bad("needs 0 < flat_width < 2rmax")
        sqrt(r.rmax^2 - (r.flat_width / 2)^2) > r.rmin ||
            bad("flat_width=$(r.flat_width) mm cuts through the inner radius")
    end
    return nothing
end

# Warn about a valid but probably unintended shape, naming tile `name`. Called
# once per `add_scint!`.
_warn_shape(::ScintShape, name) = nothing

# Each flat spans an arc of 2asin(w/2rmax) on the rim; closer flats cut into one
# another, so both come out narrower than flat_width. Geant4 still builds it.
function _warn_shape(r::RingShape, name)
    length(r.flats) > 1 || return nothing
    span = 2 * asin(r.flat_width / (2 * r.rmax))
    phis = sort!(collect(mod2pi.(r.flats)))
    for (i, a) in enumerate(phis)
        b = i == length(phis) ? phis[1] + 2π : phis[i + 1]
        b - a < span || continue
        @warn "ring scint '$name': flats at $(round(rad2deg(a); digits=2))° and " *
              "$(round(rad2deg(mod2pi(b)); digits=2))° are closer than their " *
              "$(round(rad2deg(span); digits=2))° width, so they cut into each " *
              "other and are narrower than flat_width=$(r.flat_width) mm"
    end
    return nothing
end

# ---------------------------------------------------------------------------
#  Building a shape from `add_scint!(b; shape=:name, kw...)`
# ---------------------------------------------------------------------------

# `_make_shape(:name; kw...)` builds the shape from its `add_scint!` keywords;
# `_shape_keywords(Val(:name))` lists the keywords it accepts.
_make_shape(sym::Symbol; kw...) = _make_shape(Val(sym); kw...)
_make_shape(::Val{:box}; dims) = BoxShape(dims)
_make_shape(::Val{:ring}; kw...) = RingShape(; kw...)
_make_shape(::Val{S}; kw...) where {S} = _unknown_shape(S)

_shape_keywords(::Val{:box})  = (:dims,)
_shape_keywords(::Val{:ring}) = (:rmin, :rmax, :thickness, :flats, :flat_width)
_shape_keywords(::Val{S}) where {S} = _unknown_shape(S)

# Every shape `add_scint!` knows by name. A new shape adds its name here plus a
# `_make_shape` and a `_shape_keywords` method above.
const _KNOWN_SHAPES = (:box, :ring)

_shape_list() = join((repr(s) for s in _KNOWN_SHAPES), ", ")

_unknown_shape(S) = error("unknown shape $(repr(S)) (known: $(_shape_list()))")
