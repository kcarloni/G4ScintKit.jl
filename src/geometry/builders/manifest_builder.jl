# manifest_builder.jl
#
# `ManifestBuilder` — a mutable accumulator that makes writing a new
# `build_manifest(::DetectorSpec)` declarative. It removes the three jobs every
# spec otherwise re-derives by hand:
#
#   * material resolution   — `ResolvedMaterials`, done once at construction;
#   * placement ordering    — the order you call `add_*!` *is* the manifest
#                             placement order (geometry-critical: GODDESS
#                             wrapping cuts are construction-order dependent);
#   * cross-reference wiring — names are registered on add, and every
#                             mother / reference / fiber / scint reference is
#                             validated in `to_manifest`, so a typo fails loudly
#                             instead of silently producing wrong geometry.
#
# The layout trig — the actual design — still lives in `build_manifest`. B1/B2
# predate this layer and keep their hand-written form; the builder targets new
# designs.
#
# Assumes the manifest structs (manifest.jl), the material resolution +
# `ResolvedMaterials` (materials.jl), the routers (dubins.jl, fiber_routing.jl)
# and `check_geometry` (geometry_check.jl) are already in module scope.

# ---------------------------------------------------------------------------
#  The builder
# ---------------------------------------------------------------------------

"""
    ManifestBuilder(spec)
    ManifestBuilder(materials::ResolvedMaterials)

A mutable accumulator for a [`GeometryManifest`](@ref). Add placements with the
`add_*!` functions (called in geometry-construction order), then call
[`to_manifest`](@ref) to validate and emit the manifest.
"""
mutable struct ManifestBuilder
    placements::Vector{PlacementEntry}
    materials::ResolvedMaterials
    names::Set{String}
    next_loop_id::Int
    casing::CasingSpec       # default CasingSpec() = disabled; set via add_casing!
end

ManifestBuilder(m::ResolvedMaterials) =
    ManifestBuilder(PlacementEntry[], m, Set{String}(), 0, CasingSpec())
ManifestBuilder(spec) = ManifestBuilder(ResolvedMaterials(spec))

# --- internal helpers ------------------------------------------------------

const _IDENTITY_ROT = (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)

_ntup3(v)::NTuple{3,Float64} = (Float64(v[1]), Float64(v[2]), Float64(v[3]))
_ntup9(v)::NTuple{9,Float64} = ntuple(i -> Float64(v[i]), 9)

# Length-tuple form: each element may be a number (mm) or a unitful length;
# `_ntup3` stays for unitless 3-vectors (directions / bend axes).
_dims3(v) = (_to_mm(v[1]), _to_mm(v[2]), _to_mm(v[3]))

# Resolve a material argument: a `Symbol` keys into the builder's bundle, a
# string is taken as a literal `.properties` path.
function _matfile(b::ManifestBuilder, m::Symbol)
    f = m === :scint  ? b.materials.scint  :
        m === :wrap   ? b.materials.wrap   :
        m === :wls    ? b.materials.wls    :
        m === :cement ? b.materials.cement :
        error("ManifestBuilder: unknown material key :$m " *
              "(expected :scint, :wrap, :wls or :cement)")
    isempty(f) && error("ManifestBuilder: no :$m material is set — the spec " *
        "has no `$(m)_material` field")
    return f
end
_matfile(::ManifestBuilder, m::AbstractString) = String(m)

# Fibre-width override: `nothing` = use the material file (NaN in the
# manifest); otherwise a unitful length or a number in mm.
_diameter_mm(d::Nothing) = NaN
function _diameter_mm(d)
    v = _to_mm(d)
    (isfinite(v) && v > 0) ||
        error("ManifestBuilder: fibre diameter must be a positive length (got $d)")
    return v
end

# Register a placement name; reject empties and duplicates up front.
function _register!(b::ManifestBuilder, name::AbstractString)
    isempty(name) && error("ManifestBuilder: placement name must be non-empty")
    name in b.names &&
        error("ManifestBuilder: duplicate placement name '$name'")
    push!(b.names, String(name))
    return String(name)
end

# Lower a fibre's two endpoint `G4Coordinate`s to the entry's `reference`
# field. Both endpoints must share one frame; that frame becomes `reference`,
# or "" when it coincides with the placement `mother` (GODDESS treats an unset
# reference as the mother volume — see docs/placement_rules.md).
function _fiber_frame(start::G4Coordinate, stop::G4Coordinate,
                      mother::AbstractString, name)
    start.ref == stop.ref || error(
        "add_fiber_*!: fibre '$name' start is in frame '$(start.ref)' but " *
        "stop is in frame '$(stop.ref)' — both endpoints must share one frame")
    return start.ref == mother ? "" : start.ref
end

# Routed fibres carry their endpoints as G4DirectedPoints — same frame logic.
_fiber_frame(start::G4DirectedPoint, stop::G4DirectedPoint,
             mother::AbstractString, name) =
    _fiber_frame(start.point, stop.point, mother, name)

# Derive `fiber_is_base` from the frame the SiPM's `coupling_pos` is given in:
# the optical coupling is referenced to its base volume, which is either the
# fibre or the SiPM itself.
function _sipm_base(coupling_ref::AbstractString, fiber::AbstractString,
                    name::AbstractString)
    coupling_ref == fiber && return true
    coupling_ref == name  && return false
    error("add_sipm!: SiPM '$name' coupling_pos is in frame '$coupling_ref', " *
          "but the optical coupling must be referenced to either the fibre " *
          "('$fiber') or the SiPM itself ('$name')")
end

_SCINT_BASE_MSG(name, scint) =
    "ManifestBuilder: SiPM '$name' reads scintillator '$scint' directly with " *
    "the scintillator as the coupling base (fiber_is_base=true), which " *
    "crashes GODDESS — give coupling_pos in the SiPM's own frame " *
    "(G4Coordinate(..., \"$name\")) instead"

"""
    new_loop_id!(b::ManifestBuilder) -> Int

Allocate a fresh `loop_id`. Fibre segments sharing a `loop_id` are treated by
[`check_geometry`](@ref) as one physical fibre and never flagged against each
other — use one id per multi-segment fibre. [`add_fiber_routed!`](@ref) calls this
automatically.
"""
function new_loop_id!(b::ManifestBuilder)
    id = b.next_loop_id
    b.next_loop_id += 1
    return id
end

# ---------------------------------------------------------------------------
#  add_*! — append placements in construction order
# ---------------------------------------------------------------------------

# add_scint!'s own keywords; everything else belongs to the shape.
const _SCINT_PLACEMENT_KEYWORDS = (:name, :shape, :pos, :rot, :material, :sensitive, :g4name)

# One error naming every unknown keyword, with the valid ones for `shape`.
function _check_scint_keywords(name, shape::Symbol, kws)
    valid = _shape_keywords(Val(shape))              # errors for an unknown shape
    bad = [k for k in kws if !(k in valid)]
    isempty(bad) && return nothing
    error("add_scint!: tile '$name' got unknown keyword(s) " *
          join(("`$k`" for k in bad), ", ") * ". Valid keywords: " *
          join(_SCINT_PLACEMENT_KEYWORDS, ", ") * "; for shape=$(repr(shape)): " *
          join(valid, ", "))
end

"""
    add_scint!(b; name, shape=:box, pos=G4Coordinate((0,0,0),"world"), rot=I,
               material=:scint, sensitive=true, g4name="", shape_kw...) -> ScintEntry

Append a scintillator tile. `shape` names its shape, and the remaining keywords
give that shape's size:

| `shape` | keywords | see |
|---|---|---|
| `:box` (default) | `dims`, the full (x,y,z) size | [`BoxShape`](@ref) |
| `:ring` | `rmin`, `rmax`, `thickness`, `flats=()`, `flat_width` | [`RingShape`](@ref) |

    add_scint!(b; name="bar", dims=(50u"mm", 10u"mm", 1.875u"m"))
    add_scint!(b; name="ring", shape=:ring, rmin=10u"cm", rmax=20u"cm",
               thickness=1u"cm", flats=4, flat_width=8u"mm")

`pos` is a [`G4Coordinate`](@ref); its reference frame is the tile's mother
volume (`"world"` or an earlier scintillator). `rot` orients the tile in that
frame (a ring lies about its local z axis). `material` is a key into the
builder's resolved materials (`:scint`/`:wrap`/`:wls`/`:cement`) or a literal
`.properties` path. The manifest's `dims` is the shape's
[`bounding_dims`](@ref).
"""
function add_scint!(b::ManifestBuilder; name, shape=:box,
                    pos::G4Coordinate=G4Coordinate((0.0, 0.0, 0.0), "world"),
                    rot=_IDENTITY_ROT, material=:scint,
                    sensitive::Bool=true, g4name::AbstractString="", shape_kw...)
    shape isa Symbol || error("add_scint!: tile '$name' got shape=$(repr(shape)); " *
        "`shape` is the shape's name ($(_shape_list())) — pass shape=:ring with " *
        "its keywords (rmin=..., rmax=..., thickness=...) instead of a built shape")
    _check_scint_keywords(name, shape, keys(shape_kw))
    shape = try
        _make_shape(shape; shape_kw...)
    catch e
        e isa UndefKeywordError &&
            error("add_scint!: tile '$name' (shape=$(repr(shape))) needs `$(e.var)`")
        e isa ErrorException || rethrow()
        error("add_scint!: tile '$name': " * e.msg)        # name the failing tile
    end
    entry = ScintEntry(;
        name = String(name), g4name = String(g4name),
        shape = shape, pos = pos.pos, rot = _ntup9(rot),
        mother = pos.ref, material_file = _matfile(b, material),
        sensitive = sensitive)
    _warn_shape(shape, entry.name)
    _register!(b, name)
    push!(b.placements, entry)
    return entry
end

"""
    add_fiber_straight!(b; name, start::G4Coordinate, stop::G4Coordinate,
                        mother="world", glued=false, glue_profile="round",
                        end_reflectivity=NaN, loop_id=-1, material=:wls,
                        glue_material=:cement, glue_thickness=NaN,
                        diameter=nothing) -> FiberEntry

Append a straight fibre segment. `start`/`stop` are [`G4Coordinate`](@ref)s and
must share one reference frame; that frame becomes the entry's `reference`
(GODDESS frame for the endpoints). `mother` is the volume the fibre is placed
into and clipped against.

`diameter` (a unitful length or a number in mm; `nothing` = the material
file's) overrides the fibre's full transverse width — the diameter of a round
fibre, the edge length of a quadratic one — so one property file per fibre type
serves every size. It is written to the manifest as `diameter=`. The same
keyword exists on every fibre builder; use
`fiber_cross_section(file; diameter)` to get the effective width.
"""
function add_fiber_straight!(b::ManifestBuilder; name, start::G4Coordinate,
                             stop::G4Coordinate, mother="world",
                             glued::Bool=false, glue_profile="round",
                             start_reflectivity::Real=NaN,
                             end_reflectivity::Real=NaN, loop_id::Integer=-1,
                             material=:wls, glue_material=:cement,
                             glue_thickness::Real=NaN, diameter=nothing)
    _register!(b, name)
    mother = _volname(mother)                        # accept a name or an entry
    entry = FiberEntry(
        name = String(name), kind = "straight", mother = mother,
        start = start.pos, stop = stop.pos,
        material_file = _matfile(b, material),
        diameter = _diameter_mm(diameter),
        reference = _fiber_frame(start, stop, mother, name),
        glued = glued,
        glue_file    = glued ? _matfile(b, glue_material) : "",
        glue_profile = glued ? String(glue_profile) : "",
        glue_thickness = glued ? Float64(glue_thickness) : NaN,
        start_reflectivity = Float64(start_reflectivity),
        end_reflectivity = Float64(end_reflectivity),
        loop_id = Int(loop_id))
    push!(b.placements, entry)
    return entry
end

"""
    add_fiber_bent!(b; name, start::G4Coordinate, stop::G4Coordinate,
                    bend_angle, bend_axis, mother="world", glued=false,
                    glue_profile="round", end_reflectivity=NaN, loop_id=-1,
                    material=:wls, glue_material=:cement, glue_thickness=NaN,
                    diameter=nothing) -> FiberEntry

Append a bent (circular-arc) fibre segment. `start`/`stop` are
[`G4Coordinate`](@ref)s sharing one reference frame (see
[`add_fiber_straight!`](@ref)). `bend_angle` is in radian, `bend_axis` a
3-vector.
"""
function add_fiber_bent!(b::ManifestBuilder; name, start::G4Coordinate,
                         stop::G4Coordinate, bend_angle, bend_axis,
                         mother="world", glued::Bool=false,
                         glue_profile="round",
                         start_reflectivity::Real=NaN,
                         end_reflectivity::Real=NaN,
                         loop_id::Integer=-1, material=:wls,
                         glue_material=:cement,
                         glue_thickness::Real=NaN, diameter=nothing)
    _register!(b, name)
    mother = _volname(mother)                        # accept a name or an entry
    entry = FiberEntry(
        name = String(name), kind = "bent", mother = mother,
        start = start.pos, stop = stop.pos,
        bend_angle = Float64(bend_angle), bend_axis = _ntup3(bend_axis),
        material_file = _matfile(b, material),
        diameter = _diameter_mm(diameter),
        reference = _fiber_frame(start, stop, mother, name),
        glued = glued,
        glue_file    = glued ? _matfile(b, glue_material) : "",
        glue_profile = glued ? String(glue_profile) : "",
        glue_thickness = glued ? Float64(glue_thickness) : NaN,
        start_reflectivity = Float64(start_reflectivity),
        end_reflectivity = Float64(end_reflectivity),
        loop_id = Int(loop_id))
    push!(b.placements, entry)
    return entry
end

"""
    add_fiber_routed!(b; name, start::G4DirectedPoint, stop::G4DirectedPoint,
               min_radius, plane_normal=nothing, mother="world", glued=false,
               glue_profile="", material=:wls, glue_material=:cement,
               glue_thickness=NaN, diameter=nothing,
               loop_id=new_loop_id!(b)) -> Vector{FiberEntry}

Route a smooth bounded-curvature fibre between two endpoints (see
[`route_fiber`](@ref)) and append every segment in order. Both endpoints must
share a reference frame ([`G4DirectedPoint`](@ref) carries it); that frame
becomes the entries' `reference`. The whole run shares one `loop_id`
(auto-allocated by default). Returns the appended segment entries.
"""
function add_fiber_routed!(b::ManifestBuilder; name, start::G4DirectedPoint,
                    stop::G4DirectedPoint, min_radius,
                    plane_normal=nothing, mother="world",
                    glued::Bool=false, glue_profile="",
                    start_reflectivity::Real=NaN,
                    end_reflectivity::Real=NaN,
                    material=:wls, glue_material=:cement,
                    glue_thickness::Real=NaN, diameter=nothing,
                    loop_id::Integer=new_loop_id!(b))
    mother = _volname(mother)                        # accept a name or an entry
    reference = _fiber_frame(start, stop, mother, name)
    segs = route_fiber(start, stop; min_radius = min_radius,
                       plane_normal = plane_normal)
    entries = fiber_entries(segs; name = String(name),
        material_file = _matfile(b, material), mother = mother,
        diameter = _diameter_mm(diameter),
        reference = reference, glued = glued,
        glue_file = glued ? _matfile(b, glue_material) : "",
        glue_profile = glued ? String(glue_profile) : "",
        glue_thickness = glued ? Float64(glue_thickness) : NaN,
        start_reflectivity = start_reflectivity,
        end_reflectivity = end_reflectivity,
        loop_id = Int(loop_id))
    for e in entries
        _register!(b, e.name)
        push!(b.placements, e)
    end
    return entries
end

"""
    add_fiber_path!(b; name, waypoints, min_radius, plane_normal=nothing,
               material=:wls, glued=false, glue_profile="round",
               glue_material=:cement, glue_thickness=NaN, diameter=nothing,
               loop_id=new_loop_id!(b), continuity_tol=1e-3) -> Vector{FiberEntry}

Thread one continuous fibre through `waypoints` and append it as a `loop_id`-
tagged run of `FiberEntry`s. Each waypoint is a [`G4Coordinate`](@ref) (a free
point) or a [`G4DirectedPoint`](@ref) (a point with a pinned tangent), in any
reference frame. The route (see [`route_path`](@ref)) is: a gap between two
pinned waypoints is a Dubins curve; a run of free gaps is straight segments
with a `min_radius` fillet at each corner. Each segment is assigned its mother
volume by midpoint containment — straights that cross a scintillator wall are
left whole and placed in that scintillator, matching B1/B2's pattern of an
inner fibre extending past the wall (GODDESS's G4Fibre handles the boolean
carve, and the lossy fibre endcaps land outside the scint instead of at the
wall where the wrapping would otherwise trap light). Assumes a single straight
passes through at most one scintillator.

Each piece's endpoints are emitted in its **mother's** local frame (with
`reference=""`, so GODDESS treats the mother as the reference). This keeps
endpoints frame-correct for non-origin scintillators and avoids GODDESS's
"reference is neither mother nor a child of mother" warning. Returns the
appended segment entries. Errors on a tangent kink at a pinned waypoint.

`glued` embeds the fibre in an [`add_fiber_straight!`](@ref)-style cement (or
air) layer, but **only for the pieces that land inside a scintillator** — a
routed path is mostly free-space routing, where an embedment would be
physically meaningless and would collide with the neighbouring runs it is
bundled against. Use [`add_fiber_straight!`](@ref) / [`add_fiber_bent!`](@ref)
if you need per-segment control. `glue_thickness` (a length in mm) is how far
the embedment extends beyond the fibre surface; it overrides the glue material
file's `d_layer`. Note that a *fixed groove* means a different thickness for
every fibre diameter, which is why this is a geometry knob and not a material
property: for a groove of diameter `D`, pass `(D - fibre_diameter) / 2`.
`diameter` overrides the fibre width for every piece (see
[`add_fiber_straight!`](@ref)); size the groove from the effective width.
"""
function add_fiber_path!(b::ManifestBuilder; name, waypoints, min_radius,
                         plane_normal=nothing, material=:wls,
                         glued::Bool=false, glue_profile="round",
                         glue_material=:cement,
                         glue_thickness::Real=NaN,
                         diameter=nothing,
                         start_reflectivity::Real=NaN,
                         end_reflectivity::Real=NaN,
                         loop_id::Integer=new_loop_id!(b),
                         continuity_tol::Real=1e-3)
    resolved = _resolve_path_waypoints(b.placements, waypoints)
    segs = route_path(resolved; min_radius = min_radius,
                      plane_normal = plane_normal, continuity_tol = continuity_tol)
    pieces = _split_path_mothers(segs, _scint_obbs(b.placements))
    isempty(pieces) && error("add_fiber_path!: routed path has no segments")

    mat   = _matfile(b, material)
    diam  = _diameter_mm(diameter)
    gfile = glued ? _matfile(b, glue_material) : ""
    gprof = glued ? String(glue_profile) : ""
    gthick = glued ? Float64(glue_thickness) : NaN
    npieces = length(pieces)
    # World-frame endpoints from the router are lowered into each piece's
    # mother frame so the FiberEntry's `reference` can stay empty (i.e. the
    # mother *is* the reference). Necessary for non-origin scintillator
    # mothers, and silences GODDESS's "reference is neither mother nor a
    # child of mother" warning even for at-origin ones.
    fc = _FrameCache(GeometryManifest(placements = b.placements))
    entries = FiberEntry[]
    for (k, (seg, mother)) in enumerate(pieces)
        ename = "$(String(name))_$(k)"
        _register!(b, ename)
        # Glue only the pieces actually inside a scintillator: an embedment
        # around free-space routing is physically meaningless (the world is
        # vacuum) and would overlap the neighbouring runs this path is
        # bundled with at the readout end.
        pglued = glued && mother != "world"
        if mother == "world"
            sstart, sstop, sbaxis = Tuple(seg.start), Tuple(seg.stop), Tuple(seg.bend_axis)
        else
            inv_tf = inv(_world_transform(fc, mother))
            sstart = Tuple(inv_tf(seg.start))
            sstop  = Tuple(inv_tf(seg.stop))
            sbaxis = Tuple(inv_tf.rotation * seg.bend_axis)   # direction: rotate only
        end
        # Reflectivities apply only at the routed fibre's physical endpoints:
        # the first segment's `start` and the last segment's `stop`. Interior
        # joins are roughened scatter junctions, not physical fibre ends.
        entry = FiberEntry(
            name = ename,
            kind = _kindstr(seg.kind),
            mother = mother,
            start = sstart, stop = sstop,
            bend_angle = seg.bend_angle, bend_axis = sbaxis,
            material_file = mat, diameter = diam,
            reference = "",                             # mother is the reference
            glued = pglued, glue_file = pglued ? gfile : "",
            glue_profile = pglued ? gprof : "",
            glue_thickness = pglued ? gthick : NaN,
            start_reflectivity = k == 1       ? Float64(start_reflectivity) : NaN,
            end_reflectivity   = k == npieces ? Float64(end_reflectivity)   : NaN,
            loop_id = Int(loop_id))
        push!(b.placements, entry)
        push!(entries, entry)
    end
    return entries
end

"""
    add_wrapping!(b; scint, g4name="", material=:wrap) -> WrapEntry

Append a reflective wrapping around an already-added scintillator tile. The
`cut` list is left empty so `PlaceManifest` auto-derives the wrapping cuts.
"""
function add_wrapping!(b::ManifestBuilder; scint, g4name::AbstractString="",
                   material=:wrap)
    entry = WrapEntry(
        scint = _volname(scint), g4name = String(g4name),
        material_file = _matfile(b, material))
    push!(b.placements, entry)
    return entry
end

"""
    add_sipm!(b; name, fiber, face_dir, rel_pos::G4Coordinate,
              coupling_normal, coupling_pos::G4Coordinate, coupling_width,
              model="", edge_length=nothing, overvoltage=nothing) -> SipmEntry

Append a SiPM photon detector and its optical coupling to `fiber`, the volume
it reads out: an earlier fibre segment or, for direct readout, an earlier
scintillator. `rel_pos` is a [`G4Coordinate`](@ref) whose frame is the SiPM's
reference volume (`"world"` or an earlier scintillator). `coupling_pos` is a
`G4Coordinate` whose frame is the optical coupling's base volume — either
`fiber` or the SiPM itself (`name`); that choice sets `fiber_is_base`.
`face_dir` and `coupling_normal` are direction vectors in those respective
frames.

When `fiber` is a scintillator, `coupling_pos` must be in the SiPM's own frame
(`fiber_is_base = false`): GODDESS crashes with the scintillator as the base.
Add such a SiPM *before* that scintillator's wrapping so the wrapping is cut
around it.

`model` is a g4sipm SiPM model alias from [`SIPM_MODELS`](@ref) (empty for
the GODDESS default photodetector). When `model` is set, `edge_length`
defaults to that model's die size; pass `edge_length=` explicitly to
override. `overvoltage` (a voltage, or a number in volts) sets the operating
overvoltage; `nothing` keeps the model's default bias. It needs a `.properties`
model: the built-in g4sipm models return the same noise and PDE at any bias.
"""
function add_sipm!(b::ManifestBuilder; name, fiber, face_dir,
                   rel_pos::G4Coordinate, coupling_normal,
                   coupling_pos::G4Coordinate, coupling_width,
                   model::AbstractString = "",
                   edge_length = nothing,
                   overvoltage = nothing)
    fiber = _volname(fiber)                          # accept a name or an entry
    fiber_is_base = _sipm_base(coupling_pos.ref, fiber, String(name))
    fiber_is_base && any(p -> p isa ScintEntry && p.name == fiber, b.placements) &&
        error(_SCINT_BASE_MSG(name, fiber))
    _register!(b, name)
    # Validate the model up front so a typo'd alias errors at build time
    # rather than reaching the C++ side.
    isempty(model) || sipm_model_info(model)
    if edge_length === nothing
        isempty(model) && error("add_sipm!: SiPM '$name' has no `edge_length` " *
            "and no `model` to derive it from — pass one or the other")
        edge_length = sipm_edge_length(model)
    elseif !isempty(model)
        # Both given: tolerate when they agree (so callers can pass an
        # unconditional `edge_length` hint alongside `model`); error on
        # mismatch to catch a die-size typo before it reaches the C++ side.
        # Compare in mm to accept either unitful or bare-Float64 edge_length.
        given_mm   = _to_mm(edge_length)
        derived_mm = _to_mm(sipm_edge_length(model))
        isapprox(given_mm, derived_mm; rtol=1e-9) ||
            error("add_sipm!: SiPM '$name' was given edge_length=" *
                  "$(given_mm) mm but model '$model' has die edge " *
                  "$(derived_mm) mm — pass only one, or make them agree")
    end
    entry = SipmEntry(
        name = String(name), ref_volume = rel_pos.ref,
        face_dir = _ntup3(face_dir), rel_pos = rel_pos.pos,
        edge_length = _to_mm(edge_length), fiber = fiber,
        coupling_normal = _ntup3(coupling_normal),
        coupling_pos = coupling_pos.pos,
        coupling_width = _to_mm(coupling_width),
        fiber_is_base = fiber_is_base,
        model = String(model),
        overvoltage = _sipm_overvoltage_V(name, model, overvoltage))
    push!(b.placements, entry)
    return entry
end

# Validate a SiPM overvoltage and return it as Float64 volts (NaN = unset).
# `caller` prefixes the error messages.
function _sipm_overvoltage_V(name, model, overvoltage; caller = "add_sipm!")
    overvoltage === nothing && return NaN
    isempty(model) && error("$caller: SiPM '$name' sets an overvoltage but no " *
        "g4sipm `model`; the GODDESS photodetector has no bias")
    sipm_model_info(model).factory === :config_file ||
        error("$caller: SiPM '$name' sets an overvoltage, but the built-in model " *
              "'$model' does not depend on it; use a .properties model")
    v = overvoltage isa Quantity ? ustrip(u"V", overvoltage) : Float64(overvoltage)
    (isfinite(v) && v > 0) ||
        error("$caller: SiPM '$name' overvoltage must be a positive voltage (got $overvoltage)")
    return v
end

# ---------------------------------------------------------------------------
#  Module extent -> casing
# ---------------------------------------------------------------------------

# Axis-aligned bounding box (mm) of every world-frame scintillator tile and
# fibre endpoint. Scintillator corners are rotated by the tile's `rot`.
# Mother-relative placements are skipped — their coordinates are not in the
# world frame, so they cannot be bounded without resolving the mother chain.
function _module_extent(placements)
    lo = MVector(Inf, Inf, Inf)
    hi = MVector(-Inf, -Inf, -Inf)
    grow!(p) = @inbounds for k in 1:3
        lo[k] = min(lo[k], p[k])
        hi[k] = max(hi[k], p[k])
    end
    for e in placements
        if e isa ScintEntry && e.mother == "world"
            R = _rotmatrix(e.rot)                  # row-major NTuple{9} -> matrix
            c = SVector{3,Float64}(e.pos...)
            h = SVector{3,Float64}(bounding_dims(e)) ./ 2
            for sx in (-1.0, 1.0), sy in (-1.0, 1.0), sz in (-1.0, 1.0)
                grow!(c + R * SVector(sx * h[1], sy * h[2], sz * h[3]))
            end
        elseif e isa FiberEntry && e.mother == "world"
            grow!(SVector{3,Float64}(e.start...))
            grow!(SVector{3,Float64}(e.stop...))
        end
    end
    isfinite(lo[1]) ||
        error("ManifestBuilder: no scintillators or fibres to bound")
    return SVector{3,Float64}(lo), SVector{3,Float64}(hi)
end

"""
    casing_from_extent(b; aluminum_thickness=0, lead_thickness=0, num_bars=0,
                       bar_width=0, scinti_z=0, margin=0) -> CasingSpec

Build a [`CasingSpec`](@ref) whose module bounding box is the axis-aligned
extent of every scintillator and fibre added so far (plus `margin`).
`module_half_x`/`module_half_z` assume the module is centred on the origin in x
and z (as B1/B2 are); `module_min_y`/`module_max_y` are the true y bounds. The
remaining fields are semantic and passed straight through.
"""
function casing_from_extent(b::ManifestBuilder; aluminum_thickness::Real=0.0,
                            lead_thickness::Real=0.0, num_bars::Integer=0,
                            bar_width::Real=0.0, scinti_z::Real=0.0,
                            margin::Real=0.0)
    lo, hi = _module_extent(b.placements)
    return CasingSpec(
        module_half_x = max(abs(lo[1]), abs(hi[1])) + margin,
        module_min_y  = lo[2] - margin,
        module_max_y  = hi[2] + margin,
        module_half_z = max(abs(lo[3]), abs(hi[3])) + margin,
        aluminum_thickness = Float64(aluminum_thickness),
        lead_thickness     = Float64(lead_thickness),
        num_bars  = Int(num_bars),
        bar_width = Float64(bar_width),
        scinti_z  = Float64(scinti_z))
end

"""
    add_casing!(b; aluminum_thickness=0u"mm", lead_thickness=0u"mm",
                lead_overhang_x=0u"mm", lead_overhang_z=0u"mm",
                margin=0u"mm") -> CasingSpec

Compute the [`CasingSpec`](@ref) for the detector module already placed in `b`
and store it on the builder. The module bounding box is auto-derived from the
axis-aligned extent of every world-frame scintillator and fibre placement
(plus `margin` on every side).

Set `aluminum_thickness > 0` to enable the aluminum box (it sits one fixed mm
of air gap outside the module bbox, with this thickness as its wall).

Set `lead_thickness > 0` to enable the lead roof sheet sitting on top of the
aluminum box. By default the sheet matches the module footprint in x and z;
`lead_overhang_x` / `lead_overhang_z` add the same amount of extra coverage
on each side of the respective axis (B1/B2 use a non-zero overhang so the
lead extends beyond the bars).

The casing is picked up automatically by `to_manifest(b)` (which now defaults
its `casing` kwarg to `b.casing`). Pass an explicit `casing = …` to
`to_manifest` to override.
"""
function add_casing!(b::ManifestBuilder; aluminum_thickness=0.0u"mm",
                     lead_thickness=0.0u"mm",
                     lead_overhang_x=0.0u"mm", lead_overhang_z=0.0u"mm",
                     margin=0.0u"mm")
    aluminum_thickness = _to_mm(aluminum_thickness)
    lead_thickness     = _to_mm(lead_thickness)
    lead_overhang_x    = _to_mm(lead_overhang_x)
    lead_overhang_z    = _to_mm(lead_overhang_z)
    margin             = _to_mm(margin)

    lo, hi = _module_extent(b.placements)
    module_half_x = max(abs(lo[1]), abs(hi[1])) + margin
    module_half_z = max(abs(lo[3]), abs(hi[3])) + margin

    # Encode the lead sheet's half-extents into the C++ format. Only meaningful
    # when lead_thickness > 0 — the C++ code skips the sheet otherwise, so the
    # values are inert when lead is disabled.
    lead_half_x = module_half_x + lead_overhang_x
    lead_half_z = module_half_z + lead_overhang_z
    num_bars  = 1
    bar_width = lead_half_x                   # sheet_half_x = num_bars * bar_width = lead_half_x
    scinti_z  = 2 * lead_half_z               # sheet_half_z = scinti_z / 2 = lead_half_z

    b.casing = CasingSpec(
        module_half_x      = module_half_x,
        module_min_y       = lo[2] - margin,
        module_max_y       = hi[2] + margin,
        module_half_z      = module_half_z,
        aluminum_thickness = aluminum_thickness,
        lead_thickness     = lead_thickness,
        num_bars  = num_bars,
        bar_width = bar_width,
        scinti_z  = scinti_z)
    return b.casing
end

# ---------------------------------------------------------------------------
#  Reference validation + finalisation
# ---------------------------------------------------------------------------

# Check that `value` names a volume placed *before* the referencing entry:
# `seen` = names of that kind placed so far, `known` = all names of that kind.
# Distinguishes an unknown name (a typo) from one merely placed later.
function _check_ref(kind, owner, field, value, seen, known)
    value in seen && return nothing
    value in known && error(
        "ManifestBuilder: $kind '$owner' references $field='$value', which is " *
        "placed after it — a referenced volume must be added before the entry " *
        "that references it")
    error("ManifestBuilder: $kind '$owner' references $field='$value', " *
          "which is not a placed volume")
end

# Validate every mother / reference / fiber / scint reference: each must name a
# volume placed *earlier* in the list. Catches both typos and out-of-order adds
# — the manifest order is the C++ construction order, so a forward reference
# would fail in `PlaceManifest`. A SiPM's `fiber` may be a fibre or (direct
# readout) a scintillator; the latter must use the SiPM as the coupling base,
# must come before that scintillator's wrapping, and needs a world-placed
# scintillator if it is wrapped (GODDESS only cuts volumes sharing the
# wrapping's mother).
function _validate_references(placements)
    all_scints = Set{String}(p.name for p in placements if p isa ScintEntry)
    all_fibers = Set{String}(p.name for p in placements if p isa FiberEntry)
    all_readout = union(all_scints, all_fibers)
    scints  = Set{String}()                         # scints placed so far
    readout = Set{String}()                         # fibres + scints placed so far
    wrapped = Set{String}()                         # scints wrapped so far
    mother_of = Dict{String,String}()
    direct  = Dict{String,Vector{String}}()         # scint => SiPMs reading it so far
    for p in placements
        if p isa ScintEntry
            validate(p.shape, "ManifestBuilder: scint '$(p.name)'")
            p.mother == "world" || _check_ref(
                "scint", p.name, "mother", p.mother, scints, all_scints)
            push!(scints, p.name); push!(readout, p.name)
            mother_of[p.name] = p.mother
        elseif p isa FiberEntry
            p.mother == "world" || _check_ref(
                "fiber", p.name, "mother", p.mother, scints, all_scints)
            isempty(p.reference) || p.reference == "world" || _check_ref(
                "fiber", p.name, "reference", p.reference, scints, all_scints)
            push!(readout, p.name)
        elseif p isa WrapEntry
            _check_ref("wrap", p.scint, "scint", p.scint, scints, all_scints)
            for sp in get(direct, p.scint, String[])
                mother_of[p.scint] == "world" || error(
                    "ManifestBuilder: SiPM '$sp' reads scintillator " *
                    "'$(p.scint)' directly, but that scintillator is placed in " *
                    "'$(mother_of[p.scint])'; a wrapped scintillator read out " *
                    "directly must have mother \"world\"")
            end
            push!(wrapped, p.scint)
        elseif p isa SipmEntry
            p.ref_volume == "world" || _check_ref(
                "sipm", p.name, "ref_volume", p.ref_volume, scints, all_scints)
            _check_ref("sipm", p.name, "fiber", p.fiber, readout, all_readout)
            if p.fiber in scints
                p.fiber_is_base && error(_SCINT_BASE_MSG(p.name, p.fiber))
                p.fiber in wrapped && error(
                    "ManifestBuilder: SiPM '$(p.name)' reads scintillator " *
                    "'$(p.fiber)' directly but is placed after its wrapping, " *
                    "so the wrapping would not be cut around it — add the " *
                    "SiPM before add_wrapping!")
                push!(get!(direct, p.fiber, String[]), p.name)
            end
        end
    end
    return nothing
end

# Default fibre-fibre clearance: the widest fibre actually placed — its
# `diameter` override when set, else its material file's width — falling back
# to the WLS material's width (1 mm without one) when no fibre's width can be
# determined (e.g. no fibres yet, or material paths relative to GODDESS).
function _default_clearance(b::ManifestBuilder)
    widths = Float64[]
    filewidth = Dict{String,Float64}()               # read each material file once
    for p in b.placements
        p isa FiberEntry || continue
        if !isnan(p.diameter)
            push!(widths, p.diameter)
        elseif isfile(p.material_file)
            push!(widths, get!(filewidth, p.material_file) do
                _to_mm(fiber_cross_section(p.material_file).width)
            end)
        end
    end
    isempty(widths) || return maximum(widths) * u"mm"
    return isempty(b.materials.wls) ? 1.0u"mm" :
           fiber_cross_section(b.materials.wls).width
end

"""
    to_manifest(b::ManifestBuilder; setup_label="", casing=b.casing,
                check=:error, clearance=<fibre diameter>) -> GeometryManifest

Finalise the builder into a [`GeometryManifest`](@ref). Cross-references are
validated first — every `mother`/`reference`/`fiber`/`scint` must name a volume
placed earlier in the list — then [`check_geometry`](@ref) runs with
`on_clash=check` — `:error` (default) throws on a geometry clash, `:warn` logs
and continues, `:silent` skips the report.

`casing` defaults to the builder's stored casing (set via [`add_casing!`](@ref);
disabled when not called). Pass an explicit `CasingSpec` to override.
`clearance` is the fibre-fibre minimum-separation threshold for *bare* fibres;
it defaults to the widest fibre actually placed — its `diameter` override when
set, else the width read from its material file — falling back to the builder's
WLS material (rather than a hard-coded 1 mm; 1 mm when the design has no WLS
material), so a design with a thicker fibre is checked
against its true size. [`check_geometry`](@ref) adds each glued segment's
embedment on top of it per pair, so a fibre sitting in a groove is required to
keep its groove clear without imposing that margin on its bare neighbours.
"""
function to_manifest(b::ManifestBuilder; setup_label::AbstractString="",
                     casing::CasingSpec=b.casing, check::Symbol=:error,
                     clearance=_default_clearance(b))
    _validate_references(b.placements)
    m = GeometryManifest(setup_label = String(setup_label),
                         placements = b.placements, casing = casing)
    check_geometry(m; on_clash = check, clearance = clearance)
    return m
end
