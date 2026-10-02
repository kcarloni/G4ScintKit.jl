"""
    RingSpec(; kwargs...)

A ring tile read out directly, with no fibre: an EJ-200 annulus lying in the
world x–z plane (axis along world y), wrapped in Tyvek, with `n_sipm` (1 or 4)
SiPMs each sitting on a flat sanded into the outer rim. SiPM `k` is on the flat
at local angle `k·π/2` about the ring axis, so with 4 SiPMs they are 90° apart
and with 1 there is a single flat.

Bundled with G4ScintKit as the example of a [`RingShape`](@ref) tile and of
a SiPM reading a scintillator directly. Lengths are unitful.
"""
Base.@kwdef struct RingSpec <: DetectorSpec

    # ring tile
    rmin::LengthQ      = 10.0u"cm"
    rmax::LengthQ      = 20.0u"cm"
    thickness::LengthQ = 1.0u"cm"      # full thickness, along the ring axis

    # readout: one SiPM per flat
    n_sipm::Int             = 4        # 1 or 4
    flat_width::LengthQ     = 8.0u"mm"
    sipm_edge::LengthQ      = 6.0u"mm"
    coupling_width::LengthQ = 0.25u"mm"

    # material abbreviations (resolved against goddess_root)
    goddess_root::String   = default_goddess_root()
    scint_material::String = "ej200"
    wrap_material::String  = "tyvek"

    function RingSpec(args...)
        spec = new(args...)
        spec.n_sipm in (1, 4) ||
            error("RingSpec: n_sipm must be 1 or 4, got $(spec.n_sipm)")
        spec.sipm_edge <= min(spec.flat_width, spec.thickness) ||
            error("RingSpec: sipm_edge ($(spec.sipm_edge)) must fit on a flat " *
                  "(flat_width $(spec.flat_width), thickness $(spec.thickness))")
        return spec
    end
end

function G4ScintKit.build_manifest(spec::RingSpec)

    b = ManifestBuilder(spec)
    g = strip_units(spec)              # plain mm, for the placement arithmetic

    # The SiPM's sensitive face sits this far along +z of its own frame (half
    # the 0.505 mm body depth; see docs/manifest_format.md, SIPM).
    sipm_face_offset = 0.2525

    # local z is the ring axis; this rotation puts it along world y.
    # flats = n_sipm: that many flats evenly spaced from local +x.
    ring = add_scint!(b;
        name       = "ring",
        shape      = :ring,
        rmin       = spec.rmin,
        rmax       = spec.rmax,
        thickness  = spec.thickness,
        flats      = spec.n_sipm,
        flat_width = spec.flat_width,
        rot        = (1, 0, 0,  0, 0, 1,  0, -1, 0),
    )

    # Each flat is a plane at this distance from the axis. The SiPM face sits
    # one coupling width outside it, facing in; the coupling slab fills the gap.
    flat_distance = sqrt(g.rmax^2 - (g.flat_width / 2)^2)
    for k in 0:(spec.n_sipm - 1)
        name = "sipm_$k"
        normal = (cospi(k / 2), sinpi(k / 2), 0.0)       # exact at quarter turns
        add_sipm!(b;
            name            = name,
            fiber           = ring,                       # read the ring directly
            face_dir        = _clean0(.-normal),
            rel_pos         = G4Coordinate(_clean0((flat_distance + g.coupling_width) .* normal), ring),
            edge_length     = spec.sipm_edge,
            coupling_normal = (0, 0, 1),
            coupling_pos    = G4Coordinate((0, 0, sipm_face_offset + g.coupling_width / 2), name),
            coupling_width  = spec.coupling_width,
        )
    end

    # after the SiPMs, so the wrapping is cut open around them
    add_wrapping!(b; scint = ring)

    return to_manifest(b; setup_label = "ring_$(spec.n_sipm)sipm")
end

# -0.0 -> 0.0, so directions serialise as "0" rather than "-0"
_clean0(t) = map(x -> x == 0 ? 0.0 : Float64(x), t)
