"""
    BlockSpec(; kwargs...)

A rectangular EJ-200 block read out directly, with no fibre: `length` along z,
`width` along x, `thickness` along y, wrapped in Tyvek, with one SiPM centred on
an end face. `sipm_end = :short` puts it on the +z face (width × thickness);
`:long` puts it on the +x face (length × thickness); `:top` puts it on the
+y face (width × length), facing down through the thickness.

Bundled with G4ScintKit as the simplest example of a SiPM reading a
scintillator directly. Lengths are unitful.
"""
Base.@kwdef struct BlockSpec <: DetectorSpec

    # block tile
    length::LengthQ    = 20.0u"cm"     # along z
    width::LengthQ     = 10.0u"cm"     # along x
    thickness::LengthQ = 1.0u"cm"      # along y

    # readout
    sipm_end::Symbol          = :short # :short (+z), :long (+x) or :top (+y face)
    sipm_edge::LengthQ        = 6.0u"mm"
    coupling_width::LengthQ   = 0.25u"mm"

    # material abbreviations (resolved against goddess_root)
    goddess_root::String   = default_goddess_root()
    scint_material::String = "ej200"
    wrap_material::String  = "tyvek"

    function BlockSpec(args...)
        spec = new(args...)
        spec.sipm_end in (:short, :long, :top) ||
            error("BlockSpec: sipm_end must be :short, :long or :top, got :$(spec.sipm_end)")
        # the SiPM must fit on the face it reads
        if spec.sipm_end === :top
            spec.sipm_edge <= min(spec.width, spec.length) ||
                error("BlockSpec: sipm_edge ($(spec.sipm_edge)) is larger than the " *
                      "top face ($(spec.width) × $(spec.length))")
        else
            spec.sipm_edge <= spec.thickness ||
                error("BlockSpec: sipm_edge ($(spec.sipm_edge)) is larger than the " *
                      "block thickness ($(spec.thickness))")
        end
        return spec
    end
end

function G4ScintKit.build_manifest(spec::BlockSpec)

    b = ManifestBuilder(spec)
    g = strip_units(spec)              # plain mm, for the placement arithmetic

    # The SiPM's sensitive face sits this far along +z of its own frame (half
    # the 0.505 mm body depth; see docs/manifest_format.md, SIPM).
    sipm_face_offset = 0.2525

    block = add_scint!(b;
        name = "block",
        dims = (spec.width, spec.thickness, spec.length),
    )

    # SiPM face one coupling width outside the chosen face, facing in; the
    # coupling slab fills the gap. Positions are in the block's own frame.
    if spec.sipm_end === :short
        rel_pos, face_dir = (0.0, 0.0, g.length / 2 + g.coupling_width), (0, 0, -1)
    elseif spec.sipm_end === :top
        rel_pos, face_dir = (0.0, g.thickness / 2 + g.coupling_width, 0.0), (0, -1, 0)
    else
        rel_pos, face_dir = (g.width / 2 + g.coupling_width, 0.0, 0.0), (-1, 0, 0)
    end
    add_sipm!(b;
        name            = "sipm",
        fiber           = block,                          # read the block directly
        face_dir        = face_dir,
        rel_pos         = G4Coordinate(rel_pos, block),
        edge_length     = spec.sipm_edge,
        coupling_normal = (0, 0, 1),
        coupling_pos    = G4Coordinate((0, 0, sipm_face_offset + g.coupling_width / 2), "sipm"),
        coupling_width  = spec.coupling_width,
    )

    # after the SiPM, so the wrapping is cut open around it
    add_wrapping!(b; scint = block)

    return to_manifest(b; setup_label = "block_$(spec.sipm_end)_end")
end
