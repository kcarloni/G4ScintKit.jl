# materials.jl
#
# Material-file resolution for detector designs: the abbreviation maps (ported
# from run.sh's resolve_* tables), the lookup that turns an abbreviation into an
# absolute GODDESS `.properties` path, the per-design `ResolvedMaterials` bundle,
# and the fibre-geometry reader (`fiber_cross_section`).
#
# A `DetectorSpec` carries material abbreviations (`scint_material`, …); this
# layer turns them into the concrete paths the C++ side reads.

# ---------------------------------------------------------------------------
#  Material-file abbreviation maps (port run.sh's resolve_* tables)
# ---------------------------------------------------------------------------

const _SCINT_FILES = Dict(
    "fermilab"   => "Fermilab_scintillator.properties",
    "bc404"      => "Saint-Gobain_BC-404.properties",
    "bc408"      => "Saint-Gobain_BC-408.properties",
    "bc452-2pb"  => "Saint-Gobain_BC-452_2perCentLead.properties",
    "bc452-5pb"  => "Saint-Gobain_BC-452_5perCentLead.properties",
    "bc452-10pb" => "Saint-Gobain_BC-452_10perCentLead.properties",
    "ej200"      => "Eljen_EJ-200.properties",
)

const _WRAP_FILES = Dict(
    "tio2"   => "Wrapping_TiO2.properties",
    "teflon" => "Wrapping_Teflon.properties",
    "alu"    => "Wrapping_Aluminum.properties",
    "bc620"  => "Wrapping_Saint-Gobain_BC-620.properties",
    "tyvek"  => "Wrapping_Tyvek.properties",
)

const _FIBER_FILES = Dict(
    "y11-200-r1"    => "Kuraray_Y11-200_round_1mm.properties",
    "y11-200-r1-sc" => "Kuraray_Y11-200_round_1mm_singleClad.properties",
    "y11-200-s1-sc" => "Kuraray_Y11-200_square_1mm_singleClad.properties",
    "y11-300-r1"    => "Kuraray_Y11-300_round_1mm.properties",
    "bcf10-ms1"     => "Saint-Gobain_BCF-10_multi_square_1mm.properties",
    # pre-XL Saint-Gobain BCF-92 from the original GODDeSS package, kept for
    # old manifests (see Fibre/legacy/README.md); use "bcf92xl-r-sc" instead
    "bcf92-r1"      => "legacy/Saint-Gobain_BCF-92_round_1mm.properties",
    "bcf92-r1-sc"   => "legacy/Saint-Gobain_BCF-92_round_1mm_singleClad.properties",
    "bcf92-q1"      => "legacy/Saint-Gobain_BCF-92_quadratic_1mm.properties",
    "bcf92-q1-sc"   => "legacy/Saint-Gobain_BCF-92_quadratic_1mm_singleClad.properties",
    "bcf98-r1"      => "Saint-Gobain_BCF-98_round_1mm.properties",
    "bcf98-r1-sc"   => "Saint-Gobain_BCF-98_round_1mm_singleClad.properties",
    "bcf98-r2"      => "Saint-Gobain_BCF-98_round_2mm.properties",
    "bcf98-r2-sc"   => "Saint-Gobain_BCF-98_round_2mm_singleClad.properties",
    "bcf98-q1"      => "Saint-Gobain_BCF-98_quadratic_1mm.properties",
    "bcf98-q1-sc"   => "Saint-Gobain_BCF-98_quadratic_1mm_singleClad.properties",
    "bcf98-q2"      => "Saint-Gobain_BCF-98_quadratic_2mm.properties",
    "bcf98-q2-sc"   => "Saint-Gobain_BCF-98_quadratic_2mm_singleClad.properties",
    "eo534b"        => "EO-534B.properties",
    # diameter-free files: the fibre size comes from the manifest (`diameter=`),
    # falling back to the file's default (1 mm diameter)
    "ys2-r"         => "Kuraray_YS-2_round.properties",
    "bcf91axl-r-sc" => "Luxium_BCF-91AXL_round_singleClad.properties",
    "bcf92xl-r-sc"  => "Luxium_BCF-92XL_round_singleClad.properties",
    "bcf9929axl-r-sc" => "Luxium_BCF-9929AXL_round_singleClad.properties",
    "ej180-r-sc"    => "Eljen_EJ-180_round_singleClad.properties",
)

const _CEMENT_FILES = Dict(
    "bc600"  => "Saint-Gobain_BC-600.properties",
    "air"    => "air.properties",
    "air1mm" => "air_1mm_fiber.properties",
)

# ---------------------------------------------------------------------------
#  Status and availability of each material file
# ---------------------------------------------------------------------------
#
# `status` says how far to trust a file's numbers:
#   :reviewed    checked in this fork; the file header gives its sources
#   :upstream    inherited from GODDeSS 4.3 (2016) and not reviewed since
#   :superseded  kept only so old manifests still run; use `superseded_by`
# `available` says whether the product can be bought (see
# MATERIALS_AVAILABILITY_CHECKED): :yes, :no, :unknown, :custom (made to order
# by a few producers, e.g. Fermilab extrusions and their co-extruded TiO2
# coating), :generic (not one specific product: foil, PTFE tape, Tyvek) or
# :free (air).
# Keyed by the file's path under source/MaterialProperties/.
#
# Availability evidence (manufacturer pages, checked 2026-12-03):
#   Luxium (ex-Saint-Gobain) plastics: luxiumsolutions.com/radiation-detection-scintillators/
#     plastic-scintillators -- BC-404/408 listed; BC-452 "standard material contains 1% or
#     2% lead", 5 % and 10 % not mentioned. BC-620 and BC-600 have no product page (Eljen
#     sells EJ-510 paint and EJ-500 cement as equivalents).
#   Luxium fibres: .../fibers and the fibre brochure -- only the XL series is listed
#     (BCF-10XL round only, BCF-98XL round single-clad, BCF-91AXL/92XL/9929AXL), so the
#     pre-XL BCF-10, BCF-98 and BCF-92 files describe products no longer listed.
#   Eljen: eljentechnology.com/products -- EJ-200 and EJ-180 listed.
#   Kuraray: methacrylate.kuraray.com/en/products/psf/wavelength-shiftingfiber/ and the
#     PSF catalog -- Y-11(200) and YS-2 listed; dye concentration (e.g. 300 ppm) is
#     specified by the customer; square fibres single-clad only.
#   Edmund Optics #02-534 (1 mm bare plastic fibre): in the 2023 catalog export, in stock.

"Date the `available` column of [`list_materials`](@ref) was last checked."
const MATERIALS_AVAILABILITY_CHECKED = "2026-12-03"

const _MATERIAL_STATUS = Dict{String,NamedTuple{(:status, :superseded_by, :available),Tuple{Symbol,String,Symbol}}}(
    # scintillators
    "Scintillator/Fermilab_scintillator.properties"              => (status = :reviewed, superseded_by = "", available = :custom),
    "Scintillator/Eljen_EJ-200.properties"                        => (status = :reviewed, superseded_by = "", available = :yes),
    "Scintillator/Saint-Gobain_BC-404.properties"                 => (status = :upstream, superseded_by = "", available = :yes),
    "Scintillator/Saint-Gobain_BC-408.properties"                 => (status = :upstream, superseded_by = "", available = :yes),
    "Scintillator/Saint-Gobain_BC-452_2perCentLead.properties"    => (status = :upstream, superseded_by = "", available = :yes),
    "Scintillator/Saint-Gobain_BC-452_5perCentLead.properties"    => (status = :upstream, superseded_by = "", available = :unknown),
    "Scintillator/Saint-Gobain_BC-452_10perCentLead.properties"   => (status = :upstream, superseded_by = "", available = :unknown),
    # wrappings (TiO2 is the coating co-extruded with the Fermilab scintillator)
    "Scintillator/Wrapping_TiO2.properties"                       => (status = :reviewed, superseded_by = "", available = :custom),
    "Scintillator/Wrapping_Aluminum.properties"                   => (status = :upstream, superseded_by = "", available = :generic),
    "Scintillator/Wrapping_Teflon.properties"                     => (status = :upstream, superseded_by = "", available = :generic),
    "Scintillator/Wrapping_Tyvek.properties"                      => (status = :upstream, superseded_by = "", available = :generic),
    "Scintillator/Wrapping_Saint-Gobain_BC-620.properties"        => (status = :upstream, superseded_by = "", available = :unknown),
    # fibres
    "Fibre/Kuraray_Y11-200_round_1mm.properties"                  => (status = :reviewed, superseded_by = "", available = :yes),
    "Fibre/Kuraray_Y11-200_round_1mm_singleClad.properties"       => (status = :reviewed, superseded_by = "", available = :yes),
    "Fibre/Kuraray_Y11-200_square_1mm_singleClad.properties"      => (status = :reviewed, superseded_by = "", available = :yes),
    "Fibre/Kuraray_Y11-300_round_1mm.properties"                  => (status = :reviewed, superseded_by = "", available = :yes),
    "Fibre/Kuraray_YS-2_round.properties"                         => (status = :reviewed, superseded_by = "", available = :yes),
    "Fibre/Luxium_BCF-91AXL_round_singleClad.properties"          => (status = :reviewed, superseded_by = "", available = :yes),
    "Fibre/Luxium_BCF-92XL_round_singleClad.properties"           => (status = :reviewed, superseded_by = "", available = :yes),
    "Fibre/Luxium_BCF-9929AXL_round_singleClad.properties"        => (status = :reviewed, superseded_by = "", available = :yes),
    "Fibre/Eljen_EJ-180_round_singleClad.properties"              => (status = :reviewed, superseded_by = "", available = :yes),
    "Fibre/Saint-Gobain_BCF-10_multi_square_1mm.properties"       => (status = :upstream, superseded_by = "", available = :unknown),
    "Fibre/Saint-Gobain_BCF-98_round_1mm.properties"              => (status = :upstream, superseded_by = "", available = :unknown),
    "Fibre/Saint-Gobain_BCF-98_round_1mm_singleClad.properties"   => (status = :upstream, superseded_by = "", available = :unknown),
    "Fibre/Saint-Gobain_BCF-98_round_2mm.properties"              => (status = :upstream, superseded_by = "", available = :unknown),
    "Fibre/Saint-Gobain_BCF-98_round_2mm_singleClad.properties"   => (status = :upstream, superseded_by = "", available = :unknown),
    "Fibre/Saint-Gobain_BCF-98_quadratic_1mm.properties"          => (status = :upstream, superseded_by = "", available = :unknown),
    "Fibre/Saint-Gobain_BCF-98_quadratic_1mm_singleClad.properties" => (status = :upstream, superseded_by = "", available = :unknown),
    "Fibre/Saint-Gobain_BCF-98_quadratic_2mm.properties"          => (status = :upstream, superseded_by = "", available = :unknown),
    "Fibre/Saint-Gobain_BCF-98_quadratic_2mm_singleClad.properties" => (status = :upstream, superseded_by = "", available = :unknown),
    "Fibre/EO-534B.properties"                                    => (status = :upstream, superseded_by = "", available = :yes),
    "Fibre/legacy/Saint-Gobain_BCF-92_round_1mm.properties"       => (status = :superseded, superseded_by = "bcf92xl-r-sc", available = :unknown),
    "Fibre/legacy/Saint-Gobain_BCF-92_round_1mm_singleClad.properties" => (status = :superseded, superseded_by = "bcf92xl-r-sc", available = :unknown),
    "Fibre/legacy/Saint-Gobain_BCF-92_quadratic_1mm.properties"   => (status = :superseded, superseded_by = "bcf92xl-r-sc", available = :unknown),
    "Fibre/legacy/Saint-Gobain_BCF-92_quadratic_1mm_singleClad.properties" => (status = :superseded, superseded_by = "bcf92xl-r-sc", available = :unknown),
    # optical cements (air: checked n_ref, composition and attenuation; the two
    # files differ only in d_layer, the embedment thickness of a glued fibre)
    "OpticalCement/air.properties"                                => (status = :reviewed, superseded_by = "", available = :free),
    "OpticalCement/air_1mm_fiber.properties"                      => (status = :reviewed, superseded_by = "", available = :free),
    "OpticalCement/Saint-Gobain_BC-600.properties"                => (status = :upstream, superseded_by = "", available = :unknown),
)

"""
    default_goddess_root() -> String

Path to the GODDeSS package root, which is where the material `.properties`
files are resolved from.

Resolved in order: the `GODDESS` environment variable, then `G4SCINTKIT_DIR`,
then the in-bundle layout. `GODDESS` is preferred because it is what
`bash_scripts/setup_paths.sh` exports *and* what the C++ side resolves relative
manifest material paths against, so one setting configures both layers
consistently.

Only the final fallback assumes this file sits at
`<bundle>/G4ScintKit.jl/src/geometry/`, i.e. that the package lives inside the
bundle checkout. That does not hold when `G4ScintKit.jl` is added through `Pkg`
(a `[sources]` git URL puts it in the Julia depot, nowhere near a
`goddess-package/`), which is why the environment variables come first — a
standalone install must set one of them, or pass `goddess_root` explicitly.
"""
function default_goddess_root()
    haskey(ENV, "GODDESS")        && return ENV["GODDESS"]
    haskey(ENV, "G4SCINTKIT_DIR") && return joinpath(ENV["G4SCINTKIT_DIR"], "goddess-package")
    return normpath(joinpath(@__DIR__, "..", "..", "..", "goddess-package"))
end

# Resolve a material abbreviation to the absolute .properties path, matching
# the path run.sh builds: <goddess>/source/MaterialProperties/<subdir>/<file>.
function _resolve_material(goddess_root::AbstractString, subdir::AbstractString,
                           table::Dict{String,String}, key::AbstractString)
    haskey(table, key) || error("unknown material abbreviation '$key' (known: " *
        join(sort(collect(keys(table))), ", ") * ")")
    st = get(_MATERIAL_STATUS, joinpath(subdir, table[key]), nothing)
    st !== nothing && st.status === :superseded &&
        @warn "material '$key' is superseded and kept only for old manifests; " *
              "use '$(st.superseded_by)' instead" maxlog = 1 _id = Symbol(:superseded_, key)
    return joinpath(goddess_root, "source", "MaterialProperties", subdir, table[key])
end

# The abbreviation tables by kind; the kind names the DetectorSpec field
# (`scint_material`, `wrap_material`, `wls_material`, `cement_material`).
const _MATERIAL_TABLES = (
    scint  = ("Scintillator",  _SCINT_FILES),
    wrap   = ("Scintillator",  _WRAP_FILES),
    wls    = ("Fibre",         _FIBER_FILES),
    cement = ("OpticalCement", _CEMENT_FILES),
)

# A material file's first comment line, minus the GODDeSS boilerplate:
# "# material properties of the Eljen ... Scintillator (...):" -> "Eljen ... Scintillator (...)".
function _material_description(path::AbstractString)
    isfile(path) || return ""
    for line in eachline(path)
        startswith(line, "#") || continue
        d = strip(lstrip(line, '#'))
        isempty(d) && continue
        d = replace(d, r"^material properties of (the |an? )?"i => "")
        return String(rstrip(d, ':'))
    end
    return ""
end

"""
    list_materials([kind]; goddess_root = default_goddess_root()) -> StructArray

The material abbreviations a `DetectorSpec` accepts, one row each: `kind`
(`:scint`, `:wrap`, `:wls` or `:cement`, for the spec fields `scint_material`,
`wrap_material`, `wls_material` and `cement_material`), `key` (the abbreviation),
`status`, `superseded_by`, `available`, `description` (the file's first comment
line) and `file` (under `source/MaterialProperties/`). Pass a `kind` to list
one table, and `filter` the result to narrow it further; it stays a table.

`status` says how far to trust the numbers, the same way as in
[`list_sipm_models`](@ref):
- `:reviewed`: checked in this fork; the file header gives its sources
- `:upstream`: inherited from GODDeSS 4.3 (2016) and not reviewed since
- `:superseded`: kept only so old manifests still run; use `superseded_by`

`available` says whether the product can still be bought, as of
`MATERIALS_AVAILABILITY_CHECKED`: `:yes`, `:no`, `:unknown`, `:custom` (made to
order by a few producers, like the Fermilab extrusions and their TiO2 coating),
`:generic` (not one specific product, like aluminum foil) or `:free` (air).
"""
function list_materials(kind::Union{Nothing,Symbol} = nothing;
                        goddess_root::AbstractString = default_goddess_root())
    kinds = kind === nothing ? keys(_MATERIAL_TABLES) : (kind,)
    kind === nothing || haskey(_MATERIAL_TABLES, kind) ||
        error("list_materials: unknown kind :$kind (known: " *
              join((":$k" for k in keys(_MATERIAL_TABLES)), ", ") * ")")
    rows = NamedTuple{(:kind, :key, :status, :superseded_by, :available, :description, :file),
                      Tuple{Symbol,String,Symbol,String,Symbol,String,String}}[]
    for k in kinds
        subdir, table = _MATERIAL_TABLES[k]
        for key in sort(collect(keys(table)))
            file = joinpath(subdir, table[key])
            path = joinpath(goddess_root, "source", "MaterialProperties", file)
            st = get(_MATERIAL_STATUS, file, (status = :unknown, superseded_by = "", available = :unknown))
            push!(rows, (kind = k, key = key, status = st.status, superseded_by = st.superseded_by,
                         available = st.available, description = _material_description(path),
                         file = file))
        end
    end
    return StructArray(rows)
end

# ---------------------------------------------------------------------------
#  Resolved materials
# ---------------------------------------------------------------------------

"""
    ResolvedMaterials(scint, wrap, wls, cement)
    ResolvedMaterials(spec)

The four `.properties` file paths a detector design needs, resolved once. The
`spec` form reads the standard abbreviation fields (`goddess_root`,
`scint_material`, `wrap_material`, `wls_material`, `cement_material`) and
resolves each against the GODDESS package — the same paths `run.sh` builds.
A design without fibres may omit `wls_material` / `cement_material`; those
paths are then `""` and asking the builder for `:wls` / `:cement` errors.
"""
struct ResolvedMaterials
    scint::String
    wrap::String
    wls::String
    cement::String
end

function ResolvedMaterials(spec)
    root = spec.goddess_root
    return ResolvedMaterials(
        _resolve_material(root, "Scintillator",  _SCINT_FILES,  spec.scint_material),
        _resolve_material(root, "Scintillator",  _WRAP_FILES,   spec.wrap_material),
        hasproperty(spec, :wls_material) ?
            _resolve_material(root, "Fibre", _FIBER_FILES, spec.wls_material) : "",
        hasproperty(spec, :cement_material) ?
            _resolve_material(root, "OpticalCement", _CEMENT_FILES, spec.cement_material) : "",
    )
end

# ---------------------------------------------------------------------------
#  Fibre geometry from the material file
# ---------------------------------------------------------------------------

# Read the raw value of `key` from a GODDESS `.properties` file. Lines are
# `key: value` or `key = value`; `#` starts a comment.
function _read_property(file::AbstractString, key::AbstractString)
    for line in eachline(file)
        ci = findfirst(==('#'), line)
        content = ci === nothing ? line : line[1:prevind(line, ci)]
        si = findfirst(c -> c == ':' || c == '=', content)
        si === nothing && continue
        strip(content[1:prevind(content, si)]) == key || continue
        return strip(content[nextind(content, si):end])
    end
    error("property '$key' not found in $file")
end

# Parse a GODDESS length value (e.g. "0.50 * mm") to plain Float64 millimetres.
function _parse_length_mm(s::AbstractString)
    parts = split(s, '*')
    value = parse(Float64, strip(parts[1]))
    length(parts) == 1 && return value                   # bare number: assume mm
    unit = strip(parts[2])
    factor = unit == "mm" ? 1.0   :
             unit == "cm" ? 10.0  :
             unit == "m"  ? 1000.0 :
             error("unsupported length unit '$unit' (expected mm, cm or m)")
    return value * factor
end

"""
    fiber_cross_section(properties_file; diameter=nothing)
        -> (; profile::Symbol, width::LengthQ)

Read a fibre's transverse geometry from its GODDESS `.properties` file.
`profile` is `:round` or `:quadratic`; `width` is the full transverse size
(a unitful length in mm) — `2 × radius` for a round fibre, `edge_length` for a
quadratic one. Lets a `build_manifest` derive the fibre diameter from the chosen
`wls_material` rather than hard-coding it.

`diameter` is the geometry-level override that a manifest `FIBER` line carries
as `diameter=` (see the `diameter` keyword of [`add_fiber_path!`](@ref) and
friends): when given (a unitful length, or a number in mm), `width` reports
that effective width instead of the file's, so a design can size holes,
pitches and clearances from what GODDESS will actually build. `nothing` (the
default) reports the file's own width.
"""
function fiber_cross_section(properties_file::AbstractString; diameter=nothing)
    isfile(properties_file) ||
        error("fiber_cross_section: no such file: $properties_file")
    profile = Symbol(_read_property(properties_file, "profile"))
    if diameter !== nothing
        profile in (:round, :quadratic) ||
            error("fiber_cross_section: unknown profile '$profile' in " *
                  "$properties_file (expected round or quadratic)")
        d = _to_mm(diameter)
        (isfinite(d) && d > 0) ||
            error("fiber_cross_section: diameter override must be a positive length (got $diameter)")
        return (; profile = profile, width = d * u"mm")
    end
    if profile === :round
        width = 2 * _parse_length_mm(_read_property(properties_file, "radius")) * u"mm"
    elseif profile === :quadratic
        width = _parse_length_mm(_read_property(properties_file, "edge_length")) * u"mm"
    else
        error("fiber_cross_section: unknown profile '$profile' in " *
              "$properties_file (expected round or quadratic)")
    end
    return (; profile = profile, width = width)
end
