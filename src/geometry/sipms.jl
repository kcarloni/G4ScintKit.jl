# sipms.jl
#
# SiPM model registry: the table of model aliases that may appear in a
# `SipmEntry.model` field, the geometric dimensions (cell pitch and cell
# count → die edge length) for each, and helpers to look them up.
#
# Two backing routes (recorded as `factory`):
#   - `:builtin`     — g4sipm ships a hardcoded C++ subclass with bespoke
#                      physics (PDE curve, voltage trace). C++ side will
#                      construct it via `G4SipmModelFactory::create<…>`.
#   - `:config_file` — a generic `G4SipmConfigFileModel` constructed from a
#                      `.properties` file. The `properties_file` field gives
#                      its path relative to the g4sipm checkout (`$G4SIPM`);
#                      the manifest writer emits it as the SIPM line's
#                      `model_file=`, which the C++ side resolves the same way.
#                      These files carry their own provenance notes.
#
# Geometric dimensions live here as a hand-maintained table because g4sipm's
# `:builtin` models bake their numbers into C++ source (e.g.
# `g4sipm/g4sipm/src/model/impl/HamamatsuS12573100C.cc`) rather than into any
# parseable config file. The values are stable for a vendored g4sipm submodule;
# update this table only if g4sipm changes its model classes. The two models
# that *do* have matching `.properties` files (s10362-11-100c, s10362-33-050c)
# are cross-checked by the test suite.
#
# `edge_length = cell_pitch * sqrt(n_cells)` (cells are arranged in a square
# grid; cellPitch is the centre-to-centre cell spacing).

"""
    SipmModelInfo(; cell_pitch, n_cells, edge_length, factory, properties_file="")

Geometry + dispatch info for one g4sipm SiPM model.

- `cell_pitch`     :: `LengthQ` — microcell centre-to-centre spacing
- `n_cells`        :: `Int`     — total number of microcells in the die
- `edge_length`    :: `LengthQ` — die edge length (`cell_pitch * sqrt(n_cells)`)
- `factory`        :: `Symbol`  — `:builtin` or `:config_file`
- `properties_file`:: `String`  — `.properties` path relative to the g4sipm
                                  checkout, for `:config_file` models (empty
                                  for `:builtin`)
- `trace_units`    :: `Symbol`  — `:volt` or `:photoelectron` (see below)
- `gain` (datasheet, quoted at `gain_overvoltage`), `default_overvoltage` (the
  `.properties` file's own operating point, used when a manifest sets no
  `overvoltage=`) and `terminal_capacitance` — for converting a photoelectron
  trace to charge or current (see [`sipm_charge_per_pe`](@ref)); `NaN` where
  not recorded
"""
Base.@kwdef struct SipmModelInfo
    cell_pitch::LengthQ
    n_cells::Int
    edge_length::LengthQ
    factory::Symbol
    properties_file::String = ""

    # Unit convention of this model's voltage trace. `:volt` -- the trace is a
    # real voltage. `:photoelectron` -- it is normalised to 1.0 per fired cell
    # and carries no voltage scale; see the note on the S12573 entries below.
    trace_units::Symbol = :volt

    # Datasheet gain at `gain_overvoltage`, the file's default operating
    # overvoltage, and the terminal capacitance. Metadata only: g4sipm itself
    # never sees them (the test suite checks `default_overvoltage` against the
    # file's biasVoltage minus breakdown).
    gain::Float64 = NaN
    gain_overvoltage::VoltageQ = NaN * u"V"
    default_overvoltage::VoltageQ = NaN * u"V"
    terminal_capacitance::typeof(1.0u"pF") = NaN * u"pF"
end

# Construct a `:builtin` entry, deriving edge_length from cell_pitch * sqrt(n_cells).
_builtin(cell_pitch::LengthQ, n_cells::Integer; trace_units::Symbol = :volt) =
    SipmModelInfo(
        cell_pitch  = cell_pitch,
        n_cells     = Int(n_cells),
        edge_length = cell_pitch * sqrt(n_cells),
        factory     = :builtin,
        trace_units = trace_units)

# Construct a `:config_file` entry. These models all use a unit-amplitude trace
# (`voltageTrace-amplitude: 1`), so their traces are in photoelectrons.
_config_file(cell_pitch::LengthQ, n_cells::Integer, properties_file::AbstractString;
             gain, gain_overvoltage, default_overvoltage, terminal_capacitance) =
    SipmModelInfo(
        cell_pitch      = cell_pitch,
        n_cells         = Int(n_cells),
        edge_length     = cell_pitch * sqrt(n_cells),
        factory         = :config_file,
        properties_file = String(properties_file),
        trace_units     = :photoelectron,
        gain            = Float64(gain),
        gain_overvoltage     = gain_overvoltage,
        default_overvoltage  = default_overvoltage,
        terminal_capacitance = terminal_capacitance)

"""
    SIPM_MODELS :: Dict{String, SipmModelInfo}

The known g4sipm SiPM model aliases. Mirrors run.sh's old
`resolve_sipmmodel` switch and the C++ `G4SipmModelFactory::create<…>`
entrypoints. Use `sipm_model_info(alias)` rather than indexing directly
so unknown aliases produce a clear error.
"""
const SIPM_MODELS = Dict{String, SipmModelInfo}(
    # g4sipm generic default — implemented as G4SipmGenericSipmModel
    # (g4sipm/g4sipm/src/model/impl/G4SipmGenericSipmModel.cc).
    "generic"                  => _builtin(0.1u"mm",   100),

    # Hardcoded Hamamatsu factory classes in g4sipm. Cell pitch and count are
    # baked into their respective .cc files; see header of this file.
    "hamamatsu-s10362-11-100c" => _builtin(0.1u"mm",    100),  # 1×1 mm
    "hamamatsu-s10362-33-100c" => _builtin(0.1u"mm",    900),  # 3×3 mm
    "hamamatsu-s10362-33-050c" => _builtin(0.05u"mm", 3600),   # 3×3 mm
    "hamamatsu-s12651-050"     => _builtin(0.05u"mm",  400),   # 1×1 mm
    # These two are the only *built-in* models whose voltage trace is NOT a
    # voltage (the `.properties` models below share the convention):
    # upstream g4sipm gives them their own nested VoltageTraceModel returning
    # bare numbers (amplitude 1.0, v0 0.0, noise sigma 0.01) with no CLHEP::volt
    # scaling, unlike every other model, which shares
    # G4SipmGenericVoltageTraceModel (50 mV / 25 mV / 1 mV). The C++ writer
    # divides the trace by CLHEP::volt as it does every other quantity, which
    # for these two inflates a per-photoelectron amplitude by 1e6. `load` undoes
    # that -- see the voltage-trace section of output/load.jl. Everything else
    # about these models (hits, digi summary, PDE, cell count) is correct.
    "hamamatsu-s12573-100c"    => _builtin(0.1u"mm",  3600; trace_units = :photoelectron),   # 6×6 mm
    "hamamatsu-s12573-100x"    => _builtin(0.1u"mm",  3600; trace_units = :photoelectron),   # 6×6 mm

    # `.properties` models for the SiPMs TAMBO considered, plus IceScint's.
    # Each file documents where every number came from. Cell counts are the
    # file's square grid (sqrt(n) cells per side), which can differ slightly
    # from the datasheet count because of dead corners; the gain (and the
    # overvoltage it is quoted at) and the capacitance are datasheet values
    # (MICROC-SERIES/D; Hamamatsu kapd1052e and kapd1064e). The onsemi file runs
    # at 5 V by default (close to the lab's 29.7 V bias), the Hamamatsu files at
    # their recommended overvoltage.
    "onsemi-microfc-60035"     => _config_file(0.04347826087u"mm", 19044,
        "sample/resources/sensl-microfc-60035-sm.properties";
        gain = 3.0e6, gain_overvoltage = 2.5u"V", default_overvoltage = 5.0u"V",
        terminal_capacitance = 3400.0u"pF"),
    "hamamatsu-s13360-6025pe"  => _config_file(0.025u"mm", 57600,
        "sample/resources/hamamatsu-s13360-6025pe.properties";
        gain = 7.0e5, gain_overvoltage = 5.0u"V", default_overvoltage = 5.0u"V",
        terminal_capacitance = 1280.0u"pF"),
    "hamamatsu-s13360-6075pe"  => _config_file(0.075u"mm", 6400,
        "sample/resources/hamamatsu-s13360-6075pe.properties";
        gain = 4.0e6, gain_overvoltage = 3.0u"V", default_overvoltage = 3.0u"V",
        terminal_capacitance = 1280.0u"pF"),
    "hamamatsu-s14160-6050hs"  => _config_file(0.05u"mm", 14400,
        "sample/resources/hamamatsu-s14160-6050hs.properties";
        gain = 2.5e6, gain_overvoltage = 2.7u"V", default_overvoltage = 2.7u"V",
        terminal_capacitance = 2000.0u"pF"),
)

"""
    sipm_model_info(alias) -> SipmModelInfo

Look up `alias` in [`SIPM_MODELS`](@ref); error with a sorted list of valid
aliases otherwise. Use the empty string to mean "no g4sipm model" (GODDESS
photodetector); that case should be handled by the caller, not passed in.
"""
function sipm_model_info(alias::AbstractString)
    isempty(alias) && error("sipm_model_info: empty model alias " *
                            "(empty means \"no g4sipm model\" — handle that " *
                            "case at the call site)")
    haskey(SIPM_MODELS, alias) && return SIPM_MODELS[alias]
    error("sipm_model_info: unknown SiPM model '$alias' (known: " *
          join(sort(collect(keys(SIPM_MODELS))), ", ") * ")")
end

"""
    sipm_edge_length(alias) -> LengthQ

Die edge length of the SiPM model `alias`. Shorthand for
`sipm_model_info(alias).edge_length`.
"""
sipm_edge_length(alias::AbstractString) = sipm_model_info(alias).edge_length


# ---------------------------------------------------------------------------
#  `.properties` models: file location, charge per photoelectron, current
# ---------------------------------------------------------------------------

"""
    default_g4sipm_root() -> String

The g4sipm checkout that `:config_file` models' `properties_file` paths are
relative to. Resolved in order: the `G4SIPM` environment variable (exported by
`bash_scripts/setup_paths.sh`, and what the C++ side resolves a manifest's
`model_file=` against), then `G4SCINTKIT_DIR`, then the in-bundle layout.
"""
function default_g4sipm_root()
    haskey(ENV, "G4SIPM")         && return ENV["G4SIPM"]
    haskey(ENV, "G4SCINTKIT_DIR") && return joinpath(ENV["G4SCINTKIT_DIR"], "g4sipm")
    return normpath(joinpath(@__DIR__, "..", "..", "..", "g4sipm"))
end

"""
    sipm_properties_path(alias; g4sipm_root = default_g4sipm_root()) -> String

Absolute path of the `.properties` file behind a `:config_file` model alias.
Errors for built-in aliases, which have no such file.
"""
function sipm_properties_path(alias::AbstractString; g4sipm_root = default_g4sipm_root())
    info = sipm_model_info(alias)
    info.factory === :config_file ||
        error("sipm_properties_path: '$alias' is a built-in g4sipm model with no .properties file")
    return joinpath(g4sipm_root, info.properties_file)
end

"""
    sipm_charge_per_pe(alias; overvoltage = nothing) -> charge

Charge one fired microcell delivers, `gain × e`, at `overvoltage` (a voltage, or
a number in volts). Pass the overvoltage the run used: the default, the model's
`default_overvoltage`, is right only for a run whose manifest sets no
`overvoltage=`.
The datasheet gain is quoted at `gain_overvoltage` and scaled linearly to other
overvoltages (gain = C_cell × V_ov / e, a fixed cell capacitance). Measured gain
curves can bend slightly: onsemi's own plot reads ~5×10⁶ at 5 V where linear
scaling gives 6×10⁶. Errors when the registry has no gain for `alias`.
"""
function sipm_charge_per_pe(alias::AbstractString; overvoltage = nothing)
    info = sipm_model_info(alias)
    isnan(info.gain) && error("sipm_charge_per_pe: no gain recorded for SiPM model '$alias'")
    v_ov = overvoltage === nothing ? info.default_overvoltage :
           overvoltage isa Quantity ? overvoltage : overvoltage * u"V"
    return uconvert(u"pC", info.gain * q_electron * (v_ov / info.gain_overvoltage))
end

# The g4sipm single-cell pulse is A·(1 - exp(-t/τr))·exp(-t/τf); its area per
# unit amplitude is τf²/(τr + τf).
function _sipm_pulse_area(alias::AbstractString; g4sipm_root = default_g4sipm_root())
    path = sipm_properties_path(alias; g4sipm_root)
    τr = _parse_time_ns(_read_property(path, "voltageTrace-tauRise")) * u"ns"
    τf = _parse_time_ns(_read_property(path, "voltageTrace-tauFall")) * u"ns"
    return τf^2 / (τr + τf)
end

# Parse a g4sipm time value such as "95.58 * ns" to Float64 nanoseconds.
function _parse_time_ns(s::AbstractString)
    parts = split(s, '*')
    value = parse(Float64, strip(parts[1]))
    unit = length(parts) == 1 ? "ns" : strip(parts[2])
    unit == "ns" && return value
    unit == "ps" && return value * 1e-3
    unit == "us" && return value * 1e3
    error("_parse_time_ns: unhandled time unit '$unit' in '$s'")
end

"""
    sipm_current(trace, alias; overvoltage = nothing) -> current trace

Convert a photoelectron trace (as `load` returns it for `:photoelectron`
models: each fired cell adds the template (1 − e^(−t/τr))·e^(−t/τf) with unit
amplitude, whose peak is somewhat below 1 when τr is not ≪ τf) to the current
the SiPM itself delivers, in µA. Each photoelectron's pulse is scaled to carry
[`sipm_charge_per_pe`](@ref) at `overvoltage`; as there, pass the run's
overvoltage.

This is the SiPM's *intrinsic* current: the microcell recharge is in the pulse
shape, but the low-pass formed by the terminal capacitance and whatever load
reads the SiPM out is not. Model that downstream (e.g. in SPICE, with
`sipm_model_info(alias).terminal_capacitance` across the load).
"""
function sipm_current(trace::AbstractVector, alias::AbstractString; overvoltage = nothing)
    info = sipm_model_info(alias)
    info.trace_units === :photoelectron ||
        error("sipm_current: '$alias' reports its trace in $(info.trace_units), not photoelectrons")
    info.factory === :config_file ||
        error("sipm_current: no pulse shape on record for built-in model '$alias'")
    scale = sipm_charge_per_pe(alias; overvoltage) / _sipm_pulse_area(alias)
    return uconvert.(u"μA", trace .* scale)
end
