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
- `status`         :: `Symbol`  — how far to trust the model: `:reviewed`
                                  (checked in this fork, sources in the file
                                  header), `:upstream` (inherited from g4sipm,
                                  not reviewed) or `:superseded` (kept for old
                                  manifests; use `superseded_by`), as in
                                  `list_materials`
- `superseded_by`  :: `String`  — the alias to use instead, for `:superseded`
- `available`      :: `Symbol`  — whether the part can still be bought, as of
                                  `SIPM_AVAILABILITY_CHECKED`: `:yes`, `:no`,
                                  `:unknown` or `:generic` (not a product)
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

    # How far to trust the model, and whether the part is still sold. Same
    # meanings as in `list_materials`. The built-in models come from upstream
    # g4sipm, with noise and PDE hardcoded in C++ and independent of the bias.
    status::Symbol = :upstream
    superseded_by::String = ""
    available::Symbol = :unknown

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
_builtin(cell_pitch::LengthQ, n_cells::Integer; available::Symbol = :unknown) =
    SipmModelInfo(
        cell_pitch  = cell_pitch,
        n_cells     = Int(n_cells),
        edge_length = cell_pitch * sqrt(n_cells),
        factory     = :builtin,
        status      = :upstream,
        available   = available)

# Construct a `:config_file` entry.
_config_file(cell_pitch::LengthQ, n_cells::Integer, properties_file::AbstractString;
             gain, gain_overvoltage, default_overvoltage, terminal_capacitance,
             available::Symbol = :unknown) =
    SipmModelInfo(
        cell_pitch      = cell_pitch,
        n_cells         = Int(n_cells),
        edge_length     = cell_pitch * sqrt(n_cells),
        factory         = :config_file,
        properties_file = String(properties_file),
        gain            = Float64(gain),
        gain_overvoltage     = gain_overvoltage,
        default_overvoltage  = default_overvoltage,
        terminal_capacitance = terminal_capacitance,
        status               = :reviewed,
        available            = available)

# Availability (manufacturer pages, checked 2026-12-03): the S13360-6025PE/-6075PE and
# S14160-6050HS have live Hamamatsu product pages; onsemi lists MICROFC-60035-SMT as
# Active (its 1H2026 discontinuation notice covers only the 10010 and 10035 parts).
# The S10362, S12651 and S12573 parts are absent from Hamamatsu's current MPPC lineup,
# so they are marked :no (a Hamamatsu note calls S10362 the "previous product" to S12571;
# a distributor archive lists S12573 as replaced by S13361; no discontinuation notice
# could be read).
"Date the `available` field of the SiPM registry was last checked."
const SIPM_AVAILABILITY_CHECKED = "2026-12-03"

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
    "generic"                  => _builtin(0.1u"mm",   100; available = :generic),

    # Hardcoded Hamamatsu factory classes in g4sipm. Cell pitch and count are
    # baked into their respective .cc files; see header of this file.
    "hamamatsu-s10362-11-100c" => _builtin(0.1u"mm",    100; available = :no),  # 1×1 mm
    "hamamatsu-s10362-33-100c" => _builtin(0.1u"mm",    900; available = :no),  # 3×3 mm
    "hamamatsu-s10362-33-050c" => _builtin(0.05u"mm", 3600; available = :no),   # 3×3 mm
    "hamamatsu-s12651-050"     => _builtin(0.05u"mm",  400; available = :no),   # 1×1 mm
    "hamamatsu-s12573-100c"    => _builtin(0.1u"mm",  3600; available = :no),   # 6×6 mm
    "hamamatsu-s12573-100x"    => _builtin(0.1u"mm",  3600; available = :no),   # 6×6 mm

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
        terminal_capacitance = 3400.0u"pF",
        available = :yes),
    "hamamatsu-s13360-6025pe"  => _config_file(0.025u"mm", 57600,
        "sample/resources/hamamatsu-s13360-6025pe.properties";
        gain = 7.0e5, gain_overvoltage = 5.0u"V", default_overvoltage = 5.0u"V",
        terminal_capacitance = 1280.0u"pF",
        available = :yes),
    "hamamatsu-s13360-6075pe"  => _config_file(0.075u"mm", 6400,
        "sample/resources/hamamatsu-s13360-6075pe.properties";
        gain = 4.0e6, gain_overvoltage = 3.0u"V", default_overvoltage = 3.0u"V",
        terminal_capacitance = 1280.0u"pF",
        available = :yes),
    "hamamatsu-s14160-6050hs"  => _config_file(0.05u"mm", 14400,
        "sample/resources/hamamatsu-s14160-6050hs.properties";
        gain = 2.5e6, gain_overvoltage = 2.7u"V", default_overvoltage = 2.7u"V",
        terminal_capacitance = 2000.0u"pF",
        available = :yes),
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
    sipm_current(row) -> current trace

Convert a photoelectron trace (as `load` returns it in `sipm_trace`: each fired
cell adds the template (1 − e^(−t/τr))·e^(−t/τf) with unit amplitude, whose peak
is somewhat below 1 when τr is not ≪ τf) to the current the SiPM itself
delivers, in µA. Each photoelectron's pulse is scaled to carry
[`sipm_charge_per_pe`](@ref) at `overvoltage`; as there, pass the run's
overvoltage. Given a row of `load(...).sipm_trace`, it uses the row's `model`
and `overvoltage`, so `sipm_current.(data.sipm_trace)` converts every row.

The result is the SiPM's *intrinsic* current. Its pulse shape includes the
microcell recharge but not the slower fall that a load causes, because a fired
cell's recharge current also flows through the load to charge the SiPM's other
cells. [`sipm_readout`](@ref) adds that fall for a resistive load. A circuit
simulation that models the SiPM as a single branch (its cells' combined quench
resistance, R_q/N for N cells, in series with their combined capacitance,
C_cells) takes this current as its source; one that models each cell takes the
avalanches in `load(...).sipm_avalanches` instead.
"""
function sipm_current(trace::AbstractVector, alias::AbstractString; overvoltage = nothing)
    info = sipm_model_info(alias)
    info.factory === :config_file ||
        error("sipm_current: no pulse shape on record for built-in model '$alias'")
    scale = sipm_charge_per_pe(alias; overvoltage) / _sipm_pulse_area(alias)
    return uconvert.(u"μA", trace .* scale)
end

function sipm_current(row::NamedTuple)
    (haskey(row, :model) && haskey(row, :trace)) ||
        error("sipm_current: this row has no `model` (output from before SiPM rows were " *
              "named, with several SiPMs); use sipm_current(trace, alias; overvoltage)")
    ismissing(row.model) &&
        error("sipm_current: SiPM '$(row.sipm_name)' is not on the run's manifest")
    return sipm_current(row.trace, row.model; overvoltage = row.overvoltage)
end

"""
    sipm_readout(current, dt, alias; R_load, C_cells = datasheet capacitance) -> current into the load
    sipm_readout(row; R_load, C_cells = datasheet capacitance) -> current into the load

The current that a readout with input resistance `R_load` receives from SiPM
model `alias`, given the SiPM's intrinsic `current` (sampled every `dt`, as
[`sipm_current`](@ref) returns it). The voltage across the load is the result
times `R_load`.

A fired cell recharges through its quench resistor. With no load, each
photoelectron's pulse falls with the cell recharge time τ_cell, the
`pulse_fall` of [`sipm_summary`](@ref). Through a load, the recharge current
also has to charge the SiPM's other cells through that load, which lengthens
the fall to

    τ_fall = τ_cell + R_load · C_cells,

with `C_cells` the total capacitance of the SiPM's cells. This filter gives every
photoelectron that slower fall while keeping its charge and its rise; in
Laplace terms it is H(s) = (1 + s τ_cell) / (1 + s τ_fall).

`C_cells` defaults to the datasheet terminal capacitance, which is an upper bound on
the cells' capacitance. For the onsemi MicroFC-60035 into the CAEN digitizer's
50 Ω it predicts a 265 ns fall, against the ~220 ns measured on lab panels;
`C_cells = 0.72 * sipm_model_info(alias).terminal_capacitance` reproduces the
measurement.

Given a row of `load(...).sipm_trace`, it converts the row with `sipm_current`
and takes `dt` from the row's `time_bin_width` and `alias` from its `model`.
The filter starts as if the current had held the trace's first value before
the window began, and the pulse's tail past the window's end is cut off: a
slow readout may need a longer window, `run_simulation(...; tracelength)`.

```julia
I50 = sipm_readout(first(data.sipm_trace); R_load = 50u"Ω")   # into a 50 Ω digitizer
```
"""
function sipm_readout(current::AbstractVector, dt::Quantity, alias::AbstractString;
                      R_load::Quantity, C_cells = nothing)
    info = sipm_model_info(alias)
    info.factory === :config_file ||
        error("sipm_readout: no pulse shape on record for built-in model '$alias'")
    C = C_cells === nothing ? info.terminal_capacitance : C_cells
    isnan(C) && error("sipm_readout: no terminal capacitance recorded for '$alias'; pass C_cells")
    τc = _parse_time_ns(_read_property(sipm_properties_path(alias), "voltageTrace-tauFall")) * u"ns"
    τf = uconvert(u"ns", τc + R_load * C)
    direct = τc / τf                            # ns / ns: a plain number
    a = exp(-(uconvert(u"ns", dt) / τf))
    # A fraction τ_cell/τ_fall of the current passes straight through, the rest
    # through a one-pole low-pass with τ_fall: each τ_cell exponential becomes a
    # τ_fall exponential of the same charge. The low-pass update is exact for a
    # current held constant across each sample.
    out = similar(current)
    lp = first(current)
    for k in eachindex(current)
        lp = a * lp + (1 - a) * current[k]
        out[k] = direct * current[k] + (1 - direct) * lp
    end
    return out
end

function sipm_readout(row::NamedTuple; R_load::Quantity, C_cells = nothing)
    haskey(row, :time_bin_width) ||
        error("sipm_readout: this row has no `time_bin_width`; use sipm_readout(current, dt, alias; R_load)")
    return sipm_readout(sipm_current(row), row.time_bin_width, row.model; R_load, C_cells)
end

# ---------------------------------------------------------------------------
#  Browsing the registry: list the models, summarize a `.properties` model
# ---------------------------------------------------------------------------

"""
    list_sipm_models() -> StructArray

One row per alias in [`SIPM_MODELS`](@ref): `alias`, `status` (`:reviewed`,
`:upstream` or `:superseded`, as in [`list_materials`](@ref)), `available`
(still sold, as of `SIPM_AVAILABILITY_CHECKED`), `factory` (`:config_file` for a `.properties` model, `:builtin` for one
hardcoded in g4sipm's C++), `edge_length`, `cell_pitch`, `n_cells`,
`default_overvoltage` (`missing` for built-in models, whose physics ignores
the bias) and `properties_file`. Reviewed models come first. `filter` the result
to narrow it; it stays a table. For what a `.properties` model does at a
given overvoltage, see [`sipm_summary`](@ref).
"""
_missing_if_nan(x) = isnan(x) ? missing : x

function list_sipm_models()
    rank = Dict(:reviewed => 1, :upstream => 2, :superseded => 3)
    aliases = sort(collect(keys(SIPM_MODELS)); by = a -> (get(rank, SIPM_MODELS[a].status, 4), a))
    return StructArray([(alias = a,
                         status = SIPM_MODELS[a].status,
                         available = SIPM_MODELS[a].available,
                         factory = SIPM_MODELS[a].factory,
                         edge_length = SIPM_MODELS[a].edge_length,
                         cell_pitch = uconvert(u"μm", SIPM_MODELS[a].cell_pitch),
                         n_cells = SIPM_MODELS[a].n_cells,
                         default_overvoltage = _missing_if_nan(SIPM_MODELS[a].default_overvoltage),
                         properties_file = SIPM_MODELS[a].properties_file)
                        for a in aliases])
end

# Numeric rows of a g4sipm `tabular` block (`key: tabular`), and the column
# names from its header line ("overVoltage / V" -> "overVoltage").
function _read_tabular(path::AbstractString, key::AbstractString)
    rows = Vector{Vector{Float64}}()
    names = String[]
    intable = false
    for line in eachline(path)
        if startswith(line, key * ":")
            intable = true
            continue
        end
        intable || continue
        fields = split(strip(split(line, '#')[1]))
        if isempty(fields)
            isempty(rows) ? continue : break
        end
        if tryparse(Float64, fields[1]) === nothing                # column header
            names = [String(strip(split(c, '/')[1])) for c in split(strip(line), '\t') if !isempty(strip(c))]
            continue
        end
        push!(rows, parse.(Float64, fields))
    end
    isempty(rows) && error("no '$key' table in $path")
    return rows, names
end

# The two tabulated rows G4SiPM interpolates between at overvoltage `v`, and the
# linear weight of the second: the two nearest overvoltages, extrapolating
# linearly beyond the ends (G4SipmConfigFileModel::interpolate).
function _bracket(ovs::AbstractVector, v)
    length(ovs) == 1 && return 1, 1, 0.0
    order = sortperm(abs.(ovs .- v))
    i, j = minmax(order[1], order[2])
    return i, j, (v - ovs[i]) / (ovs[j] - ovs[i])
end

"""
    SipmSummary

What a `.properties` SiPM model does at one overvoltage, as returned by
[`sipm_summary`](@ref). Fields: `alias`, `name` (the file's), `overvoltage`,
`temperature`, `tabulated_overvoltages`, `dark_rate`, `crosstalk`,
`afterpulse_short`, `afterpulse_long`, `recovery_time` (the intrinsic cell
recharge), `pulse_rise` and `pulse_fall` (the time constants of the single-cell
pulse in `sipm_trace`; intrinsic, with no readout, so `pulse_fall` equals the
recovery time), `pde_450nm`, `pde` (a curve:
`wavelength` and `efficiency` vectors), `gain` and `charge_per_pe` (from the
registry's datasheet gain, see [`sipm_charge_per_pe`](@ref)),
`terminal_capacitance`, and `properties_file` (absolute path; its header says
where each number comes from).
"""
struct SipmSummary
    alias::String
    name::String
    overvoltage::VoltageQ
    temperature::typeof(1.0u"°C")
    tabulated_overvoltages::Vector{VoltageQ}
    dark_rate::typeof(1.0u"MHz")
    crosstalk::typeof(1.0u"percent")
    afterpulse_short::typeof(1.0u"percent")
    afterpulse_long::typeof(1.0u"percent")
    recovery_time::typeof(1.0u"ns")
    pulse_rise::typeof(1.0u"ns")
    pulse_fall::typeof(1.0u"ns")
    pde_450nm::typeof(1.0u"percent")
    pde::@NamedTuple{wavelength::Vector{typeof(1.0u"nm")}, efficiency::Vector{typeof(1.0u"percent")}}
    gain::Float64
    charge_per_pe::typeof(1.0u"pC")
    terminal_capacitance::typeof(1.0u"pF")
    properties_file::String
end

"""
    sipm_summary(alias; overvoltage = nothing) -> SipmSummary

What the `.properties` model `alias` does at `overvoltage` (a voltage, or a
number in volts; default: the model's `default_overvoltage`), read from its file
at the file's own temperature. Like G4SiPM, it interpolates linearly between the
two nearest tabulated overvoltages and extrapolates linearly beyond them; the
REPL display says when a value is extrapolated. See [`SipmSummary`](@ref) for
the fields.
"""
function sipm_summary(alias::AbstractString; overvoltage = nothing,
                      g4sipm_root = default_g4sipm_root())
    info = sipm_model_info(alias)
    path = sipm_properties_path(alias; g4sipm_root)
    v = overvoltage === nothing ? info.default_overvoltage :
        overvoltage isa Quantity ? uconvert(u"V", overvoltage) : Float64(overvoltage) * u"V"
    num(key) = parse(Float64, strip(split(_read_property(path, key), '*')[1]))
    T = num("temperature")

    # operatingParameters rows at the file's temperature, columns looked up by
    # header name as g4sipm does.
    rows, names = _read_tabular(path, "operatingParameters")
    function c(name)
        k = findfirst(==(name), names)
        k === nothing && error("sipm_summary: no '$name' column in $path")
        return k
    end
    ops = sort(filter(r -> r[c("temperature")] == T, rows), by = r -> r[c("overVoltage")])
    isempty(ops) && error("sipm_summary: no operating rows at the file's temperature in $path")
    ovs = [r[c("overVoltage")] for r in ops]
    i, j, w = _bracket(ovs, ustrip(u"V", v))
    col(name) = (1 - w) * ops[i][c(name)] + w * ops[j][c(name)]

    # PDE: each row's entry has its own curve; interpolate the two the same way.
    pde_rows, _ = _read_tabular(path, "photonDetectionEfficiency")
    curve(e) = let rs = sort(filter(r -> Int(r[1]) == e, pde_rows), by = r -> r[2])
        ([r[2] for r in rs], [r[3] for r in rs])
    end
    λi, ϵi = curve(Int(ops[i][c("entry")]))
    λj, ϵj = curve(Int(ops[j][c("entry")]))
    λ = sort(unique(vcat(λi, λj)))
    at(xs, ys, x) = x <= xs[1] ? ys[1] : x >= xs[end] ? ys[end] :
        (k = searchsortedlast(xs, x); ys[k] + (ys[k+1] - ys[k]) * (x - xs[k]) / (xs[k+1] - xs[k]))
    ϵ = [(1 - w) * at(λi, ϵi, x) + w * at(λj, ϵj, x) for x in λ]

    return SipmSummary(String(alias), String(_read_property(path, "name")), v,
                       T * u"°C", ovs .* u"V",
                       uconvert(u"MHz", col("thermalNoiseRate") * u"Hz"),
                       col("crossTalkProbability") * u"percent",
                       col("afterPulseProbShort") * u"percent",
                       col("afterPulseProbLong") * u"percent",
                       col("recoveryTime") * u"ns",
                       _parse_time_ns(_read_property(path, "voltageTrace-tauRise")) * u"ns",
                       _parse_time_ns(_read_property(path, "voltageTrace-tauFall")) * u"ns",
                       at(λ, ϵ, 450.0) * u"percent",
                       (wavelength = λ .* u"nm", efficiency = ϵ .* u"percent"),
                       info.gain * ustrip(u"V", v) / ustrip(u"V", info.gain_overvoltage),
                       sipm_charge_per_pe(alias; overvoltage = v),
                       info.terminal_capacitance, path)
end
