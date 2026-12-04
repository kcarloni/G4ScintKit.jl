# load.jl
#
# Public `load(outdir)` for reading the C++ side's HDF5 output. The on-disk
# hierarchy is:
#
#   <outdir>/Data/*.h5
#     └── g4run_<RunId>/
#          ├── input/
#          ├── particle_hits/
#          ├── optical_photons/
#          ├── sipm_hits/
#          ├── sipm_counts/
#          ├── sipm_photons/        (only with --writesipmphotons)
#          ├── sipm_digi_summary/
#          ├── sipm_trace/
#          └── sipm_avalanches/  (only with --writesipmavalanches)
#
# A single call to `load` walks every .h5 file, every g4run_* group, and
# concatenates rows. Unit suffixes on column names are stripped and the
# corresponding `Unitful` units attached (see columns.jl).
#
# Each file records its layout in the root attribute `format_version` (absent =
# version 1). This file reads the current version; legacy.jl reads older ones,
# reached only through `version == 1` branches here.

"""Group names `load` returns, one per group the C++ HDF5 writer emits (see
g4scintkit/src/DataProcessing/HDF5Writer.cc). Anything appearing here can be
passed to `load(...; groups=...)`."""
const ALL_GROUPS = (:input, :particle_hits, :optical_photons,
                    :sipm_hits, :sipm_counts, :sipm_photons,
                    :sipm_digi_summary, :sipm_trace, :sipm_avalanches)

"""What set off a G4SiPM cell avalanche, by the integer the C++ writes in
`sipm_avalanches/cause` (G4SiPM's `G4SipmDigiType`); `load` replaces the
integer with the symbol. 0 is G4SiPM's undefined value, never written in
practice."""
const SIPM_AVALANCHE_CAUSES = (:photon, :thermal, :crosstalk, :afterpulse)

_avalanche_cause(c::Integer) =
    1 <= c <= length(SIPM_AVALANCHE_CAUSES) ? SIPM_AVALANCHE_CAUSES[c] : :undefined

"""
    OUTPUT_FORMAT_VERSION

The newest output layout `load` reads, matching the `format_version` attribute
the C++ writes on every HDF5 file (`HDF5Writer::kOutputFormatVersion`). `load`
also reads version 1, output written before the attribute existed (2026-12).
"""
const OUTPUT_FORMAT_VERSION = 2

# Layout version of one open file: its `format_version` attribute, or 1.
_format_version(f::HDF5.File) =
    haskey(HDF5.attrs(f), "format_version") ? Int(HDF5.attrs(f)["format_version"]) : 1

# The one layout version shared by `files`.
function _format_version(files::AbstractVector{<:AbstractString})
    versions = unique(h5open(_format_version, file, "r") for file in files)
    length(versions) == 1 ||
        error("load: these files mix output format versions $(sort(versions)); load them separately")
    v = only(versions)
    v <= OUTPUT_FORMAT_VERSION ||
        error("load: output format version $v is newer than this G4ScintKit.jl reads " *
              "($OUTPUT_FORMAT_VERSION); update G4ScintKit.jl")
    return v
end

"""
    SimulationOutput

Container returned by [`load`](@ref). Wraps a NamedTuple of per-group
StructArrays so the REPL display stays compact for real-size runs while
keeping `data.input`, `iterate`, etc. ergonomic.
"""
struct SimulationOutput
    groups::NamedTuple
end

Base.getproperty(o::SimulationOutput, s::Symbol) =
    s === :groups ? getfield(o, :groups) : getfield(getfield(o, :groups), s)
Base.propertynames(o::SimulationOutput) = propertynames(getfield(o, :groups))
Base.keys(o::SimulationOutput)          = propertynames(getfield(o, :groups))
Base.values(o::SimulationOutput)        = values(getfield(o, :groups))
Base.length(o::SimulationOutput)        = length(getfield(o, :groups))
Base.iterate(o::SimulationOutput, s...) = iterate(pairs(getfield(o, :groups)), s...)
Base.haskey(o::SimulationOutput, k::Symbol) = haskey(getfield(o, :groups), k)
Base.getindex(o::SimulationOutput, k::Symbol) = getfield(getfield(o, :groups), k)

function Base.show(io::IO, ::MIME"text/plain", o::SimulationOutput)
    ks = propertynames(o)
    println(io, "SimulationOutput with $(length(ks)) group", length(ks) == 1 ? "" : "s", ":")
    namew = isempty(ks) ? 0 : maximum(length ∘ string, ks)
    for k in ks
        sa = getproperty(o, k)
        ncols = length(propertynames(sa))
        println(io, "  ", rpad(string(k), namew + 2),
                lpad(string(length(sa)), 7), " rows × ",
                lpad(string(ncols), 2), " cols")
    end
end

# Resolve a path argument to a list of .h5 files. Accepts either an outdir
# (looks in <outdir>/Data/*.h5) or a single .h5 file.
function _resolve_files(path::AbstractString)
    if isfile(path)
        endswith(path, ".h5") || error("load: $path is not an .h5 file")
        return [path]
    elseif isdir(path)
        datadir = isdir(joinpath(path, "Data")) ? joinpath(path, "Data") : path
        files = sort(filter(f -> endswith(f, ".h5"),
                           readdir(datadir; join=true)))
        isempty(files) && error("load: no .h5 files found under $datadir")
        return files
    else
        error("load: path does not exist: $path")
    end
end

# Extract the integer RunId from a "g4run_<N>" group name. Errors on unexpected
# group names so we don't silently mis-parse.
function _parse_run_id(name::AbstractString)
    m = match(r"^g4run_(\d+)$", name)
    m === nothing && error("load: unexpected run group name: $name")
    parse(Int, m.captures[1])
end

# List the "g4run_*" group names in an open HDF5 file, in numeric run-id order.
function _run_groups(f::HDF5.File)
    names = filter(n -> startswith(n, "g4run_"), keys(f))
    sort!(names; by=_parse_run_id)
    names
end

# Per-event waveform columns arrive as an (n_samples x n_events) matrix while
# every sibling column is a length-n_events vector. StructArray requires all
# components to share a shape, so split the matrix into one vector per event.
# Copies, not views: StructArrayTables treats a column of SubArrays (a struct
# type) as a nested table and fails to return it. Only sipm_trace/trace
# is shaped this way today, but the check is on the shape rather than the name,
# so a future waveform column needs no change here.
function _split_matrix_columns(nt::NamedTuple)
    any(v -> v isa AbstractMatrix, values(nt)) || return nt
    vecs = Iterators.filter(v -> v isa AbstractVector, values(nt))
    isempty(collect(Iterators.take(vecs, 1))) &&
        error("load: group has a matrix column but no vector column to give " *
              "the event count")
    n = length(first(vecs))
    return map(nt) do v
        v isa AbstractMatrix || return v
        size(v, 2) == n || error(
            "load: waveform column has $(size(v, 2)) columns but the group " *
            "has $n events; expected (n_samples x n_events)")
        return [v[:, i] for i in 1:n]
    end
end

# Build the cleaned StructArray for HDF5 group `skey` under one run, adding a
# `run_id` column. Returns `nothing` if the group is absent in this run.
function _read_one_run_group(run_g::HDF5.Group, skey::AbstractString, run_id::Int)
    haskey(run_g, skey) || return nothing
    raw = _group_to_namedtuple(run_g[skey])
    cleaned = _split_matrix_columns(_clean_columns(raw))
    n = length(first(values(cleaned)))
    sa = StructArray(merge(cleaned, (run_id = fill(run_id, n),)))
    return sa
end

# Vertically concat a sequence of StructArrays sharing a schema. Empty
# fallback returns `nothing` to signal "no data anywhere".
function _vcat_sas(sas::Vector)
    isempty(sas) && return nothing
    out = copy(sas[1])
    for i in 2:length(sas)
        append!(out, sas[i])
    end
    return out
end


# ---------------------------------------------------------------------------
#  SiPM traces: which SiPM, model and overvoltage each row belongs to
# ---------------------------------------------------------------------------
#
# The C++ writes each g4sipm SiPM's trace in photoelectrons, baseline-subtracted,
# labeled with the SiPM's manifest name. The model and overvoltage are not in
# the HDF5, but RunSimulation.cc dumps the manifest it actually built from to
# <Data>/geometry.manifest on every run, so its SIPM lines are the authority.

# The g4sipm SiPMs on the SIPM lines of the manifest the C++ dumped beside the
# data (none if it is missing): name, model alias and overvoltage in volts (NaN
# = the model's default). A line with only a `model_file=` maps to the registry
# alias with that properties_file, or to the file path itself (an unknown alias)
# when none matches. A SIPM line with neither is a GODDeSS photon detector,
# which produces no g4sipm data.
const _ManifestSipm = @NamedTuple{name::String, model::String, overvoltage::Float64}

function _manifest_beside(path::AbstractString)
    dir = if isfile(path)
        dirname(path)
    elseif isdir(path)
        isdir(joinpath(path, "Data")) ? joinpath(path, "Data") : path
    else
        return nothing
    end
    mf = joinpath(dir, "geometry.manifest")
    return isfile(mf) ? mf : nothing
end

function _manifest_g4sipms(manifest::AbstractString)
    out = _ManifestSipm[]
    field(line, key) = (m = match(Regex("(?:^|\\s)$key=(\\S+)"), line);
                        m === nothing ? nothing : String(m.captures[1]))
    for line in eachline(manifest)
        startswith(line, "SIPM") || continue
        model, file = field(line, "model"), field(line, "model_file")
        model === nothing && file === nothing && continue
        if model === nothing
            alias = findfirst(i -> i.properties_file == file, SIPM_MODELS)
            model = alias === nothing ? file : alias
        end
        ov = field(line, "overvoltage")
        push!(out, (name = something(field(line, "name"), ""), model = model,
                    overvoltage = ov === nothing ? NaN : parse(Float64, ov)))
    end
    return out
end

_manifest_g4sipms_beside(path::AbstractString) =
    (mf = _manifest_beside(path); mf === nothing ? _ManifestSipm[] : _manifest_g4sipms(mf))

# The overvoltage a SiPM ran at: the manifest's, else its model's default bias;
# `missing` for a built-in or unknown model, whose physics ignores the bias.
function _run_overvoltage(model::AbstractString, ov::Float64)
    info = get(SIPM_MODELS, model, nothing)
    (info === nothing || info.factory !== :config_file) && return missing
    return isnan(ov) ? info.default_overvoltage : ov * u"V"
end

# sipm_trace or sipm_avalanches columns `cols` (with `sipm_name`) with each
# row's `model` and `overvoltage` added after `sipm_name`.
function _with_model_columns(cols::NamedTuple, sipms)
    byname = Dict(s.name => s for s in sipms)
    model = [haskey(byname, n) ? byname[n].model : missing for n in cols.sipm_name]
    overvoltage = [haskey(byname, n) ? _run_overvoltage(byname[n].model, byname[n].overvoltage) :
                   missing for n in cols.sipm_name]
    front = (event_id = cols.event_id, sipm_name = cols.sipm_name,
             model = model, overvoltage = overvoltage)
    return StructArray(merge(front, cols))
end

_columns(sa) = NamedTuple(k => getproperty(sa, k) for k in propertynames(sa))

"""
    load(path; groups = ALL_GROUPS) -> SimulationOutput

Read the HDF5 output produced by `run_simulation` / `g4scint`. The returned
[`SimulationOutput`](@ref) supports dot-access (`data.input`),
indexing (`data[:input]`), `haskey`, `keys`/`values`, and iteration over
`(group_name, struct_array)` pairs.

`path` may be either an output directory (in which case `<path>/Data/*.h5`
is read; bare `*.h5` is also accepted if `Data/` is absent) or a single
`.h5` file. Rows are concatenated across files and across `g4run_*` groups
within each file; a synthesized `run_id::Int` column identifies the source
run. The HDF5 column `g4event_id` is renamed to `event_id`.

Numeric columns whose HDF5 name ends in a unit suffix (`_mm`, `_MeV`,
`_ns`, `_V`, …) have the suffix stripped and the corresponding `Unitful`
unit attached. Suffix-less columns (ints, dimensionless doubles) pass
through unchanged.

`sipm_hits`, `sipm_digi_summary` and `sipm_trace` have one row per event and
SiPM, named by `sipm_name` (the manifest's SIPM `name=`). `sipm_trace.trace` is
in photoelectrons, baseline-subtracted: one fully recharged cell's pulse peaks
near 1. Each `sipm_trace` row also gets the SiPM's `model` and `overvoltage`,
read from the `geometry.manifest` the C++ writes beside the data (`overvoltage`
is the model's default bias when the manifest sets none, and `missing` for a
built-in model), so `sipm_current.(data.sipm_trace)` gives every row's current;
see [`sipm_current`](@ref). The trace has no readout in it; [`sipm_readout`](@ref)
adds the slower fall that a load causes.

`sipm_avalanches` (with `--writesipmavalanches`) has one row per cell
avalanche that contributes to a trace: those inside the trace window, and those
up to 5 pulse fall times before the window starts. These avalanches are the
sources the trace is built from, for a circuit model of the SiPM's individual
cells to take in place of the trace. A row's `weight` is the avalanche's charge
in units of one fully recharged cell's, and its `cause` is one of
[`SIPM_AVALANCHE_CAUSES`](@ref). The rows get `model` and `overvoltage` as
`sipm_trace` rows do, so an avalanche's charge is
`row.weight * sipm_charge_per_pe(row.model; overvoltage = row.overvoltage)`.

Output written before 2026-12 (format version 1, see
[`OUTPUT_FORMAT_VERSION`](@ref)) still loads. Its trace is in photoelectrons for
`.properties` models but in volts for most built-in ones, and its rows are
labeled with a SiPM only when the run had a single g4sipm SiPM. The files under
`path` must share one format version.

`groups` selects which subgroups to read; defaults to all known names
(see `ALL_GROUPS`). Groups that don't appear in any run are simply omitted
from the returned `SimulationOutput` — test with `haskey(data, :name)`.

```julia
data = load("output/B3_test")
data.input.init_kinetic_energy             # Vector{Quantity{Float64, …, u"MeV"}}
data.particle_hits.event_id                # Vector{Int}
data.sipm_counts.n_absorbed                # photons absorbed, one row per (event, SiPM)
data.sipm_photons.wavelength               # one row per absorbed photon (--writesipmphotons), u"nm"
data.sipm_trace.trace                      # Vector{Vector{Float64}}, photoelectrons
data.sipm_avalanches.cause              # :photon, :thermal, … (--writesipmavalanches)
```
"""
function load(path::AbstractString; groups = ALL_GROUPS)
    _check_v1_group_names(groups)
    files = _resolve_files(path)
    version = _format_version(files)
    hdf5_group(g) = version == 1 ? _v1_hdf5_group(g) : String(g)

    # accumulator: gname => Vector{StructArray}
    bins = Dict{Symbol, Vector{Any}}(g => [] for g in groups)

    for file in files
        h5open(file, "r") do f
            for run_name in _run_groups(f)
                run_id = _parse_run_id(run_name)
                run_g  = f[run_name]
                for g in groups
                    sa = _read_one_run_group(run_g, hdf5_group(g), run_id)
                    sa === nothing || push!(bins[g], sa)
                end
            end
        end
    end

    # Build the final NamedTuple: only groups that produced ≥1 row are
    # included. Use `haskey(data, :group)` to test presence.
    pairs = Pair{Symbol, Any}[]
    for g in groups
        v = _vcat_sas(bins[g])
        v === nothing && continue
        if g === :sipm_trace
            sipms = _manifest_g4sipms_beside(path)
            v = version == 1 ? _v1_sipm_trace(v, sipms) : _with_model_columns(_columns(v), sipms)
        elseif g === :sipm_avalanches
            cols = _columns(v)
            cols = merge(cols, (cause = _avalanche_cause.(cols.cause),))
            v = _with_model_columns(cols, _manifest_g4sipms_beside(path))
        end
        push!(pairs, g => v)
    end
    SimulationOutput(NamedTuple{Tuple(first.(pairs))}(Tuple(last.(pairs))))
end

"""
    available_groups(path) -> Vector{Symbol}

Return the union of `g4run_*` subgroup names present anywhere under `path`
(an outdir or a single .h5 file). Useful for discovering what's in a file
whose schema you don't know up front.
"""
function available_groups(path::AbstractString)
    files = _resolve_files(path)
    found = Set{Symbol}()
    for file in files
        h5open(file, "r") do f
            version = _format_version(f)
            for run_name in _run_groups(f)
                for k in keys(f[run_name])
                    push!(found, version == 1 ? _v1_load_group(k) : Symbol(k))
                end
            end
        end
    end
    sort!(collect(found))
end
