# legacy.jl
#
# Reading output format version 1: everything g4scint wrote before 2026-12-04
# (G4ScintKit v0.1), which carries no `format_version` attribute. Version 2
# renamed the trace group sipm_voltage_trace -> sipm_trace (column voltages_V ->
# trace), wrote every trace in photoelectrons, and labeled every SiPM row with
# sipm_name.
#
# Everything version-1-specific lives in this file, and load.jl reaches it only
# through `version == 1` branches and `_check_v1_group_names`. To drop version 1:
# delete this file and its include, delete those call sites (grep `_v1_`), and
# make `_format_version` reject version 1, naming G4ScintKit.jl v0.2 as the last
# release that reads it.

# Group names version 1 used, keyed by the name `load` gives them.
const _V1_GROUP_NAMES = Dict(:sipm_trace => "sipm_voltage_trace")

_v1_hdf5_group(g::Symbol) = get(_V1_GROUP_NAMES, g, String(g))
_v1_load_group(k::AbstractString) = something(findfirst(==(k), _V1_GROUP_NAMES), Symbol(k))

function _check_v1_group_names(groups)
    for (g, old) in _V1_GROUP_NAMES
        Symbol(old) in groups && error("load: the group :$old is now called :$g")
    end
end

# Version 1 stored the trace as `voltages_V`, divided by CLHEP::volt. Most
# built-in g4sipm models share G4SipmGenericVoltageTraceModel, whose amplitude,
# baseline and noise are real voltages (50 mV / 25 mV / 1 mV), so their traces
# came out in volts. The S12573s (their own nested VoltageTraceModel, amplitude
# 1.0, v0 0.0) and the .properties models (`voltageTrace-amplitude: 1`) are
# normalised to one fired cell with no voltage scale, so dividing by
# CLHEP::volt inflated them by 1e6: the stored value is exactly photoelectrons
# × 1e6.
const _V1_PE_PER_STORED_UNIT = 1e-6
const _V1_PHOTOELECTRON_BUILTINS = ("hamamatsu-s12573-100c", "hamamatsu-s12573-100x")

function _v1_trace_units(alias::AbstractString)
    info = get(SIPM_MODELS, alias, nothing)
    info === nothing && return :unknown
    info.factory === :config_file || alias in _V1_PHOTOELECTRON_BUILTINS ?
        :photoelectron : :volt
end

# The stored traces in their real unit: volts, photoelectrons, or (when the run's
# SiPMs disagree or are unknown) bare numbers, with a warning, rather than a guess.
function _v1_trace(voltages, sipms)
    units = unique(_v1_trace_units(s.model) for s in sipms)
    unit = length(units) == 1 ? only(units) : isempty(units) ? :unknown : :mixed
    unit === :volt && return voltages
    bare = [ustrip.(u"V", t) for t in voltages]
    unit === :photoelectron && return [t .* _V1_PE_PER_STORED_UNIT for t in bare]
    @warn "load: could not determine the SiPM model for this output ($(unit)), so " *
          "the trace unit is unknown; returning `trace` as stored, without a unit."
    return bare
end

# A version-1 sipm_voltage_trace as a current sipm_trace: `voltages` becomes
# `trace` in its real unit. The rows do not say which SiPM they belong to; with
# one g4sipm SiPM they can only be that one, and they get its sipm_name, model
# and overvoltage.
function _v1_sipm_trace(sa, sipms)
    cols = _columns(sa)
    cols = NamedTuple(k === :voltages ? (:trace => _v1_trace(cols.voltages, sipms)) :
                      (k => cols[k]) for k in keys(cols))
    if length(sipms) != 1
        @warn "load: this output predates per-SiPM trace rows and its run had " *
              "$(length(sipms)) g4sipm SiPMs, so sipm_trace rows carry no " *
              "sipm_name, model or overvoltage."
        return StructArray(cols)
    end
    cols = merge((event_id = cols.event_id,
                  sipm_name = fill(only(sipms).name, length(cols.event_id))), cols)
    return _with_model_columns(cols, sipms)
end
