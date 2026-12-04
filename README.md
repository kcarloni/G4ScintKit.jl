# G4ScintKit.jl

The Julia front-end of [G4ScintKit](https://github.com/kcarloni/G4ScintKit), a
Geant4 toolkit for plastic-scintillator detectors read out by
wavelength-shifting fibres and SiPMs. The Geant4 application, `g4scint`, builds
whatever geometry a *manifest* file describes. This package writes those
manifests from high-level detector designs, runs `g4scint` on them, and reads
its HDF5 output back.

It does not replace the C++ path — it *generates* the manifests that path
consumes, and adds some quality-of-life improvements for detector designers:

- **Detector specifications.** A `DetectorSpec` describes a design in physical,
  unitful terms (bar dimensions, materials, fibre choices) and
  `build_manifest(spec)` turns it into a manifest.
- **Fibre routing.** Looping a fibre around a bar end means solving for bend
  angles and axes; `route_fiber` / `add_fiber_path!` do that arithmetic.
- **Pre-flight geometry checks.** `check_geometry` looks for fibre-fibre
  clashes and scintillator overlaps. Neither stops Geant4, so these would
  otherwise surface only as wrong light propagation or mis-attributed energy
  deposits in a run that looks perfectly healthy. Geant4's own overlap search
  skips fibres altogether, so for fibre clashes there is no downstream check at
  all.
- **Reading output.** `load` reads a run's HDF5 output into tables with units
  attached.

This package lives inside the G4ScintKit repository as a submodule, and the
examples below run from that repository's root. Build `g4scint` first, following
the [G4ScintKit README](https://github.com/kcarloni/G4ScintKit#setup).

## Setup

The package has its own project, which needs instantiating once:

```bash
julia --project=G4ScintKit.jl -e 'using Pkg; Pkg.instantiate()'
```

Two of its dependencies (`AstroParticleUnits.jl`, `StructArrayTables.jl`) are
unregistered and resolved by git URL, so this step needs network access the
first time.

## Running a design

[`examples/example.jl`](examples/example.jl) is a runnable script covering the
whole cycle. The essentials:

```julia
using Pkg; Pkg.activate("G4ScintKit.jl")
using AstroParticleUnits
using G4ScintKit

# one bar, two fibres meeting at a shared SiPM
include("G4ScintKit.jl/examples/designs/21_single_bar.jl")
spec = SingleBarSpec()

manifest = build_manifest(spec)     # the same text file the C++ side reads
check_geometry(manifest)            # throws on fibre clashes / scint overlaps
fiber_lengths(manifest)             # design quantities, without simulating

# (a) Open the visualizer (output goes to output/visu, wiped each call)
run_visu(spec)

# (b) Batch run, writing HDF5 + log.txt + run_info.txt under outdir
outdir = run_simulation(spec;
    outdir      = "output/single_bar_test",
    nevents     = 10,
    injparticle = "mu-",
    injenergy   = 3u"GeV",
    trackphotons = false,
)
```

Keyword arguments beyond `outdir` are forwarded to `run.sh` as `--key=value`
pairs, so anything in the [flag
table](https://github.com/kcarloni/G4ScintKit#running) works here too. Pass
physical quantities as Unitful values — `injenergy = 3u"GeV"`, not a string —
and they are converted to Geant4-internal units for you.

`run_simulation` and `run_visu` both accept a `DetectorSpec`, a
`GeometryManifest`, or a path to an existing manifest file, so you can also use
them to run a hand-written manifest.

## Designing detectors

### Detector specifications

A **spec** is a small keyword-constructible struct that holds the physical
parameters of one detector design — bar dimensions, casing thicknesses, and
which materials to use. It subtypes `DetectorSpec`, and each design pairs its
struct with a `build_manifest` method that turns those parameters into actual
placements. The spec is the design's dial panel; `build_manifest` is the design.

`SingleBarSpec` and `MultiBarSpec` (in [`examples/designs/`](examples/designs/))
both expose the same knobs:

| Field | Default | Meaning |
|---|---|---|
| `scint_width` | `4.95u"cm"` | bar cross-section width |
| `scint_thickness` | `0.95u"cm"` | bar thickness |
| `scint_length` | `1.875u"m"` | bar length |
| `aluminum_thickness` | `0.0u"mm"` | aluminum casing; `0` disables it |
| `lead_thickness` | `0.0u"mm"` | lead sheet; `0` disables it |
| `fiber_diameter` | `nothing` | fibre diameter; `nothing` uses the size in the `wls_material` file |
| `sipm_model` | `""` | a SiPM model from `list_sipm_models()`; `""` is an ideal photodetector sized to the fibre bundle |
| `scint_material` | `"fermilab"` | scintillator, from `list_materials(:scint)` |
| `wrap_material` | `"tio2"` | wrapping, from `list_materials(:wrap)` |
| `wls_material` | `"y11-300-r1"` | WLS fibre, from `list_materials(:wls)` |
| `cement_material` | `"air1mm"` | fibre–SiPM coupling, from `list_materials(:cement)` |

So a variation on an existing design can be achieved with just keyword
arguments:

```julia
# a thicker bar, wrapped in Teflon instead of TiO2, with the lead sheet on
spec = SingleBarSpec(;
    scint_thickness = 2u"cm",
    wrap_material   = "teflon",
    lead_thickness  = 5u"mm",
)
manifest = check_geometry(build_manifest(spec))
```

Two more bundled designs have no fibres -- their SiPMs are directly optically
coupled to the scintillator tile. These designs both use EJ-200 (`ej200`)
wrapped in Tyvek, a 6 mm SiPM (`sipm_edge`) and a 0.25 mm coupling
(`coupling_width`):

| Design | Knobs (defaults) |
|---|---|
| `RingSpec` (`12_ring.jl`) | ring tile in the x–z plane: `rmin = 10cm`, `rmax = 20cm`, `thickness = 1cm`; `n_sipm = 4` (or `1`) SiPMs on flats `flat_width = 8mm` wide, 90° apart |
| `BlockSpec` (`11_block.jl`) | block `length = 20cm` (z) × `width = 10cm` (x) × `thickness = 1cm` (y); one SiPM on the `sipm_end = :short` (+z), `:long` (+x) or `:top` (+y) face |

The ring sits at y = 0 with its axis along y, so the default beam at x = 0 goes
through its hole: aim at the ring with
`injpos = (150u"mm", 200u"mm", 0u"mm")`.

### Choosing materials and SiPMs

`list_materials()` and `list_sipm_models()` return everything a design can use
as a table, which `filter` narrows. Their `status` column says how far to trust
a file's numbers (`:reviewed` in this fork, `:upstream` inherited from GODDeSS
or G4SiPM without review, or `:superseded`), and `available` says whether the
product is still sold.

```julia
filter(m -> m.status === :reviewed, list_materials(:wls))
filter(m -> m.available === :yes, list_sipm_models())
sipm_summary("hamamatsu-s13360-6025pe"; overvoltage = 3u"V")   # PDE, gain, noise at 3 V
```

A SiPM model read from a `.properties` file can run at any overvoltage:
`run_simulation(spec; overvoltage = 3u"V", ...)` sets it for every such SiPM in
the design, and `add_sipm!(...; overvoltage)` sets it for one.

### Defining a new design

The bundled designs are meant to be starting points — copy the one closest
to what you want into your own file and edit it. `21_single_bar.jl` is the
simpler fibre design (one bar, two fibres, a shared SiPM); `22_multi_bar.jl` is
the more instructive (four bars, looped routing at the back, a bundled SiPM at
the front). `11_block.jl` and `12_ring.jl` show a SiPM reading a scintillator
directly; `12_ring.jl` also shows a ring tile,
`add_scint!(b; name, shape = :ring, rmin = …, rmax = …, thickness = …)`.

Note that anything *not* in the tables above lives inside `build_manifest`
rather than the spec. The multi-bar design's bar count, for instance, is a local
`num_bars = 4` — so going from four bars to six means editing the design file.
This is the line between "a variation on this design" and "a new design".

When writing a new design, use the `add_*!` helpers, which do the geometry
arithmetic that is easy to get wrong by hand. For example, `add_scint_row!` lays
out and spaces a row of bars, `add_fiber_path!` and `route_fiber` solve for bend
angles and axes, and `add_inline_sipm!` derives the whole coupling geometry
(`face_dir`, `rel_pos`, `coupling_normal`, `coupling_pos`) from a fibre
endpoint. Add placements in construction order, as the ordering rule in the
[manifest
format](https://github.com/kcarloni/G4ScintKit/blob/main/docs/manifest_format.md)
requires, then `to_manifest(b)` validates and emits.

Finally, `write_manifest(path, manifest)` gives you a portable file you can
commit and hand to someone with no Julia installed.

## Reading output

`load` reads a run's output directory into one table per HDF5 group:

```julia
julia> out = load(outdir)
SimulationOutput with 5 groups:
  input                 10 rows × 11 cols
  particle_hits         10 rows ×  6 cols
  optical_photons       10 rows × 11 cols
  sipm_hits             10 rows ×  7 cols
  sipm_counts           10 rows ×  4 cols
```

The [output
format](https://github.com/kcarloni/G4ScintKit/blob/main/docs/output.md) says
what each group and column means. On top of the raw format, `load`:

- reads every `.h5` file under `outdir/Data/` and every Geant4 run in each,
  concatenating their rows and adding a `run_id` column;
- renames `g4event_id` to `event_id`;
- strips the unit suffix from column names and attaches the unit instead, so
  `out.particle_hits.edep` is in MeV;
- gives each `sipm_trace` row the SiPM's `model` and `overvoltage`, read from
  the manifest the run used, so `sipm_current.(out.sipm_trace)` converts every
  trace to current without further input;
- still reads output written before the current format version.

A trace is the SiPM's own output, with no readout in it. To compare it with a
measured waveform, `sipm_readout(row; R_load = 50u"Ω")` gives the current a
50 Ω readout receives, including the slower fall that the load causes.
`run_simulation(...; writesipmavalanches = true)` also writes the cell
avalanches behind each trace to `sipm_avalanches`, for a circuit model of the
SiPM's individual cells to take in place of the trace.

`load(outdir; groups = (:sipm_counts, :sipm_trace))` reads only the named
groups.

## Troubleshooting

- **`Package AstroParticleUnits ... is required but does not seem to be
  installed`** — the environment has not been instantiated:
  `julia --project=G4ScintKit.jl -e 'using Pkg; Pkg.instantiate()'`.
