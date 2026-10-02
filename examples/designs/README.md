# Bundled designs

Each file defines one `DetectorSpec` and its `build_manifest`. The file number
is two digits: the first is the group (1 = a SiPM reads the scintillator
directly, 2 = WLS-fibre readout), the second orders the files within it from
simplest to most complex. The numbering lives on the files only; the spec
structs keep descriptive names.

| File | Spec | What it shows | Manifest it generates |
|---|---|---|---|
| `11_block.jl` | `BlockSpec` | a box tile read directly by one SiPM on an end face | `block_short_end.manifest` |
| `12_ring.jl` | `RingSpec` | a ring tile (`shape = :ring`) with SiPMs on flats in its rim | `ring_4sipm.manifest` |
| `21_single_bar.jl` | `SingleBarSpec` | one bar, two routed fibres meeting at a shared SiPM | `single_bar.manifest`, `single_bar_g4sipm.manifest` |
| `22_multi_bar.jl` | `MultiBarSpec` | four bars, fibres looped at the back, one bundled SiPM | `multi_bar.manifest` |

The manifests are in `g4scintkit/examples/`; regenerate them with
`julia --project=G4ScintKit.jl g4scintkit/examples/generate_examples.jl`.
