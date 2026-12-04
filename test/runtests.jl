# G4ScintKit.jl smoke tests. Verifies the kit's generic primitives plus a
# determinism check on the bundled example designs (../examples/designs/),
# which exercises the full manifest-building + serialization pipeline.
# Downstream design-specific coverage (knob sweeps, physics sanity) lives in
# the consuming package.

using G4ScintKit
using Test
using LinearAlgebra: norm, normalize
using StaticArrays: SVector, SMatrix
using AstroParticleUnits

using G4ScintKit: _fiber_polyline
using G4ScintKit: OBB, point_in_obb, segment_obb_interval, fillet_corner

# A minimal DetectorSpec just for exercising ManifestBuilder / ResolvedMaterials
# without depending on any concrete detector design.
Base.@kwdef struct _SmokeSpec <: DetectorSpec
    goddess_root::String   = default_goddess_root()
    scint_material::String = "fermilab"
    wrap_material::String  = "tio2"
    wls_material::String   = "y11-300-r1"
    cement_material::String = "air1mm"
end

@testset "G4ScintKit" begin

@testset "module loads / key exports present" begin
    for name in (:GeometryManifest, :ManifestBuilder, :DetectorSpec,
                 :build_manifest, :write_manifest, :route_fiber, :route_path,
                 :G4Coordinate, :G4Vector, :G4Direction, :Transform,
                 :fiber_clashes, :scint_overlaps, :check_geometry)
        @test isdefined(G4ScintKit, name)
    end
end

@testset "ManifestBuilder — minimal hand-built detector" begin
    b = ManifestBuilder(_SmokeSpec())
    s  = add_scint!(b; name="s", dims=(50.0, 10.0, 1000.0))
    f  = add_fiber_straight!(b; name="f", mother="s",
            start=G4Coordinate((0.0, 0.0, 500.0),  "s"),
            stop =G4Coordinate((0.0, 0.0,-500.0),  "s"),
            glued=true, end_reflectivity=1.0)
    w  = add_wrapping!(b; scint="s")
    sp = add_sipm!(b; name="sp", fiber="f", face_dir=(0.0, 0.0,-1.0),
            rel_pos=G4Coordinate((0.0,0.0,520.0), "world"), edge_length=2.0,
            coupling_normal=(0.0,0.0,-1.0),
            coupling_pos=G4Coordinate((0.0,0.0,0.0), "f"),
            coupling_width=0.25)

    m = to_manifest(b; setup_label="smoke")
    @test m isa GeometryManifest
    @test m.setup_label == "smoke"
    @test [typeof(p) for p in m.placements] ==
          [ScintEntry, FiberEntry, WrapEntry, SipmEntry]
end

@testset "fiber_router — collinear, pure left turn" begin
    zn = (0.0, 0.0, 1.0)

    segs = route_fiber(G4DirectedPoint((0.,0,0),(1.,0,0)),
                       G4DirectedPoint((100.,0,0),(1.,0,0));
                       min_radius=30.0, plane_normal=zn)
    @test length(segs) == 1
    @test segs[1].kind === STRAIGHT
    @test norm(segs[1].stop - segs[1].start) ≈ 100.0

    # (0,0)+x -> (50,50)+y : 90° left arc of radius 50
    segs = route_fiber(G4DirectedPoint((0.,0,0),(1.,0,0)),
                       G4DirectedPoint((50.,50,0),(0.,1,0));
                       min_radius=50.0, plane_normal=zn)
    @test length(segs) == 1 && segs[1].kind === BENT
    @test segs[1].bend_angle ≈ π/2
    @test segs[1].bend_axis ≈ SVector(0.0, 0.0, 1.0)
end

@testset "fiber_clashes / scint_overlaps detect bad geometry" begin
    crossing = GeometryManifest(placements=PlacementEntry[
        FiberEntry(name="A", kind="straight", mother="world",
                   start=(0.0,0.0,-100.0), stop=(0.0,0.0,100.0),
                   material_file="x", loop_id=-1),
        FiberEntry(name="B", kind="straight", mother="world",
                   start=(-100.0,0.0,0.0), stop=(100.0,0.0,0.0),
                   material_file="x", loop_id=-1)])
    @test length(fiber_clashes(crossing)) == 1

    overlap = GeometryManifest(placements=PlacementEntry[
        ScintEntry(name="s0", dims=(50.0,10.0,1000.0), pos=(0.0,0.0,0.0),  material_file="x"),
        ScintEntry(name="s1", dims=(50.0,10.0,1000.0), pos=(30.0,0.0,0.0), material_file="x")])
    @test length(scint_overlaps(overlap)) == 1

    @test_throws ErrorException check_geometry(crossing)
    @test check_geometry(crossing; on_clash=:silent) === crossing
end

@testset "output read pipeline" begin
    using HDF5
    using StructArrayTables: StructArray
    using AstroParticleUnits: ustrip

    # Helper: write a creation-order-tracked group with a NamedTuple of columns.
    function _write_group!(parent, name, cols::NamedTuple)
        gcpl = HDF5.GroupCreateProperties(; track_order = true)
        gid = HDF5.API.h5g_create(parent, name,
            HDF5.API.H5P_DEFAULT, gcpl.id, HDF5.API.H5P_DEFAULT)
        HDF5.API.h5g_close(gid)
        g = parent[name]
        for (k, v) in pairs(cols)
            g[String(k)] = collect(v)
        end
    end

    # Build a tiny synthetic file mirroring the C++ schema for one run.
    function _make_fixture(path::String; run_id::Int = 0, nevents::Int = 3,
                           format_version = OUTPUT_FORMAT_VERSION)   # nothing = version 1
        h5open(path, "w") do f
            format_version === nothing ||
                (HDF5.attrs(f)["format_version"] = Int32(format_version))
            gcpl = HDF5.GroupCreateProperties(; track_order = true)
            gid = HDF5.API.h5g_create(f, "g4run_$run_id",
                HDF5.API.H5P_DEFAULT, gcpl.id, HDF5.API.H5P_DEFAULT)
            HDF5.API.h5g_close(gid)
            r = f["g4run_$run_id"]
            ev = collect(1:nevents)
            _write_group!(r, "input", (
                g4event_id              = ev,
                init_pos_x_mm           = float.(ev) .* 10.0,
                init_kinetic_energy_MeV = float.(ev),
                init_dir_x              = ones(nevents),
            ))
            _write_group!(r, "particle_hits", (
                g4event_id        = ev,
                edep_MeV          = float.(ev) .* 0.1,
                first_hit_time_ns = float.(ev) .* 0.5,
            ))
        end
    end

    @testset "_clean_columns: suffix stripping + units + rename" begin
        nt = (
            g4event_id    = [1, 2],
            init_pos_x_mm = [10.0, 20.0],
            edep_MeV      = [0.5, 1.5],
            voltages_V    = [3.3, 3.4],
            init_dir_x    = [1.0, 0.0],   # no suffix → pass through
        )
        out = G4ScintKit._clean_columns(nt)
        @test propertynames(out) == (:event_id, :init_pos_x, :edep, :voltages, :init_dir_x)
        @test out.init_pos_x == [10.0, 20.0] .* u"mm"
        @test out.edep       == [0.5, 1.5]    .* u"MeV"
        @test out.voltages   == [3.3, 3.4]    .* u"V"
        @test out.init_dir_x == [1.0, 0.0]    # untouched
        @test out.event_id   == [1, 2]
    end

    @testset "load: single file, one run, requested groups" begin
        path = tempname() * ".h5"
        _make_fixture(path; run_id=0, nevents=3)

        data = load(path; groups=(:input, :particle_hits))
        @test data isa SimulationOutput
        @test propertynames(data) == (:input, :particle_hits)
        @test length(data) == 2                  # group count
        @test haskey(data, :input)
        @test data[:input] === data.input        # indexing
        @test collect(keys(data)) == [:input, :particle_hits]
        # iteration yields (name, struct_array) pairs
        @test first(data) == (:input => data.input)
        @test length(data.input) == 3
        @test data.input.event_id   == [1, 2, 3]
        @test data.input.run_id     == [0, 0, 0]
        @test data.input.init_pos_x == [10.0, 20.0, 30.0] .* u"mm"
        @test eltype(ustrip.(data.input.init_kinetic_energy)) == Float64
        @test data.particle_hits.edep ≈ [0.1, 0.2, 0.3] .* u"MeV"

        rm(path; force=true)
    end

    @testset "load: missing groups are omitted from the output" begin
        path = tempname() * ".h5"
        _make_fixture(path)
        data = load(path; groups=(:input, :sipm_trace))
        @test length(data.input) == 3
        @test !haskey(data, :sipm_trace)
        @test_throws ErrorException load(path; groups=(:sipm_voltage_trace,))
        @test propertynames(data) == (:input,)
        rm(path; force=true)
    end

    @testset "load: multi-file concat with run_id" begin
        outdir = mktempdir()
        datadir = mkpath(joinpath(outdir, "Data"))
        _make_fixture(joinpath(datadir, "a.h5"); run_id=0, nevents=2)
        _make_fixture(joinpath(datadir, "b.h5"); run_id=1, nevents=3)

        data = load(outdir; groups=(:input,))
        @test length(data.input) == 5
        @test sort(data.input.run_id) == [0, 0, 1, 1, 1]
        # Concat is per-file in directory order; within each file, run-id order
        @test data.input.event_id == [1, 2, 1, 2, 3]
    end

    @testset "load: sipm_counts (one row per event per SiPM)" begin
        path = tempname() * ".h5"
        _make_fixture(path; nevents=2)
        h5open(path, "r+") do f
            _write_group!(f["g4run_0"], "sipm_counts", (
                g4event_id = Int32[0, 0, 1, 1],
                sipm_name  = ["sipm_0", "sipm_1", "sipm_0", "sipm_1"],
                n_absorbed = Int32[12, 0, 7, 3],
            ))
        end
        @test :sipm_counts in ALL_GROUPS
        data = load(path)                        # default groups include it
        @test haskey(data, :sipm_counts)
        sc = data.sipm_counts
        @test propertynames(sc) == (:event_id, :sipm_name, :n_absorbed, :run_id)
        @test sc.sipm_name  == ["sipm_0", "sipm_1", "sipm_0", "sipm_1"]
        @test sc.n_absorbed == [12, 0, 7, 3]
        @test sc.event_id   == [0, 0, 1, 1]
        rm(path; force=true)
    end

    @testset "load: sipm_photons (one row per absorbed photon)" begin
        path = tempname() * ".h5"
        _make_fixture(path; nevents=2)
        h5open(path, "r+") do f
            _write_group!(f["g4run_0"], "sipm_photons", (
                g4event_id    = Int32[0, 0, 1],
                sipm_name     = ["sipm_0", "sipm_1", "sipm_0"],
                time_ns       = [3.5, 4.25, 7.0],
                wavelength_nm = [480.0, 510.5, 495.0],
            ))
        end
        @test :sipm_photons in ALL_GROUPS
        data = load(path)
        @test haskey(data, :sipm_photons)
        sp = data.sipm_photons
        @test propertynames(sp) == (:event_id, :sipm_name, :time, :wavelength, :run_id)
        @test sp.time       == [3.5, 4.25, 7.0] .* u"ns"
        @test sp.wavelength == [480.0, 510.5, 495.0] .* u"nm"
        @test sp.event_id   == [0, 0, 1]
        rm(path; force=true)
    end

    @testset "load: sipm_avalanches (cause as a symbol, model columns)" begin
        dir = mktempdir()
        path = joinpath(dir, "a.h5")
        _make_fixture(path; nevents=2)
        h5open(path, "r+") do f
            _write_group!(f["g4run_0"], "sipm_avalanches", (
                g4event_id = Int32[0, 0, 0, 1],
                sipm_name  = ["sipm_0", "sipm_0", "sipm_0", "sipm_0"],
                time_ns    = [10.0, 12.5, 300.0, 11.0],
                weight     = [1.0, 0.98, 0.4, 1.0],
                cause      = Int32[1, 3, 4, 2],
                cell_id    = Int32[7, 8, 7, 1200],
            ))
        end
        write(joinpath(dir, "geometry.manifest"),
              "SIPM name=sipm_0 model=onsemi-microfc-60035 overvoltage=5\n")
        @test :sipm_avalanches in ALL_GROUPS
        ct = load(path).sipm_avalanches
        @test propertynames(ct) == (:event_id, :sipm_name, :model, :overvoltage,
                                    :time, :weight, :cause, :cell_id, :run_id)
        @test ct.cause == [:photon, :crosstalk, :afterpulse, :thermal]
        @test ct.time == [10.0, 12.5, 300.0, 11.0] .* u"ns"
        @test ct.weight == [1.0, 0.98, 0.4, 1.0]
        @test all(==("onsemi-microfc-60035"), ct.model) && all(==(5.0u"V"), ct.overvoltage)
        @test SIPM_AVALANCHE_CAUSES == (:photon, :thermal, :crosstalk, :afterpulse)
        rm(dir; recursive=true, force=true)
    end

    @testset "load: empty sipm_photons (option on, zero rows)" begin
        path = tempname() * ".h5"
        _make_fixture(path; nevents=2)
        h5open(path, "r+") do f
            _write_group!(f["g4run_0"], "sipm_photons", (
                g4event_id    = Int32[],
                sipm_name     = String[],
                time_ns       = Float64[],
                wavelength_nm = Float64[],
            ))
        end
        data = load(path)
        @test haskey(data, :sipm_photons)
        sp = data.sipm_photons
        @test length(sp) == 0
        @test propertynames(sp) == (:event_id, :sipm_name, :time, :wavelength, :run_id)
        rm(path; force=true)
    end

    @testset "available_groups" begin
        path = tempname() * ".h5"
        _make_fixture(path)
        @test available_groups(path) == [:input, :particle_hits]
        rm(path; force=true)
    end

    @testset "package version matches the repository's VERSION" begin
        @test VersionNumber(strip(read(joinpath(@__DIR__, "..", "..", "VERSION"), String))) ==
              pkgversion(G4ScintKit)
    end

    @testset "load: output format version" begin
        # The C++ writer's version is the one load reads.
        hdr = read(joinpath(@__DIR__, "..", "..", "g4scintkit", "include",
                            "DataProcessing", "HDF5Writer.hh"), String)
        @test parse(Int, match(r"kOutputFormatVersion\s*=\s*(\d+)", hdr).captures[1]) ==
              OUTPUT_FORMAT_VERSION

        outdir = mktempdir()
        datadir = mkpath(joinpath(outdir, "Data"))
        _make_fixture(joinpath(datadir, "a.h5"); format_version = nothing)     # version 1
        @test length(load(outdir; groups=(:input,)).input) == 3
        _make_fixture(joinpath(datadir, "b.h5"))                               # current
        @test_throws ErrorException load(outdir)                              # mixed
        newer = tempname() * ".h5"
        _make_fixture(newer; format_version = OUTPUT_FORMAT_VERSION + 1)
        @test_throws ErrorException load(newer)
        rm(newer; force=true)
    end
end

@testset "bundled designs build deterministically" begin
    # Including the design files defines SingleBarSpec / MultiBarSpec at top-level and
    # extends G4ScintKit.build_manifest for each. Exercises the full
    # ManifestBuilder + assembly + serializer stack against real geometry.
    include(joinpath(@__DIR__, "..", "examples", "designs", "21_single_bar.jl"))
    include(joinpath(@__DIR__, "..", "examples", "designs", "22_multi_bar.jl"))

    for spec in (SingleBarSpec(), MultiBarSpec())
        m1 = build_manifest(spec)
        @test m1 isa GeometryManifest
        @test !isempty(m1.placements)

        # Build a fresh manifest from the same spec; serialize both and assert
        # byte-equal output. Catches non-determinism in either build_manifest
        # or write_manifest, and silently dropped fields in the serializer.
        m2 = build_manifest(spec)
        p1 = tempname() * ".manifest"
        p2 = tempname() * ".manifest"
        write_manifest(p1, m1)
        write_manifest(p2, m2)
        @test read(p1, String) == read(p2, String)
        @test !isempty(read(p1, String))    # serializer actually wrote something
    end
end

@testset "write_particle_list — round-trip CSV" begin
    entries = [
        ParticleListEntry(; run_id=0, event_id=0, pdg=13,
            t=1.5u"ns", pos=(0.0u"mm", 200.0u"mm", -1.0u"cm"),
            ekin=3u"GeV", dir=(0.0, -1.0, 0.0)),
        # Second primary in the same (run_id, event_id) — multi-particle event.
        ParticleListEntry(; run_id=0, event_id=0, pdg=-11,
            t=1.5u"ns", pos=(0.0u"mm", 200.0u"mm", -1.0u"cm"),
            ekin=50u"MeV", dir=(0.0, -1.0, 0.0)),
        ParticleListEntry(; run_id=1, event_id=7, pdg=22,
            t=0.0u"ns", pos=(1.0u"m", 0.0u"mm", 0.0u"mm"),
            ekin=1.25u"MeV", dir=(1.0, 0.0, 0.0)),
    ]
    path = tempname() * ".csv"
    try
        write_particle_list(path, entries)
        lines = filter(!isempty, readlines(path))
        # 1 header + 3 entries
        @test length(lines) == 4
        @test startswith(lines[1], "run_id,event_id,pdg")

        # Parse a data row and compare to the source entry in C++ units.
        cols = split(lines[2], ',')
        @test length(cols) == 11
        @test parse(Int,     cols[1]) == 0           # run_id
        @test parse(Int,     cols[2]) == 0           # event_id
        @test parse(Int,     cols[3]) == 13          # pdg
        @test parse(Float64, cols[4]) == 1.5         # t_ns
        @test parse(Float64, cols[5]) == 0.0         # x_mm
        @test parse(Float64, cols[6]) == 200.0       # y_mm
        @test parse(Float64, cols[7]) == -10.0       # z_mm (1 cm)
        @test parse(Float64, cols[8]) == 3000.0      # ekin_MeV (3 GeV)
        @test parse(Float64, cols[9]) == 0.0         # dx
        @test parse(Float64, cols[10]) == -1.0       # dy
        @test parse(Float64, cols[11]) == 0.0        # dz

        # header=false suppresses the leading column-name row.
        path2 = tempname() * ".csv"
        write_particle_list(path2, entries; header=false)
        lines2 = filter(!isempty, readlines(path2))
        @test length(lines2) == 3
        @test !startswith(lines2[1], "run_id")
        rm(path2; force=true)
    finally
        rm(path; force=true)
    end
end

@testset "SIPM_MODELS — registry + add_sipm! integration" begin
    # Spot-check the registry: edge_length = cell_pitch * sqrt(n_cells)
    info = sipm_model_info("hamamatsu-s10362-33-050c")
    @test info.n_cells == 3600
    @test info.cell_pitch == 0.05u"mm"
    @test info.edge_length ≈ 3.0u"mm"
    @test info.factory === :builtin
    @test sipm_edge_length("hamamatsu-s12573-100c") ≈ 6.0u"mm"
    @test sipm_edge_length("generic") ≈ 1.0u"mm"

    # Cross-check the two aliases that have matching .properties files in
    # g4sipm. If the files exist, parse them and assert agreement with the
    # registry — catches drift between our table and upstream g4sipm.
    g4sipm_resources = joinpath(default_goddess_root(), "..", "g4sipm",
                                "sample", "resources")
    for (alias, file) in (
            ("hamamatsu-s10362-11-100c", "hamamatsu-s10362-11-100c.properties"),
            ("hamamatsu-s10362-33-050c", "hamamatsu-s10362-33-050c.properties"))
        path = joinpath(g4sipm_resources, file)
        isfile(path) || continue
        n_cells = 0
        cell_pitch_mm = 0.0
        for line in eachline(path)
            startswith(line, "numberOfCells:") &&
                (n_cells = parse(Int, strip(split(line, ':')[2])))
            if startswith(line, "cellPitch:")
                # value form: "0.05 * mm"
                rhs = strip(split(line, ':')[2])
                num, _, unit = split(rhs)
                @assert unit == "mm" "test only handles cellPitch in mm"
                cell_pitch_mm = parse(Float64, num)
            end
        end
        info = sipm_model_info(alias)
        @test info.n_cells == n_cells
        @test ustrip(u"mm", info.cell_pitch) ≈ cell_pitch_mm
    end

    # Unknown alias errors with the valid list in the message.
    @test_throws ErrorException sipm_model_info("not-a-real-sipm")

    # add_sipm! integration: model alone derives edge_length and is serialised.
    b = ManifestBuilder(_SmokeSpec())
    s = add_scint!(b; name="s", dims=(50.0, 10.0, 1000.0))
    f = add_fiber_straight!(b; name="f", mother="s",
            start=G4Coordinate((0.0, 0.0, 500.0), "s"),
            stop =G4Coordinate((0.0, 0.0,-500.0), "s"))
    sp = add_sipm!(b; name="sp", fiber="f",
            face_dir=(0.0, 0.0, -1.0),
            rel_pos=G4Coordinate((0.0, 0.0, 520.0), "world"),
            model="hamamatsu-s10362-33-050c",
            coupling_normal=(0.0, 0.0, -1.0),
            coupling_pos=G4Coordinate((0.0, 0.0, 0.0), "f"),
            coupling_width=0.25)
    @test sp.model == "hamamatsu-s10362-33-050c"
    @test sp.edge_length ≈ 3.0    # mm

    m = to_manifest(b)
    txt = sprint(write_manifest, m)
    @test occursin("model=hamamatsu-s10362-33-050c", txt)

    # Default add_sipm! (no model) does NOT emit a `model=` token, so
    # existing manifests stay byte-identical.
    b2 = ManifestBuilder(_SmokeSpec())
    add_scint!(b2; name="s", dims=(50.0, 10.0, 1000.0))
    add_fiber_straight!(b2; name="f", mother="s",
            start=G4Coordinate((0.0, 0.0, 500.0), "s"),
            stop =G4Coordinate((0.0, 0.0,-500.0), "s"))
    add_sipm!(b2; name="sp", fiber="f", face_dir=(0.0, 0.0, -1.0),
            rel_pos=G4Coordinate((0.0, 0.0, 520.0), "world"),
            edge_length=2.0, coupling_normal=(0.0, 0.0, -1.0),
            coupling_pos=G4Coordinate((0.0, 0.0, 0.0), "f"),
            coupling_width=0.25)
    txt2 = sprint(write_manifest, to_manifest(b2))
    @test !occursin("model=", txt2)

    # Both model and edge_length: succeeds when they agree (so callers can
    # pass an unconditional edge_length alongside model), errors on mismatch.
    b3 = ManifestBuilder(_SmokeSpec())
    add_scint!(b3; name="s", dims=(50.0, 10.0, 1000.0))
    add_fiber_straight!(b3; name="f", mother="s",
            start=G4Coordinate((0.0, 0.0, 500.0), "s"),
            stop =G4Coordinate((0.0, 0.0,-500.0), "s"))
    sp_agree = add_sipm!(b3; name="sp_a", fiber="f",
            face_dir=(0.0, 0.0, -1.0),
            rel_pos=G4Coordinate((0.0, 0.0, 520.0), "world"),
            model="hamamatsu-s10362-33-050c", edge_length=3.0u"mm",
            coupling_normal=(0.0, 0.0, -1.0),
            coupling_pos=G4Coordinate((0.0, 0.0, 0.0), "f"),
            coupling_width=0.25)
    @test sp_agree.edge_length ≈ 3.0
    @test sp_agree.model == "hamamatsu-s10362-33-050c"

    @test_throws ErrorException add_sipm!(b3; name="sp_b", fiber="f",
            face_dir=(0.0, 0.0, -1.0),
            rel_pos=G4Coordinate((0.0, 0.0, 520.0), "world"),
            model="generic", edge_length=2.0,        # 1.0 mm vs 2.0 mm — mismatch
            coupling_normal=(0.0, 0.0, -1.0),
            coupling_pos=G4Coordinate((0.0, 0.0, 0.0), "f"),
            coupling_width=0.25)

    # Neither model nor edge_length → error.
    b4 = ManifestBuilder(_SmokeSpec())
    add_scint!(b4; name="s", dims=(50.0, 10.0, 1000.0))
    add_fiber_straight!(b4; name="f", mother="s",
            start=G4Coordinate((0.0, 0.0, 500.0), "s"),
            stop =G4Coordinate((0.0, 0.0,-500.0), "s"))
    @test_throws ErrorException add_sipm!(b4; name="sp", fiber="f",
            face_dir=(0.0, 0.0, -1.0),
            rel_pos=G4Coordinate((0.0, 0.0, 520.0), "world"),
            coupling_normal=(0.0, 0.0, -1.0),
            coupling_pos=G4Coordinate((0.0, 0.0, 0.0), "f"),
            coupling_width=0.25)
end

@testset "SIPM_MODELS — .properties models, overvoltage, current" begin
    config_aliases = ("onsemi-microfc-60035", "hamamatsu-s13360-6025pe",
                      "hamamatsu-s13360-6075pe", "hamamatsu-s14160-6050hs")
    for alias in config_aliases
        info = sipm_model_info(alias)
        @test info.factory === :config_file
        @test G4ScintKit._v1_trace_units(alias) === :photoelectron
        @test startswith(info.properties_file, "sample/resources/")
        @test info.edge_length ≈ 6.0u"mm" rtol = 1e-3
        @test info.gain > 0 && info.terminal_capacitance > 0u"pF"

        # Registry geometry must match the file.
        path = sipm_properties_path(alias)
        @test isfile(path)
        isfile(path) || continue
        @test parse(Int, G4ScintKit._read_property(path, "numberOfCells")) == info.n_cells
        pitch = G4ScintKit._read_property(path, "cellPitch")      # "0.025 * mm"
        @test parse(Float64, strip(split(pitch, '*')[1])) ≈ ustrip(u"mm", info.cell_pitch)
        # default_overvoltage = file bias minus the breakdown voltage of the rows
        # at the file's operating temperature.
        num(k) = parse(Float64, strip(split(G4ScintKit._read_property(path, k), '*')[1]))
        T, bias = num("temperature"), num("biasVoltage")
        vbr = nothing
        intable = false
        for line in eachline(path)
            startswith(line, "operatingParameters:") && (intable = true; continue)
            intable || continue
            f = split(strip(line))
            isempty(f) && break
            f[1] == "entry" && continue
            parse(Float64, f[4]) == T && (vbr = parse(Float64, f[3]); break)
        end
        @test vbr !== nothing
        @test (bias - vbr) * u"V" ≈ info.default_overvoltage atol = 1e-6u"V"

        # Every operating row's entry has a PDE table, and vice versa (g4sipm
        # only checks this at run time).
        entries(key, col) = begin
            ids = Set{Int}(); intable = false
            for line in eachline(path)
                startswith(line, key * ":") && (intable = true; continue)
                intable || continue
                f = split(strip(split(line, '#')[1]))
                isempty(f) && (isempty(ids) ? continue : break)
                n = tryparse(Float64, f[col]); n === nothing || push!(ids, Int(n))
            end
            ids
        end
        @test !isempty(entries("operatingParameters", 1))
        @test entries("operatingParameters", 1) == entries("photonDetectionEfficiency", 1)
    end
    @test_throws ErrorException sipm_properties_path("generic")

    # Charge per photoelectron: datasheet gain × e, linear in overvoltage.
    @test sipm_charge_per_pe("onsemi-microfc-60035"; overvoltage = 2.5u"V") ≈ 0.48065u"pC" rtol = 1e-4
    @test sipm_charge_per_pe("onsemi-microfc-60035") ≈          # default 5 V
          2 * sipm_charge_per_pe("onsemi-microfc-60035"; overvoltage = 2.5u"V")
    @test sipm_charge_per_pe("onsemi-microfc-60035"; overvoltage = 2.5) ≈     # plain volts
          sipm_charge_per_pe("onsemi-microfc-60035"; overvoltage = 2.5u"V")
    @test_throws ErrorException sipm_charge_per_pe("generic")

    # sipm_current: one photoelectron's template integrates to its charge.
    onsemi = sipm_properties_path("onsemi-microfc-60035")
    if isfile(onsemi)
        τr = G4ScintKit._parse_time_ns(G4ScintKit._read_property(onsemi, "voltageTrace-tauRise"))
        τf = G4ScintKit._parse_time_ns(G4ScintKit._read_property(onsemi, "voltageTrace-tauFall"))
        dt = 0.01
        t  = 0:dt:(30τf)
        pulse = @. (1 - exp(-t / τr)) * exp(-t / τf)
        I = sipm_current(pulse, "onsemi-microfc-60035")
        @test sum(I) * dt * u"ns" ≈ sipm_charge_per_pe("onsemi-microfc-60035") rtol = 1e-3
    end
    @test_throws ErrorException sipm_current([1.0], "generic")

    # sipm_readout: a τ_cell pulse becomes a τ_cell + R C pulse of the same charge.
    if isfile(onsemi)
        τc = G4ScintKit._parse_time_ns(G4ScintKit._read_property(onsemi, "voltageTrace-tauFall"))
        τf = τc + 170.0                                      # 50 Ω × 3400 pF = 170 ns
        dt = 0.1
        t  = 0:dt:(20τf)
        I  = [0.0; exp.(-t ./ τc)] .* u"μA"                  # at rest before the pulse
        y  = sipm_readout(I, dt * u"ns", "onsemi-microfc-60035"; R_load = 50u"Ω")
        @test eltype(y) == eltype(I)
        @test sum(y) ≈ sum(I) rtol = 1e-4                    # charge conserved
        k = round(Int, 3τf / dt)                             # long after the pulse began
        @test y[k + 10] / y[k] ≈ exp(-10dt / τf) rtol = 1e-4 # falls with τ_cell + R C
        @test sipm_readout(I, 0.1u"ns", "onsemi-microfc-60035"; R_load = 0.05u"kΩ") ≈ y   # any units
        y72 = sipm_readout(I, dt * u"ns", "onsemi-microfc-60035"; R_load = 50u"Ω", C_cells = 0.72 * 3400u"pF")
        @test y72[k + 10] / y72[k] ≈ exp(-10dt / (τc + 0.72 * 170)) rtol = 1e-4
        steady = fill(2.0u"μA", 100)                         # a held current passes unchanged
        @test sipm_readout(steady, 1u"ns", "onsemi-microfc-60035"; R_load = 50u"Ω") ≈ steady
    end
    @test_throws ErrorException sipm_readout([1.0u"μA"], 1u"ns", "generic"; R_load = 50u"Ω")

    # Manifest: a .properties model writes model_file=; overvoltage is optional.
    function one_sipm(; kw...)
        b = ManifestBuilder(_SmokeSpec())
        add_scint!(b; name="s", dims=(50.0, 10.0, 1000.0))
        add_fiber_straight!(b; name="f", mother="s",
                start=G4Coordinate((0.0, 0.0, 500.0), "s"),
                stop =G4Coordinate((0.0, 0.0,-500.0), "s"))
        sp = add_sipm!(b; name="sp", fiber="f", face_dir=(0.0, 0.0, -1.0),
                rel_pos=G4Coordinate((0.0, 0.0, 520.0), "world"),
                coupling_normal=(0.0, 0.0, -1.0),
                coupling_pos=G4Coordinate((0.0, 0.0, 0.0), "f"),
                coupling_width=0.25, kw...)
        return sp, sprint(write_manifest, to_manifest(b))
    end
    sp, txt = one_sipm(model="onsemi-microfc-60035")
    @test occursin(" model=onsemi-microfc-60035 model_file=sample/resources/" *
                   "sensl-microfc-60035-sm.properties\n", txt)
    @test isnan(sp.overvoltage) && !occursin("overvoltage=", txt)

    sp, txt = one_sipm(model="onsemi-microfc-60035", overvoltage=5.0u"V")
    @test sp.overvoltage == 5.0
    @test occursin(" overvoltage=5\n", txt)
    @test one_sipm(model="onsemi-microfc-60035", overvoltage=3)[1].overvoltage == 3.0

    # Built-in aliases get no model_file=, and their physics ignores the bias,
    # so they refuse an overvoltage.
    sp, txt = one_sipm(model="hamamatsu-s10362-33-050c")
    @test !occursin("model_file=", txt) && !occursin("overvoltage=", txt)
    @test_throws ErrorException one_sipm(model="hamamatsu-s10362-33-050c", overvoltage=1.0u"V")

    @test_throws ErrorException one_sipm(edge_length=2.0, overvoltage=2.5u"V")   # no model
    @test_throws ErrorException one_sipm(model="onsemi-microfc-60035", overvoltage=-1.0u"V")

end

@testset "browsing: list_materials, list_sipm_models, sipm_summary" begin
    mats = list_materials()
    @test Set(mats.kind) == Set([:scint, :wrap, :wls, :cement])
    root = G4ScintKit.default_goddess_root()
    @test all(isfile(joinpath(root, "source", "MaterialProperties", f)) for f in mats.file)
    @test all(!isempty, mats.description)
    @test all(in((:reviewed, :upstream, :superseded)), mats.status)   # every file has an entry
    sup = filter(m -> m.status === :superseded, mats)
    @test all(startswith.(sup.file, "Fibre/legacy/")) && all(in(mats.key), sup.superseded_by)
    @test all(isempty, filter(m -> m.status !== :superseded, mats).superseded_by)
    @test all(==(:wls), list_materials(:wls).kind)
    @test_throws ErrorException list_materials(:fibre)

    models = list_sipm_models()
    @test length(models) == length(SIPM_MODELS)
    @test models.status[1] === :reviewed                 # reviewed models first
    @test all((models.status .=== :upstream) .== (models.factory .=== :builtin))

    # At a tabulated overvoltage the summary is that row; between rows, linear.
    s3 = sipm_summary("hamamatsu-s13360-6025pe"; overvoltage = 3.0u"V")
    s4 = sipm_summary("hamamatsu-s13360-6025pe"; overvoltage = 4)
    s35 = sipm_summary("hamamatsu-s13360-6025pe"; overvoltage = 3.5u"V")
    @test s3.crosstalk ≈ 0.28u"percent"
    @test s35.crosstalk ≈ (s3.crosstalk + s4.crosstalk) / 2
    @test s35.pde_450nm ≈ (s3.pde_450nm + s4.pde_450nm) / 2
    @test s35.dark_rate ≈ (s3.dark_rate + s4.dark_rate) / 2
    @test s3.recovery_time == 13.0u"ns"
    @test s3.pulse_fall == 13.0u"ns" && s3.pulse_rise == 1.0u"ns"
    d = sipm_summary("onsemi-microfc-60035")
    @test d.overvoltage == 5.0u"V" && d.temperature == 20.0u"°C"
    @test d.charge_per_pe ≈ sipm_charge_per_pe("onsemi-microfc-60035")
    @test length(d.pde.wavelength) == length(d.pde.efficiency)
    @test_throws ErrorException sipm_summary("generic")
    @test sipm_summary("hamamatsu-s13360-6025pe"; overvoltage = 3000u"mV").crosstalk ≈ s3.crosstalk
    txt = sprint(show, MIME"text/plain"(), s3)
    @test occursin("crosstalk", txt) && !occursin("EXTRAPOLATED", txt)
    @test occursin("13 ns fall", txt)
    @test occursin("EXTRAPOLATED", sprint(show, MIME"text/plain"(),
                   sipm_summary("hamamatsu-s13360-6025pe"; overvoltage = 9.0u"V")))
    @test ismissing(only(filter(m -> m.alias == "generic", models)).default_overvoltage)

end

@testset "per-SiPM trace rows and run-time overvoltage" begin
    S = G4ScintKit.StructArray
    manifest = "SIPM name=a model=onsemi-microfc-60035 model_file=sample/resources/sensl-microfc-60035-sm.properties overvoltage=2.5\n" *
               "SIPM name=b model_file=sample/resources/hamamatsu-s13360-6025pe.properties\n" *
               "SIPM name=e model_file=sample/resources/not-registered.properties\n" *
               "SIPM name=c model=hamamatsu-s12573-100c\n" *
               "SIPM name=d edge_length=6\n"                       # GODDeSS: no g4sipm data
    mktempdir() do dir
        write(joinpath(dir, "geometry.manifest"), manifest)
        sipms = G4ScintKit._manifest_g4sipms(joinpath(dir, "geometry.manifest"))
        @test [s.name for s in sipms] == ["a", "b", "e", "c"]
        @test [s.model for s in sipms] ==                     # e: no registry alias for its file
              ["onsemi-microfc-60035", "hamamatsu-s13360-6025pe",
               "sample/resources/not-registered.properties", "hamamatsu-s12573-100c"]
        @test sipms[1].overvoltage == 2.5 && isnan(sipms[2].overvoltage)

        # Current output: rows named by the C++, trace already in photoelectrons.
        raw = S((event_id = Int32[0, 0, 0], sipm_name = ["a", "b", "c"],
                 trace = [[0.0, 1.0], [0.0, 2.0], [0.0, 3.0]]))
        tr = G4ScintKit._with_model_columns(G4ScintKit._columns(raw), sipms)
        @test propertynames(tr) == (:event_id, :sipm_name, :model, :overvoltage, :trace)
        @test tr.model == [sipms[1].model, sipms[2].model, sipms[4].model]
        @test isequal(tr.overvoltage, [2.5u"V", 5.0u"V", missing])   # b: the file's default
        @test sipm_current(tr[1]) == sipm_current([0.0, 1.0], "onsemi-microfc-60035"; overvoltage = 2.5u"V")
        @test length(sipm_current.(tr[1:2])) == 2
        @test_throws ErrorException sipm_current(tr[3])            # built-in: no pulse shape

        # sipm_readout of a row: the row's bin width and the model's capacitance.
        row = merge(tr[1], (time_bin_width = 1.0u"ns",))
        @test sipm_readout(row; R_load = 50u"Ω") ==
              sipm_readout(sipm_current(row), 1.0u"ns", "onsemi-microfc-60035"; R_load = 50u"Ω")
        @test sipm_readout(row; R_load = 50u"Ω", C_cells = 1000.0u"pF") ==
              sipm_readout(sipm_current(row), 1.0u"ns", "onsemi-microfc-60035";
                           R_load = 50u"Ω", C_cells = 1000.0u"pF")
        @test_throws ErrorException sipm_readout(tr[1]; R_load = 50u"Ω")     # no time_bin_width

        # Older output with several SiPMs cannot be labeled.
        old = S((event_id = [0], voltages = [[2.0e6, 0.0] .* u"V"]))
        out = @test_logs (:warn, r"predates") match_mode=:any G4ScintKit._v1_sipm_trace(old, sipms)
        @test propertynames(out) == (:event_id, :trace)
        @test_throws ErrorException sipm_current(out[1])
    end

    # Older output with one SiPM: labeled, and the stored photoelectrons × 1e6
    # "volts" of a .properties model are rescaled.
    mktempdir() do dir
        write(joinpath(dir, "geometry.manifest"), "SIPM name=a model=onsemi-microfc-60035\n")
        old = S((event_id = [0], voltages = [[2.0e6, 0.0] .* u"V"]))
        out = G4ScintKit._v1_sipm_trace(old, G4ScintKit._manifest_g4sipms_beside(dir))
        @test propertynames(out) == (:event_id, :sipm_name, :model, :overvoltage, :trace)
        @test out.trace[1] == [2.0, 0.0] && out.sipm_name == ["a"]
        @test out.overvoltage == [5.0u"V"]
    end

    # run_simulation(...; overvoltage): every g4sipm SiPM, GODDeSS ones untouched.
    function manifest_with(sipm_kws...)
        b = ManifestBuilder(_SmokeSpec())
        add_scint!(b; name="s", dims=(50.0, 10.0, 1000.0))
        add_fiber_straight!(b; name="f", mother="s",
                start=G4Coordinate((0.0, 0.0, 500.0), "s"),
                stop =G4Coordinate((0.0, 0.0,-500.0), "s"))
        for (i, kw) in enumerate(sipm_kws)
            add_sipm!(b; name="sp$i", fiber="f", face_dir=(0.0, 0.0, -1.0),
                    rel_pos=G4Coordinate((0.0, 0.0, 520.0), "world"),
                    coupling_normal=(0.0, 0.0, -1.0),
                    coupling_pos=G4Coordinate((0.0, 0.0, 0.0), "f"),
                    coupling_width=0.25, kw...)
        end
        return to_manifest(b)
    end
    m = manifest_with((model = "onsemi-microfc-60035",), (edge_length = 6.0,))
    m3 = G4ScintKit._with_overvoltage(m, 3.0u"V")
    @test sipms(m3)[1].overvoltage == 3.0 && isnan(sipms(m3)[2].overvoltage)
    @test sipms(G4ScintKit._with_overvoltage(m, 3))[1].overvoltage == 3.0              # plain volts
    @test_throws ErrorException G4ScintKit._with_overvoltage(m, -1.0u"V")
    @test_throws ErrorException G4ScintKit._with_overvoltage(
        manifest_with((model = "hamamatsu-s12573-100c",)), 3.0u"V")          # built-in
    @test_throws ErrorException G4ScintKit._with_overvoltage(
        manifest_with((model = "onsemi-microfc-60035", overvoltage = 2.5)), 3.0u"V")  # conflict
    @test sipms(G4ScintKit._with_overvoltage(
        manifest_with((model = "onsemi-microfc-60035", overvoltage = 3.0)), 3.0u"V"))[1].overvoltage == 3.0
    @test_throws ErrorException G4ScintKit._with_overvoltage(manifest_with((edge_length = 6.0,)), 3.0u"V")
    @test_throws ErrorException G4ScintKit._with_overvoltage("some.manifest", 3.0u"V")
end

@testset "ring tiles and direct SiPM readout" begin
    include(joinpath(@__DIR__, "..", "examples", "designs", "12_ring.jl"))
    include(joinpath(@__DIR__, "..", "examples", "designs", "11_block.jl"))
    examples = joinpath(@__DIR__, "..", "..", "g4scintkit", "examples")

    @testset "ScintEntry ring keys serialise like ManifestFile::Write" begin
        common = (name="r", material_file="m.properties")
        line(e) = split(sprint(write_manifest,
                    GeometryManifest(placements=PlacementEntry[e])), '\n')[5]
        # box: no shape keys at all
        @test endswith(line(ScintEntry(; common..., dims=(400.0, 400.0, 10.0))),
                       " dims=400,400,10 pos=0,0,0 rot=1,0,0,0,1,0,0,0,1 mother=world " *
                       "material=m.properties sensitive=0")
        ring(; kw...) = ScintEntry(; common...,
            shape=RingShape(; rmin=100.0, rmax=200.0, thickness=10.0, kw...))
        l = line(ring(flats=[0.0, π], flat_width=8.0))
        @test occursin(" dims=400,400,10 ", l)            # dims = bounding box
        @test endswith(l,
            " sensitive=0 shape=ring rmin=100 rmax=200 thickness=10 flats=0,3.1415926535897931 flat_width=8")
        # empty flats, no flat_width: `flats=` written empty, flat_width omitted
        @test endswith(line(ring()), " thickness=10 flats=")
    end

    @testset "ScintShape: construction, equality, accessors" begin
        r1 = RingShape(rmin=10u"cm", rmax=20u"cm", thickness=1u"cm",
                       flats=[0.0, 90u"°"], flat_width=8u"mm")
        r2 = RingShape(rmin=100.0, rmax=200.0, thickness=10.0,
                       flats=[0.0, π / 2], flat_width=8.0)
        @test r1 == r2 && isequal(r1, r2) && hash(r1) == hash(r2)   # structural, not identity
        @test r1.flats isa Tuple && r1.flats == (0.0, π / 2)
        @test RingShape(rmin=1, rmax=2, thickness=1, flats=(a for a in (0.0,)),
                        flat_width=0.5).flats == (0.0,)                  # any iterable
        # -0.0 vs 0.0: whatever == says, hash agrees
        z1 = RingShape(rmin=100.0, rmax=200.0, thickness=10.0, flats=[0.0], flat_width=8.0)
        z2 = RingShape(rmin=100.0, rmax=200.0, thickness=10.0, flats=[-0.0], flat_width=8.0)
        @test isequal(z1, z2) == (hash(z1) == hash(z2))
        @test r1 != RingShape(rmin=100.0, rmax=200.0, thickness=10.0, flats=[0.0], flat_width=8.0)
        @test RingShape(rmin=100.0, rmax=200.0, thickness=10.0) ==
              RingShape(rmin=100.0, rmax=200.0, thickness=10.0)    # NaN flat_width
        @test isnan(RingShape(rmin=1, rmax=2, thickness=1).flat_width)
        @test length(Set([r1, r2])) == 1
        @test bounding_dims(r1) == (400.0, 400.0, 10.0)
        @test BoxShape((1u"cm", 2, 3)) == BoxShape((10.0, 2.0, 3.0))
        @test bounding_dims(BoxShape((1, 2, 3))) == (1.0, 2.0, 3.0)

        box = ScintEntry(name="b", dims=(1, 2, 3), material_file="x")
        @test box.shape == BoxShape((1.0, 2.0, 3.0)) && !is_ring(box)
        @test bounding_dims(box) == (1.0, 2.0, 3.0)
        ring = ScintEntry(name="r", shape=r1, material_file="x")
        @test is_ring(ring) && bounding_dims(ring) == (400.0, 400.0, 10.0)
        # two separately built identical ring tiles are equal, with equal hashes
        ring2 = ScintEntry(name="r", shape=r2, material_file="x")
        @test ring == ring2 && isequal(ring, ring2) && hash(ring) == hash(ring2)
        # dims and shape together, or neither, is an error
        @test_throws ErrorException ScintEntry(name="r", dims=(400, 400, 10), shape=r1,
                                               material_file="x")
        @test_throws ErrorException ScintEntry(name="r", material_file="x")

        # extent / face_center use the bounding box; a ring has z faces only
        @test extent(ring, :x) == (min=-200.0, max=200.0)
        @test face_center(ring, :z, :max).pos == (0.0, 0.0, 5.0)
        @test_throws ErrorException face_center(ring, :x, :max)
        @test face_center(box, :x, :max).pos == (0.5, 0.0, 0.0)

        # the shape validates itself
        bad = (rmin=100.0, rmax=200.0, thickness=10.0)
        @test_throws ErrorException RingShape(; bad..., rmin=200.0)              # rmin >= rmax
        @test_throws ErrorException RingShape(; bad..., rmin=-1.0)
        @test_throws ErrorException RingShape(; bad..., thickness=0.0)
        @test_throws ErrorException RingShape(; bad..., flats=[0.0])            # no flat_width
        @test_throws ErrorException RingShape(; bad..., flats=[0.0], flat_width=400.0)
        @test_throws ErrorException RingShape(; bad..., flats=[0.0], flat_width=350.0)  # cuts rmin
        @test sprint(show, r2) ==
              "RingShape(rmin=100, rmax=200, thickness=10, flats=[0, 1.5708], flat_width=8)"
        @test occursin("ring", sprint(show, MIME"text/plain"(), ring))
    end

    @testset "designs reproduce the hand-written examples byte-exactly" begin
        for (spec, file) in ((RingSpec(n_sipm=4), "ring_4sipm.manifest"),
                             (BlockSpec(sipm_end=:short), "block_short_end.manifest"))
            @test sprint(write_manifest, build_manifest(spec)) ==
                  read(joinpath(examples, file), String)
        end
    end

    @testset "variants build, are deterministic and pass check_geometry" begin
        for spec in (RingSpec(n_sipm=1), RingSpec(n_sipm=4, thickness=2u"cm"),
                     BlockSpec(sipm_end=:long), BlockSpec(sipm_end=:top),
                     BlockSpec(thickness=2u"cm"))
            m = build_manifest(spec)
            @test check_geometry(m) === m
            @test sprint(write_manifest, m) == sprint(write_manifest, build_manifest(spec))
            @test [typeof(p) for p in m.placements] ==
                  [ScintEntry; fill(SipmEntry, length(sipms(m))); WrapEntry]
            @test all(sp -> sp.fiber == only(scintillators(m)).name && !sp.fiber_is_base,
                      sipms(m))
        end
        r1 = build_manifest(RingSpec(n_sipm=1))
        @test only(scintillators(r1)).shape == RingShape(rmin=10u"cm", rmax=20u"cm",
            thickness=1u"cm", flats=[0.0], flat_width=8u"mm")
        @test only(sipms(r1)).name == "sipm_0"
        long = only(sipms(build_manifest(BlockSpec(sipm_end=:long))))
        @test long.rel_pos == (50.25, 0.0, 0.0) && long.face_dir == (-1.0, 0.0, 0.0)
        top = only(sipms(build_manifest(BlockSpec(sipm_end=:top))))
        @test top.rel_pos == (0.0, 5.25, 0.0) && top.face_dir == (0.0, -1.0, 0.0)
    end

    @testset "bad inputs are rejected" begin
        @test_throws ErrorException RingSpec(n_sipm=3)
        @test_throws ErrorException BlockSpec(sipm_end=:foo)
        @test_throws ErrorException BlockSpec(sipm_end=:top, width=5u"mm")

        b = ManifestBuilder(RingSpec())
        ring_kw = (rmin=10u"cm", rmax=20u"cm", thickness=1u"cm")
        # a ring with inconsistent dims, the old loose ring keys, or a bare symbol
        @test_throws ErrorException add_scint!(b; name="r",
            shape=:ring, ring_kw..., dims=(400, 400, 20))
        @test_throws ErrorException add_scint!(b; name="r", dims=(400, 400, 10),
            rmax=20u"cm")
        @test_throws ErrorException add_scint!(b; name="r", shape=:ring)
        @test_throws ErrorException add_scint!(b; name="r")                 # no dims
        @test isempty(b.placements)
        # dims and shape together are rejected even when they agree
        @test_throws ErrorException add_scint!(b; name="r", shape=:ring, ring_kw...,
            dims=(40u"cm", 40u"cm", 1u"cm"))
        @test isempty(b.placements)

        r = add_scint!(b; name="r", shape=:ring, ring_kw..., flats=[0.0],
                       flat_width=8u"mm")
        @test bounding_dims(r) == (400.0, 400.0, 10.0)     # derived bounding box
        sipm_kw = (fiber=r, face_dir=(-1, 0, 0),
                   rel_pos=G4Coordinate((200.21, 0, 0), r), edge_length=6u"mm",
                   coupling_normal=(0, 0, 1), coupling_width=0.25u"mm")
        # scintillator as the coupling base (fiber_is_base=true) crashes GODDESS
        @test_throws ErrorException add_sipm!(b; name="s", sipm_kw...,
            coupling_pos=G4Coordinate((0, 0, 0), r))
        # ... and is caught for a hand-built entry too
        bad = SipmEntry(name="s", ref_volume="r", face_dir=(-1.0, 0.0, 0.0),
            rel_pos=(200.21, 0.0, 0.0), edge_length=6.0, fiber="r",
            coupling_normal=(0.0, 0.0, 1.0), coupling_pos=(0.0, 0.0, 0.0),
            coupling_width=0.25, fiber_is_base=true)
        @test_throws ErrorException G4ScintKit._validate_references(
            PlacementEntry[r, bad])

        # a direct-readout SiPM after its scintillator's wrapping is rejected
        add_wrapping!(b; scint=r)
        add_sipm!(b; name="s", sipm_kw..., coupling_pos=G4Coordinate((0, 0, 0.3775), "s"))
        @test_throws ErrorException to_manifest(b)
    end

    @testset "overlapping flats warn once per add_scint!, but are accepted" begin
        ring_kw = (rmin=10u"cm", rmax=20u"cm", thickness=1u"cm",
                   flat_width=8u"mm")             # each flat spans ~2.29°
        @test_logs RingShape(; ring_kw..., flats=[0.0, deg2rad(2)])  # constructing is silent
        b = ManifestBuilder(RingSpec())
        # @test_logs matches the whole log, so each warning fires exactly once
        @test_logs (:warn, r"'close'.*cut into each other") add_scint!(b; name="close",
            shape=:ring, ring_kw..., flats=[0.0, deg2rad(2)])
        @test_logs (:warn, r"cut into each other") add_scint!(b; name="wrap",
            shape=:ring, ring_kw..., flats=[deg2rad(359), deg2rad(1)])  # across 0°
        @test_logs add_scint!(b; name="apart", shape=:ring, ring_kw..., flats=[0.0, π / 2])
        @test length(b.placements) == 3
        # re-validation at to_manifest time does not warn again
        @test_logs G4ScintKit._validate_references(b.placements)
        # the same shape for another tile warns for that tile too
        @test_logs (:warn, r"'again'") add_scint!(b; name="again",
            shape=:ring, ring_kw..., flats=[0.0, deg2rad(2)])
    end

    @testset "add_scint!: shape=:name with the shape's keywords" begin
        b = ManifestBuilder(RingSpec())
        ring_kw = (rmin=10u"cm", rmax=20u"cm", thickness=1u"cm")
        r = add_scint!(b; name="r", shape=:ring, ring_kw..., flats=[0.0], flat_width=8u"mm",
                       pos=G4Coordinate((1.0, 2.0, 3.0), "world"), sensitive=false)
        @test r.shape == RingShape(; ring_kw..., flats=[0.0], flat_width=8u"mm")
        @test r.pos == (1.0, 2.0, 3.0) && !r.sensitive && r.mother == "world"
        box = add_scint!(b; name="box", dims=(1u"cm", 2, 3))          # default shape=:box
        @test box.shape == BoxShape((10.0, 2.0, 3.0))
        @test add_scint!(b; name="box2", shape=:box, dims=(10, 2, 3)).shape == box.shape
        @test length(b.placements) == 3

        msg(f) = try f(); "" catch e; sprint(showerror, e) end
        # an unknown shape lists the known ones
        m = msg(() -> add_scint!(b; name="x", shape=:hexagon, dims=(1, 1, 1)))
        @test occursin("unknown shape :hexagon", m) && occursin(":box, :ring", m)
        # a built shape is rejected, pointing at the keyword form
        m = msg(() -> add_scint!(b; name="x", shape=RingShape(; ring_kw...)))
        @test occursin("shape=:ring", m)
        # a misspelled placement keyword: named, with the valid keywords listed
        m = msg(() -> add_scint!(b; name="x", dims=(1, 1, 1), materal=:scint))
        @test occursin("`materal`", m) && occursin("material", m) &&
              occursin("for shape=:box: dims", m)
        # a misspelled ring keyword
        m = msg(() -> add_scint!(b; name="x", shape=:ring, rmn=10u"cm", rmax=20u"cm",
                                 thickness=1u"cm"))
        @test occursin("`rmn`", m) && occursin("pos", m) &&
              occursin("for shape=:ring: rmin, rmax, thickness, flats, flat_width", m)
        # a missing shape keyword
        @test occursin("needs `rmin`", msg(() -> add_scint!(b; name="x", shape=:ring,
                                                            rmax=20u"cm", thickness=1u"cm")))
        @test length(b.placements) == 3                  # nothing added by the failures
    end

    @testset "RingShape: an integer flats is a count of evenly spaced flats" begin
        kw = (rmin=100.0, rmax=200.0, thickness=10.0, flat_width=8.0)
        four = RingShape(; kw..., flats=4)
        @test four == RingShape(; kw..., flats=(0, π / 2, π, 3π / 2))
        @test four.flats === (0.0, π / 2, Float64(π), 3π / 2)  # bit-identical
        @test four.flats === Tuple(k * π / 2 for k in 0:3)     # RingSpec's old angles
        @test RingShape(; kw..., flats=1).flats === (0.0,)
        @test RingShape(; kw..., flats=0).flats === ()
        @test RingShape(rmin=100.0, rmax=200.0, thickness=10.0, flats=0).flats === ()
        @test_throws ErrorException RingShape(; kw..., flats=-1)
        # a bare non-integer number is neither a count nor a list: error, not one flat
        @test_throws ErrorException RingShape(; kw..., flats=4.0)
        @test_throws ErrorException RingShape(; kw..., flats=π / 2)
        @test_throws ErrorException RingShape(; kw..., flats=90u"°")
        @test RingShape(; kw..., flats=(π / 2,)).flats === (π / 2,)
        # shape errors raised through add_scint! name the failing tile
        b = ManifestBuilder(RingSpec())
        m = try add_scint!(b; name="ring_b", shape=:ring, rmin=100.0, rmax=200.0,
                           thickness=10.0, flats=4); "" catch err; err.msg end
        @test occursin("tile 'ring_b'", m) && occursin("flat_width", m)
        e(f) = sprint(write_manifest, GeometryManifest(placements=PlacementEntry[
            ScintEntry(name="r", material_file="x", shape=f)]))
        @test e(four) == e(RingShape(; kw..., flats=(0, π / 2, π, 3π / 2)))
    end

    @testset "scint_overlaps: a tile inside a ring's hole is not flagged" begin
        ring = ScintEntry(name="r", material_file="x",
            shape=RingShape(rmin=100.0, rmax=200.0, thickness=10.0))
        inner_box  = ScintEntry(name="b", dims=(100.0, 100.0, 10.0), material_file="x")
        inner_ring = ScintEntry(name="q", material_file="x",
            shape=RingShape(rmin=50.0, rmax=90.0, thickness=10.0))
        rim_box    = ScintEntry(name="c", dims=(100.0, 100.0, 10.0),
            pos=(150.0, 0.0, 0.0), material_file="x")
        rim_ring   = ScintEntry(name="d", material_file="x", pos=(150.0, 0.0, 0.0),
            shape=RingShape(rmin=20.0, rmax=60.0, thickness=10.0))
        ov(a, b) = scint_overlaps(GeometryManifest(placements=PlacementEntry[a, b]))
        @test isempty(ov(ring, inner_box))
        @test isempty(ov(inner_box, ring))
        @test isempty(ov(ring, inner_ring))
        @test length(ov(ring, rim_box)) == 1
        @test length(ov(ring, rim_ring)) == 1
    end

    @testset "add_fiber_path!: a fibre's mother is the ring only inside its material" begin
        b = ManifestBuilder(RingSpec())
        ring = add_scint!(b; name="ring", shape=:ring, rmin=100.0, rmax=200.0,
            thickness=10.0, flats=[0.0], flat_width=100.0)  # axis = world z; flat at x≈193.6
        mother(nm, a, z) = only(add_fiber_path!(b; name=nm, material="wls.properties",
            min_radius=10.0, waypoints=[G4Coordinate(a, "world"),
                                        G4Coordinate(z, "world")])).mother
        @test mother("hole", (-50, 0, -300), (-50, 0, 300)) == "world"     # through the hole
        @test mother("annulus", (150, -300, 0), (150, 300, 0)) == "ring"   # embedded in it
        @test mother("corner", (190, 190, -300), (190, 190, 300)) == "world"  # outside the rim
        @test mother("flat", (199, -1, -300), (199, -1, 300)) == "world"   # cut away by the flat
        @test mother("by_flat", (190, -1, -300), (190, -1, 300)) == "ring" # inside the flat
    end
end

@testset "fibre diameter override (manifest `diameter=`)" begin
    root   = default_goddess_root()
    fibdir = joinpath(root, "source", "MaterialProperties", "Fibre")
    y200   = joinpath(fibdir, "Kuraray_Y11-200_round_1mm.properties")
    q1     = joinpath(fibdir, "legacy", "Saint-Gobain_BCF-92_quadratic_1mm.properties")

    # The rescaled 0.7 mm file is gone: diameter is a geometry knob now.
    @test !haskey(G4ScintKit._FIBER_FILES, "y11-300-r07")
    @test !isfile(joinpath(fibdir, "Kuraray_Y11-300_round_0.7mm.properties"))

    @testset "fiber_cross_section reports the effective width" begin
        @test fiber_cross_section(y200) == (; profile = :round, width = 1.0u"mm")
        @test fiber_cross_section(y200; diameter = nothing).width == 1.0u"mm"
        @test fiber_cross_section(y200; diameter = 0.7u"mm") ==
              (; profile = :round, width = 0.7u"mm")
        @test fiber_cross_section(y200; diameter = 0.07u"cm").width ≈ 0.7u"mm"
        @test fiber_cross_section(y200; diameter = 0.7).width == 0.7u"mm"   # bare number = mm
        @test fiber_cross_section(q1; diameter = 2u"mm") ==
              (; profile = :quadratic, width = 2.0u"mm")
        @test_throws ErrorException fiber_cross_section(y200; diameter = 0.0u"mm")
        @test_throws ErrorException fiber_cross_section(y200; diameter = -1.0)
    end

    # Parse a FIBER line's `key=value` tokens (the C++ ManifestFile::Read view).
    fiber_kv(line) = Dict(split(tok, '='; limit = 2)[1] => split(tok, '='; limit = 2)[2]
                          for tok in split(line)[2:end])
    fiber_lines(m) = filter(startswith("FIBER"), split(sprint(write_manifest, m), '\n'))

    function smoke(; diameter = nothing)
        b = ManifestBuilder(_SmokeSpec())
        add_scint!(b; name = "s", dims = (50.0, 10.0, 1000.0))
        add_fiber_straight!(b; name = "f", mother = "s",
            start = G4Coordinate((0.0, 0.0, 500.0), "s"),
            stop  = G4Coordinate((0.0, 0.0, -500.0), "s"),
            glued = true, glue_thickness = 0.5, diameter = diameter)
        return to_manifest(b; setup_label = "smoke")
    end

    @testset "manifest round-trip without diameter (old format)" begin
        m  = smoke()
        f  = only(filter(p -> p isa FiberEntry, m.placements))
        @test isnan(f.diameter)
        ln = only(fiber_lines(m))
        @test !occursin("diameter=", ln)                  # omitted at default
        @test !haskey(fiber_kv(ln), "diameter")
    end

    @testset "manifest round-trip with diameter" begin
        for d in (0.7u"mm", 0.07u"cm", 0.7)
            m  = smoke(; diameter = d)
            f  = only(filter(p -> p isa FiberEntry, m.placements))
            @test f.diameter ≈ 0.7
            ln = only(fiber_lines(m))
            kv = fiber_kv(ln)
            @test parse(Float64, kv["diameter"]) == f.diameter   # %.17g round-trips
            # emitted after glue_thickness and before end_refl, as the C++ writer does
            @test occursin(r" glue_thickness=\S+ diameter=\S+ end_refl=", ln)
        end
        @test_throws ErrorException smoke(; diameter = 0.0u"mm")
    end

    @testset "path builder + bundled designs carry the knob" begin
        for S in (SingleBarSpec, MultiBarSpec)
            m0 = build_manifest(S())
            @test all(f -> isnan(f.diameter), fibers(m0))
            m7 = build_manifest(S(fiber_diameter = 0.7u"mm"))
            @test all(f -> f.diameter == 0.7, fibers(m7))
            @test count(startswith("FIBER"), split(sprint(write_manifest, m7), '\n')) ==
                  length(fibers(m7))
            @test all(ln -> occursin(" diameter=0.69999999999999996 ", ln), fiber_lines(m7))
            # SiPM sized from the effective width: n * d + 1 mm
            n = S === SingleBarSpec ? 2 : 4
            @test only(sipms(m7)).edge_length ≈ n * 0.7 + 1
            @test only(sipms(m0)).edge_length ≈ n * 1.0 + 1
        end
    end
end

end  # @testset "G4ScintKit"