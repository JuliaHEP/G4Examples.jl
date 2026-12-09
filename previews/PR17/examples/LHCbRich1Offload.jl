using Geant4
using Geant4.SystemOfUnits
using Geant4.PhysicalConstants
using GeometryBasics, Printf, Downloads
using KernelAbstractions
if Sys.isapple()
    using Metal
else
    using CUDA
end

url = "https://raw.githubusercontent.com/JuliaHEP/Geant4.jl/master/docs/src/examples/LHCb_Upgrade_fullLHCb.gdml"
lhcbfile = joinpath(tempdir(), "LHCb_Upgrade_fullLHCb.gdml")
function downloadWithRetry(url, file; attempts=5)
    for attempt in 1:attempts
        try
            tmp = Downloads.download(url, file * ".part")
            return mv(tmp, file; force=true)
        catch e
            attempt == attempts && rethrow()
            @warn "Download of $url failed (attempt $attempt of $attempts), retrying" exception=e
            sleep(10 * attempt)
        end
    end
end
isfile(lhcbfile) || downloadWithRetry(url, lhcbfile)
gdml = replace(read(lhcbfile, String), r"<opticalsurface [^>]*type=\"1\"[^>]*>.*?</opticalsurface>"s =>
               s -> replace(s, r"\s*<property name=\"(?:REFLECTIVITY|EFFICIENCY)\"[^>]*/>" => ""))
rich1file = joinpath(tempdir(), "LHCb_Rich1.gdml")
write(rich1file, gdml);

stripsuffix(name) = replace(name, r"0x[0-9a-f]+$" => "")
function gdmlmatrix(gdml, ref)
    mx = match(Regex("<matrix [^>]*name=\"$(ref)\"[^>]*/>"), gdml).match
    values = parse.(Float64, split(match(r"values=\"([^\"]*)\"", mx)[1]))
    return values[1:2:end], values[2:2:end]           ## (energies, values)
end
function interpolate((xs, ys), x)
    i = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    f = clamp((x - xs[i]) / (xs[i+1] - xs[i]), 0, 1)
    return ys[i] * (1 - f) + ys[i+1] * f
end

function materialOptics(gdml)
    optics = Dict{String, Vector{Pair{String, Function}}}()
    for m in eachmatch(r"<material [^>]*name=\"([^\"]*)\"[^>]*>(.*?)</material>"s, gdml)
        props = Dict(p[1] => p[2] for p in eachmatch(r"<property name=\"([A-Z]+)\" ref=\"([^\"]*)\"", m[2]))
        haskey(props, "RINDEX") || continue
        optics[stripsuffix(m[1])] = [prop => (E -> interpolate(table, E))
                                     for prop in ("RINDEX", "ABSLENGTH") if haskey(props, prop)
                                     for table in (gdmlmatrix(gdml, props[prop]),)]
    end
    return optics
end

function mirrorReflectivities(gdml; pattern=r"Rich1Mirror")
    lvof = Dict(m[1] => m[2] for m in eachmatch(r"<physvol [^>]*name=\"([^\"]*)\"[^>]*>\s*<volumeref ref=\"([^\"]*)\"", gdml))
    mirrors = Dict{String, Function}()
    for m in eachmatch(r"<bordersurface [^>]*surfaceproperty=\"([^\"]*)\"[^>]*>(.*?)</bordersurface>"s, gdml)
        occursin(pattern, m[1]) || continue
        surface = match(Regex("<opticalsurface [^>]*name=\"$(m[1])\"[^>]*>(.*?)</opticalsurface>", "s"), gdml)[1]
        ref = match(r"<property name=\"REFLECTIVITY\" ref=\"([^\"]*)\"", surface)[1]
        table = gdmlmatrix(gdml, ref)
        pv = collect(eachmatch(r"<physvolref ref=\"([^\"]*)\"", m[2]))[2][1]
        mirrors[stripsuffix(lvof[pv])] = E -> interpolate(table, E)
    end
    return mirrors
end

optics = materialOptics(gdml)
mirrors = mirrorReflectivities(gdml)
@printf "%d materials with a refractive index, %d mirrors\n" length(optics) length(mirrors)

const qeTable = ([200., 230., 260., 300., 350., 400., 450., 500., 550., 600., 650.] .* nm,
                 [0.0, 0.20, 0.30, 0.34, 0.35, 0.32, 0.25, 0.15, 0.07, 0.02, 0.0])
quantumEfficiency(energy) = interpolate(qeTable, h_Planck * c_light / energy)

parser = G4GDMLParser()
try
    Read(parser, rich1file, false)
catch e
    @info "Ignored exception while reading $(rich1file): $e"
end
const prefix = "_dd_Geometry_BeforeMagnetRegion_Rich1_"
master = GetVolume(G4LogicalVolumeStore!GetInstance(), prefix * "lvRich1Master", false)
worldLV = G4LogicalVolume(move!(G4Box("World", 1.5m, 3m, 3m)), GetMaterial(master), "World")
G4PVPlacement(nothing, G4ThreeVector(0, 0, 1.5m), master[], "Rich1Master", worldLV, false, 0, false)
worldPV = G4PVPlacement(nothing, G4ThreeVector(), worldLV, "World", nothing, false, 0, false)

struct Rich1Detector <: G4JLDetector
    world::G4PVPlacement
end
construct(det::Rich1Detector)::CxxPtr{G4VPhysicalVolume} = det.world
Geant4.getConstructor(::Rich1Detector) = construct

struct Rich1Physics <: G4VUserPhysicsList
    function Rich1Physics(verbose)
        pl = FTFP_BERT(verbose)
        RegisterPhysics(pl, move!(G4OpticalPhysics(verbose)))
        return pl
    end
end

mutable struct GunData <: G4JLGeneratorData
    gun::Union{Nothing, CxxPtr{G4ParticleGun}}
end
function RICHGunGenerator(; particles=["pi+", "kaon+", "proton"], pmin=2GeV, pmax=100GeV, θmin=30mrad, θmax=250mrad)
    function init(data::GunData, ::Any)
        data.gun = move!(G4ParticleGun())
        SetParticlePosition(data.gun, G4ThreeVector(0, 0, 0))
    end
    function generate(evt::G4Event, data::GunData)::Nothing
        gun = data.gun
        SetParticleByName(gun, rand(particles))
        mass = gun |> GetParticleDefinition |> GetPDGMass
        momentum = pmin * (pmax/pmin)^rand()
        cosθ = cos(θmin) - rand() * (cos(θmin) - cos(θmax))
        sinθ, ϕ = sqrt(1 - cosθ^2), 2π * rand()
        SetParticleEnergy(gun, sqrt(momentum^2 + mass^2) - mass)
        SetParticleMomentumDirection(gun, G4ThreeVector(sinθ * cos(ϕ), sinθ * sin(ϕ), cosθ))
        GeneratePrimaryVertex(gun, CxxPtr(evt))
    end
    G4JLPrimaryGenerator("RICHGun", GunData(nothing); init_method=init, generate_method=generate)
end

include(joinpath(@__DIR__, "RICHTracer.jl"))
include(joinpath(@__DIR__, "RICHTracerGPU.jl"))
using .RICHGPU

gpu = if @isdefined(CUDA) && CUDA.functional()
    CUDABackend()
elseif @isdefined(Metal) && Metal.functional()
    MetalBackend()
else
    nothing
end
T = get(ENV, "RICH_GPU_PRECISION", "Float32") == "Float64" ? Float64 : Float32
if T == Float64 && !(@isdefined(CUDA) && gpu isa CUDABackend)
    @warn "Float64 is only supported on NVIDIA GPUs: using Float32"
    T = Float32
end
@printf "GPU: %s, precision: %s, Julia threads: %d\n" something(gpu, "none") T Threads.nthreads()

import Geom4hep
T == Float32 && !isdefined(Geom4hep, :recenter) &&
    @warn "This version of Geom4hep is not precise in Float32 for the large spheres of the RICH1 mirrors: update it"

mutable struct RICHSimData <: G4JLSimulationData
    mode::Symbol
    tracer::Union{Nothing, OpticalTracer}
    gputracer::Any                                 ## the tracer on the GPU (if there is one)
    backend::Any                                   ## the KernelAbstractions backend of the GPU
    batchSize::Int                                 ## number of events per offload to the GPU
    opticalphoton::CxxPtr{G4ParticleDefinition}
    photocathode::CxxPtr{G4LogicalVolume}
    optphotons::Vector{OpticalPhoton}              ## photons of the event, in offload modes
    pending::Vector{OpticalPhoton}                 ## photons of the current batch, in the GPU mode
    nEvents::Int                                   ## events of the run
    nBatches::Int                                  ## batches offloaded to the GPU in the run
    nGenerated::Int                                ## optical photons generated in the run
    nDetected::Int                                 ## optical photons detected in the run
    offloadTime::Float64                           ## time spent in the propagator
    RICHSimData(; backend=nothing, batchSize=100) =
        new(:geant4, nothing, nothing, backend, batchSize, CxxPtr{G4ParticleDefinition}(C_NULL),
            CxxPtr{G4LogicalVolume}(C_NULL), OpticalPhoton[], OpticalPhoton[], 0, 0, 0, 0, 0.)
end

function beginrun(run::G4Run, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.opticalphoton = FindParticle("opticalphoton")
    data.photocathode = GetVolume(G4LogicalVolumeStore!GetInstance(), prefix * "lvRichPMTPhCathode", false)
    data.nEvents, data.nBatches, data.nGenerated, data.nDetected, data.offloadTime = 0, 0, 0, 0, 0.
    empty!(data.pending)
    return
end

toVec3(v) = Vec3{Float64}(x(v), y(v), z(v))
function stackaction(track::G4Track, app::G4JLApplication)::G4ClassificationOfNewTrack
    data = getSIMdata(app)
    GetParticleDefinition(track) == data.opticalphoton || return fUrgent
    data.nGenerated += 1
    data.mode == :geant4 && return fUrgent
    push!(data.optphotons, OpticalPhoton(toVec3(GetPosition(track)[]), toVec3(GetMomentumDirection(track)[]),
                                         toVec3(GetPolarization(track)[]), GetTotalEnergy(track),
                                         GetGlobalTime(track), GetParentID(track) == 1))
    return fKill
end

function stepaction(step::G4Step, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.mode == :geant4 || return
    track = GetTrack(step)
    GetParticleDefinition(track) == data.opticalphoton || return
    post = GetPostStepPoint(step)
    GetStepStatus(post) == fGeomBoundary || return
    pv = GetPhysicalVolume(post)
    (pv != C_NULL && GetLogicalVolume(pv) == data.photocathode) || return
    SetTrackStatus(track, fStopAndKill)
    rand() < quantumEfficiency(GetTotalEnergy(track)) && (data.nDetected += 1)
    return
end

function propagatePhotons(tracer::OpticalTracer, photons::Vector{OpticalPhoton}; threaded=false)
    reached = Vector{Bool}(undef, length(photons))
    if threaded
        chunks = Iterators.partition(eachindex(photons), max(1, cld(length(photons), Threads.nthreads())))
        @sync for chunk in chunks
            Threads.@spawn for i in chunk
                reached[i] = !isnothing(propagate(tracer, photons[i]))
            end
        end
    else
        for i in eachindex(photons)
            reached[i] = !isnothing(propagate(tracer, photons[i]))
        end
    end
    return count(i -> reached[i] && rand() < quantumEfficiency(photons[i].energy), eachindex(photons))
end

function propagatePhotons(backend, tracer::OpticalTracer{T}, photons::Vector{OpticalPhoton}) where T
    hits = offload(backend, tracer, [PhotonState{T}(p) for p in photons])
    return count(i -> hits[i].detected && rand() < quantumEfficiency(photons[i].energy), eachindex(photons))
end
function flush!(data::RICHSimData)
    isempty(data.pending) && return
    data.offloadTime += @elapsed data.nDetected += propagatePhotons(data.backend, data.gputracer, data.pending)
    data.nBatches += 1
    empty!(data.pending)
    return
end

function beginevent(evt::G4Event, app::G4JLApplication)::Nothing
    empty!(getSIMdata(app).optphotons)
    return
end

function endevent(evt::G4Event, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.nEvents += 1
    if data.mode == :gpu
        append!(data.pending, data.optphotons)
        data.nEvents % data.batchSize == 0 && flush!(data)
    elseif data.mode != :geant4
        data.offloadTime += @elapsed data.nDetected += propagatePhotons(data.tracer, data.optphotons; threaded = data.mode == :threads)
    end
    return
end

function endrun(run::G4Run, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.mode == :gpu && flush!(data)
    return
end

app = G4JLApplication(; detector = Rich1Detector(worldPV),
                        simdata = RICHSimData(backend = gpu),
                        generator = RICHGunGenerator(),
                        nthreads = 0,
                        physics_type = Rich1Physics,
                        stackaction_method = stackaction,
                        stepaction_method = stepaction,
                        begineventaction_method = beginevent,
                        endeventaction_method = endevent,
                        beginrunaction_method = beginrun,
                        endrunaction_method = endrun
                      );

configure(app)
initialize(app)

data = getSIMdata(app)
exported = exportGDML()
present(name) = occursin("name=\"$name\"", read(exported, String))
buildTracer(FT) = OpticalTracer{FT}(exported;
                      optics = filter(p -> present(p.first), optics),
                      energies = range(1.5eV, 7.5eV, length=241),
                      mirrors = filter(p -> present(p.first), mirrors),
                      detectors = [prefix * "lvRichPMTPhCathode"])
data.tracer = buildTracer(Float64)
isnothing(gpu) || (data.gputracer = todevice(gpu, buildTracer(T)))
@printf "Geom4hep model with %d volumes, %d materials with optical properties, %d mirrors\n" length(data.tracer.surface) count(present, keys(optics)) count(present, keys(mirrors))

modes = [:geant4, :offload]
Threads.nthreads() > 1 && push!(modes, :threads)
isnothing(gpu) || push!(modes, :gpu)
nevents = 10000
results = Dict{Symbol, NamedTuple}()
for mode in modes
    data.mode = mode
    beamOn(app, 10)
    time = @elapsed beamOn(app, nevents)
    results[mode] = (time = time, generated = data.nGenerated, detected = data.nDetected, offload = data.offloadTime)
    mode == :gpu && @printf "GPU: %d photons in %d batches\n" data.nGenerated data.nBatches
end

@printf "%-8s %10s %9s %9s %10s\n" "mode" "generated" "detected" "per event" "detected/generated"
for mode in modes
    r = results[mode]
    @printf "%-8s %10d %9d %9.1f %9.2f ± %.2f %%\n" mode r.generated r.detected r.detected/nevents 100r.detected/r.generated 100sqrt(r.detected)/r.generated
end

g4 = results[:geant4]
rest = results[:offload].time - results[:offload].offload          ## Geant4 without the photons
g4PerPhoton = (g4.time - rest) / g4.generated
@printf "Geant4 without the optical photons: %.2f s for %d events (%d threads available)\n" rest nevents Threads.nthreads()
@printf "%-8s %8s %12s %12s %8s %8s\n" "mode" "run [s]" "photons [s]" "per photon" "run" "photons"
for mode in modes
    r = results[mode]
    tphotons = mode == :geant4 ? r.time - rest : r.offload
    @printf "%-8s %8.2f %12.2f %9.2f µs %7.1fx %7.1fx\n" mode r.time tphotons 1e6tphotons/r.generated g4.time/r.time g4PerPhoton/(tphotons/r.generated)
end
