using Geant4
using Geant4.SystemOfUnits
using Geant4.PhysicalConstants
using GeometryBasics, Printf, Downloads
drawing = get(ENV, "RICH_DRAW", "1") != "0"
if drawing
    using GLMakie
end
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

property(material, name) = Dict(optics["_dd_Materials_RichMaterials_" * material])[name]
mirror(name) = mirrors["_dd_Geometry_BeforeMagnetRegion_Rich1_lvRich1" * name]
if drawing
energies = range(1.5eV, 7.5eV, length=200)
fig = Figure(size=(1000, 400))
ax1 = Axis(fig[1,1], title="C₄F₁₀ refractive index", xlabel="Photon energy [eV]", ylabel="n - 1")
lines!(ax1, energies/eV, property("C4F10", "RINDEX").(energies) .- 1)
ax2 = Axis(fig[1,2], title="Mirror reflectivity", xlabel="Photon energy [eV]", ylabel="Reflectivity")
lines!(ax2, energies/eV, mirror("Mirror1CarbonFibreInnerLayerQ0").(energies), label="Spherical")
lines!(ax2, energies/eV, mirror("Mirror2Seg00").(energies), label="Flat")
axislegend(ax2, position=:lb)
ax3 = Axis(fig[1,3], title="Quantum efficiency", xlabel="Photon energy [eV]", ylabel="QE")
lines!(ax3, energies/eV, quantumEfficiency.(energies))
display(fig)
end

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
    guns::Dict{Int, CxxPtr{G4ParticleGun}}         ## particle gun of each thread
    lock::ReentrantLock
    particles::Vector{String}
    pmin::Float64
    pmax::Float64
    θmin::Float64
    θmax::Float64
end
function RICHGunGenerator(; particles=["pi+", "kaon+", "proton"], pmin=2GeV, pmax=100GeV, θmin=30mrad, θmax=250mrad)
    function init(data::GunData, ::Any)
        gun = move!(G4ParticleGun())
        SetParticlePosition(gun, G4ThreeVector(0, 0, 0))
        lock(data.lock) do
            data.guns[G4Threading!G4GetThreadId()] = gun
        end
    end
    function generate(evt::G4Event, data::GunData)::Nothing
        gun = data.guns[G4Threading!G4GetThreadId()]
        SetParticleByName(gun, rand(data.particles))
        mass = gun |> GetParticleDefinition |> GetPDGMass
        momentum = data.pmin * (data.pmax/data.pmin)^rand()
        cosθ = cos(data.θmin) - rand() * (cos(data.θmin) - cos(data.θmax))
        sinθ, ϕ = sqrt(1 - cosθ^2), 2π * rand()
        SetParticleEnergy(gun, sqrt(momentum^2 + mass^2) - mass)
        SetParticleMomentumDirection(gun, G4ThreeVector(sinθ * cos(ϕ), sinθ * sin(ϕ), cosθ))
        GeneratePrimaryVertex(gun, CxxPtr(evt))
    end
    G4JLPrimaryGenerator("RICHGun", GunData(Dict(), ReentrantLock(), particles, pmin, pmax, θmin, θmax);
                         init_method=init, generate_method=generate)
end

include(joinpath(@__DIR__, "RICHTracer.jl"))
include(joinpath(@__DIR__, "RICHTracerGPU.jl"))
using .RICHGPU

inline = get(ENV, "RICH_INLINE", "0") == "1"
gpu = if @isdefined(CUDA) && CUDA.functional()
    CUDABackend(always_inline = inline)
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

nthreads = parse(Int, get(ENV, "RICH_G4_THREADS", "0"))
@printf "Geant4 worker threads: %d\n" nthreads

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
    gpuTimes::Dict{Symbol, Float64}                ## time of each step of the GPU offload
    recordPaths::Bool                              ## record the event for the display
    primaryPath::Vector{Point3{Float64}}           ## points of the primary track
    eventPhotons::Vector{OpticalPhoton}            ## optical photons of the recorded events
    RICHSimData(; backend=nothing, batchSize=100) =
        new(:geant4, nothing, nothing, backend, batchSize, CxxPtr{G4ParticleDefinition}(C_NULL),
            CxxPtr{G4LogicalVolume}(C_NULL), OpticalPhoton[], OpticalPhoton[], 0, 0, 0, 0, 0.,
            Dict{Symbol, Float64}(), false, Point3{Float64}[], OpticalPhoton[])
end
function Base.merge!(x::RICHSimData, y::RICHSimData)
    x.nEvents += y.nEvents
    x.nBatches += y.nBatches
    x.nGenerated += y.nGenerated
    x.nDetected += y.nDetected
    x.offloadTime += y.offloadTime
    mergewith!(+, x.gpuTimes, y.gpuTimes)
    return x
end

function beginrun(run::G4Run, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.opticalphoton = FindParticle("opticalphoton")
    data.photocathode = GetVolume(G4LogicalVolumeStore!GetInstance(), prefix * "lvRichPMTPhCathode", false)
    data.nEvents, data.nBatches, data.nGenerated, data.nDetected, data.offloadTime = 0, 0, 0, 0, 0.
    empty!(data.pending)
    empty!(data.gpuTimes)
    return
end

toVec3(v) = Vec3{Float64}(x(v), y(v), z(v))
function stackaction(track::G4Track, app::G4JLApplication)::G4ClassificationOfNewTrack
    data = getSIMdata(app)
    GetParticleDefinition(track) == data.opticalphoton || return fUrgent
    data.nGenerated += 1
    data.mode == :geant4 && return fUrgent
    data.mode == :nophotons && return fKill
    push!(data.optphotons, OpticalPhoton(toVec3(GetPosition(track)[]), toVec3(GetMomentumDirection(track)[]),
                                         toVec3(GetPolarization(track)[]), GetTotalEnergy(track),
                                         GetGlobalTime(track), GetParentID(track) == 1))
    return fKill
end

function stepaction(step::G4Step, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    track = GetTrack(step)
    if data.recordPaths && GetTrackID(track) == 1
        isempty(data.primaryPath) && push!(data.primaryPath, Point3(toVec3(GetPosition(GetPreStepPoint(step))[])))
        push!(data.primaryPath, Point3(toVec3(GetPosition(GetPostStepPoint(step))[])))
    end
    data.mode == :geant4 || return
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

function propagatePhotons(backend, tracer::OpticalTracer{T}, photons::Vector{OpticalPhoton}, times) where T
    t = time_ns()
    states = [PhotonState{T}(p) for p in photons]
    lap!(times, :convert, nothing, t)
    hits = offload(backend, tracer, states; times)
    t = time_ns()
    n = count(i -> hits[i].detected && rand() < quantumEfficiency(photons[i].energy), eachindex(photons))
    lap!(times, :qe, nothing, t)
    return n
end
function flush!(data::RICHSimData)
    isempty(data.pending) && return
    data.offloadTime += @elapsed data.nDetected += propagatePhotons(data.backend, data.gputracer, data.pending, data.gpuTimes)
    data.nBatches += 1
    empty!(data.pending)
    return
end

function beginevent(evt::G4Event, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    empty!(data.optphotons)
    empty!(data.primaryPath)
    return
end

function endevent(evt::G4Event, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.nEvents += 1
    data.recordPaths && append!(data.eventPhotons, data.optphotons)
    if data.mode == :gpu
        append!(data.pending, data.optphotons)
        data.nEvents % data.batchSize == 0 && flush!(data)
    elseif data.mode in (:offload, :threads)
        data.offloadTime += @elapsed data.nDetected += propagatePhotons(data.tracer, data.optphotons; threaded = data.mode == :threads)
    end
    return
end

function endrun(run::G4Run, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.mode == :gpu && flush!(data)
    if app.nthreads > 0 && G4Threading!G4GetThreadId() < 0     ## master thread
        foldl(merge!, app.simdata[2:end]; init=data)
    end
    return
end

setall!(app; kwargs...) = foreach(d -> foreach(((k, v),) -> setproperty!(d, k, v), pairs(kwargs)), app.simdata)

app = G4JLApplication(; detector = Rich1Detector(worldPV),
                        simdata = RICHSimData(backend = gpu, batchSize = parse(Int, get(ENV, "RICH_BATCH", "100"))),
                        generator = RICHGunGenerator(),
                        nthreads = nthreads,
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
setall!(app; tracer = buildTracer(Float64))
isnothing(gpu) || setall!(app; gputracer = todevice(gpu, buildTracer(T)))

if !isnothing(gpu)
    photon = OpticalPhoton(Vec3(0., 0., 1.5m), Vec3(0., 0., 1.), Vec3(1., 0., 0.), 3eV, 0., true)
    offload(gpu, data.gputracer, [PhotonState{T}(photon)])
end
@printf "Geom4hep model with %d volumes, %d materials with optical properties, %d mirrors\n" length(data.tracer.surface) count(present, keys(optics)) count(present, keys(mirrors))

const displayPattern = r"Mirror1CarbonFibreInnerLayer|Mirror2Seg\d\d|Rich1GQuartzW|Rich1PhDetSupFrame|lvUX851(Cyl|Cone|Win)"
function setVisibility!(lv, visited=Set{String}())
    name = String(GetName(lv))
    name in visited && return
    push!(visited, name)
    if occursin(r"Mirror1CarbonFibreInnerLayer|Mirror2Seg\d\d", name)
        SetVisAttributes(lv, G4VisAttributes(true, G4Colour(0.6, 0.7, 0.8, 1.0)))
    elseif !occursin(displayPattern, name)
        SetVisAttributes(lv, G4VisAttributes(false))
        for i in 0:Int(GetNoDaughters(lv))-1
            setVisibility!(GetLogicalVolume(GetDaughter(lv, i))[], visited)
        end
    end
end
setVisibility!(worldLV)

function drawRich1!(s; kwargs...)
    draw!(s, worldLV; kwargs...)
    cam3d!(s.scene; eyeposition=Vec3f(-5m, 0.5m, 1.6m), lookat=Vec3f(0, 0, 1.6m), upvector=Vec3f(0, 1, 0), center=false)
end

if drawing
gd = app.generator.data
saved = (gd.particles, gd.pmin, gd.pmax, gd.θmin, gd.θmax)
gd.particles, gd.pmin, gd.pmax, gd.θmin, gd.θmax = ["pi+"], 20GeV, 20GeV, 150mrad, 150mrad
setall!(app; mode = :offload, recordPaths = true)
foreach(d -> empty!(d.eventPhotons), app.simdata)
beamOn(app, 1)
setall!(app; recordPaths = false)
gd.particles, gd.pmin, gd.pmax, gd.θmin, gd.θmax = saved
evt = app.simdata[findlast(d -> !isempty(d.eventPhotons), app.simdata)]   ## the thread of the event

paths, hits = Vector{Point3{Float64}}[], Point3{Float64}[]
for photon in evt.eventPhotons
    path = Point3{Float64}[]
    hit = propagate(data.tracer, photon; path)
    if !isnothing(hit) && rand() < quantumEfficiency(photon.energy)
        push!(paths, path)
        push!(hits, hit)
    end
end
@printf "%d optical photons, %d detected\n" length(evt.eventPhotons) length(hits)

fig = Figure(size=(1000, 900))
s = LScene(fig[1,1], show_axis=false)
drawRich1!(s; transparency=true, alpha=0.3)
lines!(s, evt.primaryPath, color=:red, linewidth=2)
for path in paths
    lines!(s, path, color=(:blue, 0.4), linewidth=1)
end
scatter!(s, hits, markersize=6, color=:yellow)
display(fig)
end

modes = [:nophotons, :geant4, :offload]
nthreads == 0 && Threads.nthreads() > 1 && push!(modes, :threads)
isnothing(gpu) || push!(modes, :gpu)
nevents = parse(Int, get(ENV, "RICH_EVENTS", nthreads > 0 ? "10000" : "2000"))
results = Dict{Symbol, NamedTuple}()
for mode in modes
    setall!(app; mode)
    beamOn(app, 10)
    time = @elapsed beamOn(app, nevents)
    results[mode] = (time = time, generated = data.nGenerated, detected = data.nDetected, offload = data.offloadTime,
                     batches = data.nBatches, steps = copy(data.gpuTimes))
    mode == :gpu && @printf "GPU: %d photons in %d batches\n" data.nGenerated data.nBatches
end

@printf "%-8s %10s %9s %9s %10s\n" "mode" "generated" "detected" "per event" "detected/generated"
for mode in filter(!=(:nophotons), modes)
    r = results[mode]
    @printf "%-8s %10d %9d %9.1f %9.2f ± %.2f %%\n" mode r.generated r.detected r.detected/nevents 100r.detected/r.generated 100sqrt(r.detected)/r.generated
end

g4 = results[:geant4]
rest = results[:nophotons].time                                    ## Geant4 without the photons
g4PerPhoton = (g4.time - rest) / g4.generated
@printf "Geant4 without the optical photons: %.2f s for %d events (%d Geant4 threads, %d Julia threads)\n" rest nevents nthreads Threads.nthreads()
@printf "%-8s %8s %12s %12s %8s %8s\n" "mode" "run [s]" "photons [s]" "per photon" "run" "photons"
for mode in filter(!=(:nophotons), modes)
    r = results[mode]
    tphotons = r.time - rest
    @printf "%-8s %8.2f %12.2f %9.2f µs %7.1fx %7.1fx\n" mode r.time tphotons 1e6tphotons/r.generated g4.time/r.time g4PerPhoton/(tphotons/r.generated)
end

if :gpu in modes
    r = results[:gpu]
    @printf "GPU mode: %d photons in %d batches, times summed over %d thread(s)\n" r.generated r.batches max(nthreads, 1)
    @printf "%-28s %9s %12s %8s\n" "step" "time [s]" "per photon" "share"
    for (key, label) in (:convert => "conversion of the photons", :copyin => "copy to the GPU", :kernel => "kernel",
                         :copyout => "copy from the GPU", :qe => "quantum efficiency")
        t = get(r.steps, key, 0.0)
        @printf "%-28s %9.2f %9.2f µs %7.1f%%\n" label t 1e6t/r.generated 100t/r.offload
    end
    @printf "%-28s %9.2f %9.2f µs\n" "total in the offload" r.offload 1e6r.offload/r.generated
    @printf "%-28s %9.2f %9.2f µs\n" "photons (wall clock)" r.time - rest 1e6(r.time - rest)/r.generated
end
