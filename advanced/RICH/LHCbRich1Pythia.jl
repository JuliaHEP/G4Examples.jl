using Geant4
using Geant4.SystemOfUnits
using Geant4.PhysicalConstants
import PYTHIA8
using FHist, GeometryBasics, Printf, Downloads
using LinearAlgebra: dot, normalize, norm      ## Geant4 also exports `dot`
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
gdml = read(lhcbfile, String)
rich1file = joinpath(tempdir(), "LHCb_Rich1.gdml")
write(rich1file, replace(gdml, r"<opticalsurface [^>]*type=\"1\"[^>]*>.*?</opticalsurface>"s =>
                         s -> replace(s, r"\s*<property name=\"(?:REFLECTIVITY|EFFICIENCY)\"[^>]*/>" => "")));

function matrixTable(gdml, ref)
    mx = match(Regex("<matrix [^>]*name=\"$(ref)\"[^>]*/>"), gdml).match
    values = parse.(Float64, split(match(r"values=\"([^\"]*)\"", mx)[1]))
    return values[1:2:end], values[2:2:end]           ## (energies, values)
end
function gdmlmatrix(gdml, element, name, property)
    m = match(Regex("<$element [^>]*name=\"$(name)[^\"]*\"[^>]*>(.*?)</$element>", "s"), gdml)
    return matrixTable(gdml, match(Regex("<property name=\"$(property)\" ref=\"([^\"]*)\""), m[1])[1])
end
function interpolate((xs, ys), x)
    i = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    f = clamp((x - xs[i]) / (xs[i+1] - xs[i]), 0, 1)
    return ys[i] * (1 - f) + ys[i+1] * f
end
c4f10RIndex = gdmlmatrix(gdml, "material", "_dd_Materials_RichMaterials_C4F10", "RINDEX")
const qeTable = ([200., 230., 260., 300., 350., 400., 450., 500., 550., 600., 650.] .* nm,
                 [0.0, 0.20, 0.30, 0.34, 0.35, 0.32, 0.25, 0.15, 0.07, 0.02, 0.0])
quantumEfficiency(energy) = interpolate(qeTable, h_Planck * c_light / energy)

stripsuffix(name) = replace(name, r"0x[0-9a-f]+$" => "")
function materialOptics(gdml)
    optics = Dict{String, Vector{Pair{String, Function}}}()
    for m in eachmatch(r"<material [^>]*name=\"([^\"]*)\"[^>]*>(.*?)</material>"s, gdml)
        props = Dict(p[1] => p[2] for p in eachmatch(r"<property name=\"([A-Z]+)\" ref=\"([^\"]*)\"", m[2]))
        haskey(props, "RINDEX") || continue
        optics[stripsuffix(m[1])] = [prop => (E -> interpolate(table, E))
                                     for prop in ("RINDEX", "ABSLENGTH") if haskey(props, prop)
                                     for table in (matrixTable(gdml, props[prop]),)]
    end
    return optics
end
function mirrorReflectivities(gdml; pattern=r"Rich1Mirror")
    lvof = Dict(m[1] => m[2] for m in eachmatch(r"<physvol [^>]*name=\"([^\"]*)\"[^>]*>\s*<volumeref ref=\"([^\"]*)\"", gdml))
    mirrors = Dict{String, Function}()
    for m in eachmatch(r"<bordersurface [^>]*surfaceproperty=\"([^\"]*)\"[^>]*>(.*?)</bordersurface>"s, gdml)
        occursin(pattern, m[1]) || continue
        surface = match(Regex("<opticalsurface [^>]*name=\"$(m[1])\"[^>]*>(.*?)</opticalsurface>", "s"), gdml)[1]
        table = matrixTable(gdml, match(r"<property name=\"REFLECTIVITY\" ref=\"([^\"]*)\"", surface)[1])
        pv = collect(eachmatch(r"<physvolref ref=\"([^\"]*)\"", m[2]))[2][1]
        mirrors[stripsuffix(lvof[pv])] = E -> interpolate(table, E)
    end
    return mirrors
end
optics = materialOptics(gdml)
mirrorOptics = mirrorReflectivities(gdml)
@printf "%d materials with a refractive index, %d mirrors\n" length(optics) length(mirrorOptics)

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

rich1 = Rich1Detector(worldPV)

struct Placement
    name::String
    solid::CxxPtr{G4VSolid}
    R::Mat3{Float64}               ## rotation in the world
    T::Vec3{Float64}               ## translation in the world
end
rotation(r) = Mat3{Float64}(xx(r), yx(r), zx(r), xy(r), yy(r), zy(r), xz(r), yz(r), zz(r))  ## by columns
vector(v) = Vec3{Float64}(x(v), y(v), z(v))

function findPlacements(lv, pattern, R=one(Mat3{Float64}), T=zero(Vec3{Float64}), found=Placement[])
    name = String(GetName(lv))
    if occursin(pattern, name)
        push!(found, Placement(name, GetSolid(lv), R, T))
    else
        for i in 0:Int(GetNoDaughters(lv))-1
            pv = GetDaughter(lv, i)[]
            findPlacements(GetLogicalVolume(pv)[], pattern, R * rotation(GetObjectRotationValue(pv)),
                           R * vector(GetObjectTranslation(pv)) + T, found)
        end
    end
    return found
end

struct SphericalMirror
    name::String
    centre::Vec3{Float64}          ## centre of curvature
    radius::Float64
    point::Vec3{Float64}           ## centre of the surface
end

function sphere(solid)                             ## the G4Sphere of a solid, or of a boolean solid
    type = String(GetEntityType(solid[]))
    type == "G4Sphere" && return CxxRef{G4Sphere}(solid)
    endswith(type, "Solid") && return sphere(GetConstituentSolid(CxxRef{G4BooleanSolid}(solid), 0))
    error("$type is not a sphere")
end

function SphericalMirror(p::Placement)
    s = sphere(p.solid)
    θ = GetStartThetaAngle(s) + GetDeltaThetaAngle(s)/2
    ϕ = GetStartPhiAngle(s) + GetDeltaPhiAngle(s)/2
    rmin = GetInnerRadius(s)
    point = rmin * Vec3(sin(θ)*cos(ϕ), sin(θ)*sin(ϕ), cos(θ))
    return SphericalMirror(replace(p.name, prefix => ""), p.T, rmin, p.R * point + p.T)
end

mirrors = SphericalMirror.(findPlacements(worldLV, r"Mirror1CarbonFibreInnerLayerQ\d|Mirror2Seg\d+"))
const sphericalMirrors = filter(m -> occursin("Mirror1", m.name), mirrors)   ## const: used in every reconstruction
const flatMirrors = filter(m -> occursin("Mirror2", m.name), mirrors)
@printf "%d spherical mirrors, %d flat mirrors\n" length(sphericalMirrors) length(flatMirrors)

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

struct Rich1Physics <: G4VUserPhysicsList
    function Rich1Physics(verbose)
        pl = FTFP_BERT(verbose)
        RegisterPhysics(pl, move!(G4OpticalPhysics(verbose)))
        return pl
    end
end

mutable struct PythiaData <: G4JLGeneratorData
    pythias::Dict{Int, Any}                        ## PYTHIA8.Pythia instance of each thread
    lock::ReentrantLock
    settings::Vector{String}
    θmax::Float64
    seed::Int
end
function PythiaGenerator(settings; θmax=400mrad, seed=12345)
    function init(data::PythiaData, ::Any)
        tid = G4Threading!G4GetThreadId()
        pythia = PYTHIA8.Pythia("", false)         ## no banner
        for s in [data.settings; "Print:quiet = on"; "Random:setSeed = on"; "Random:seed = $(data.seed + tid + 1)"]
            pythia << s
        end
        PYTHIA8.init(pythia) || error("PYTHIA8 initialization failed")
        lock(data.lock) do
            data.pythias[tid] = pythia
        end
    end
    function generate(evt::G4Event, data::PythiaData)::Nothing
        pythia = data.pythias[G4Threading!G4GetThreadId()]
        while !PYTHIA8.next(pythia) end            ## retry the (rare) failed events
        for p in PYTHIA8.event(pythia)
            PYTHIA8.isFinal(p) || continue
            PYTHIA8.idAbs(p) in (12, 14, 16) && continue                                ## neutrinos
            px, py, pz = PYTHIA8.px(p), PYTHIA8.py(p), PYTHIA8.pz(p)
            atan(hypot(px, py), pz) < data.θmax || continue
            vertex = G4PrimaryVertex(G4ThreeVector(PYTHIA8.xProd(p)mm, PYTHIA8.yProd(p)mm, PYTHIA8.zProd(p)mm),
                                     PYTHIA8.tProd(p)mm/c_light)
            SetPrimary(vertex, move!(G4PrimaryParticle(PYTHIA8.id(p), px*GeV, py*GeV, pz*GeV)))
            AddPrimaryVertex(evt, move!(vertex))   ## Geant4 takes the ownership of the vertex
        end
    end
    G4JLPrimaryGenerator("PYTHIA8", PythiaData(Dict(), ReentrantLock(), settings, θmax, seed);
                         init_method=init, generate_method=generate)
end

generator = PythiaGenerator(["Beams:idA = 2212", "Beams:idB = 2212", "Beams:eCM = 13600.",
                             "HardQCD:hardbbbar = on", "PhaseSpace:pTHatMin = 1.",
                             "ParticleDecays:limitTau0 = on", "ParticleDecays:tau0Max = 10."])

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
mode = Symbol(get(ENV, "RICH_MODE", isnothing(gpu) ? "geant4" : "gpu"))
mode in (:geant4, :offload, :gpu) || error("unknown RICH_MODE $mode")
mode == :gpu && isnothing(gpu) && error("RICH_MODE=gpu but there is no GPU")
@printf "Mode: %s, GPU: %s, precision: %s\n" mode something(gpu, "none") T

struct Hit
    position::Point3{Float64}
    energy::Float64
    direction::Vec3{Float64}       ## direction at the emission point
    track::Int                     ## ID of the track that emitted the photon
end
mutable struct GasPath
    particle::String
    mass::Float64
    momentum::Float64
    direction::Vec3{Float64}
    length::Float64
    centre::Vec3{Float64}          ## ∑ (centre of step) × (step length)
end
struct Track
    id::Int                        ## Geant4 track ID
    particle::String
    mass::Float64
    momentum::Float64
    direction::Vec3{Float64}
    emission::Vec3{Float64}        ## centre of the path in the gas
end
struct Photon
    track::Int                     ## index of the track in the tracks of the run
    θc::Float64                    ## reconstructed Cherenkov angle
    θtrue::Float64                 ## true angle with the track (NaN if emitted by another track)
    energy::Float64
    own::Bool                      ## emitted by the track
end

mutable struct RICHSimData <: G4JLSimulationData
    ##---Settings-----------------------------------------------------------------------------------
    mode::Symbol                                   ## :geant4, :offload or :gpu
    tracer::Union{Nothing, OpticalTracer}          ## the tracer on the CPU
    gputracer::Any                                 ## the tracer on the GPU
    backend::Any                                   ## the KernelAbstractions backend of the GPU
    ##---Cached pointers----------------------------------------------------------------------------
    opticalphoton::CxxPtr{G4ParticleDefinition}
    photocathode::CxxPtr{G4LogicalVolume}
    gases::Vector{CxxPtr{G4Material}}             ## radiator gases
    ##---Event data---------------------------------------------------------------------------------
    hits::Vector{Hit}
    gasPaths::Dict{Int, GasPath}                   ## paths in the gas of the primary charged tracks
    points::Dict{Int, Vector{Point3{Float64}}}    ## points of each track, when recordPaths is true
    detected::Set{Int}                             ## IDs of the tracks of detected photons
    recordPaths::Bool
    optphotons::Vector{OpticalPhoton}              ## optical photons of the event, in the offload modes
    parents::Vector{Int}                           ## ID of the track that emitted each photon
    ##---Run data-----------------------------------------------------------------------------------
    nevents::Int
    nGenerated::Int                                ## optical photons generated
    offloadTime::Float64                           ## time spent in the propagator
    tracks::Vector{Track}
    photons::Vector{Photon}
    RICHSimData(; mode=:geant4, backend=nothing) =
        new(mode, nothing, nothing, backend, CxxPtr{G4ParticleDefinition}(C_NULL), CxxPtr{G4LogicalVolume}(C_NULL),
            [], Hit[], Dict(), Dict(), Set{Int}(), false, OpticalPhoton[], Int[], 0, 0, 0., Track[], Photon[])
end
function Base.merge!(x::RICHSimData, y::RICHSimData)
    offset = length(x.tracks)
    x.nevents += y.nevents
    x.nGenerated += y.nGenerated
    x.offloadTime += y.offloadTime
    append!(x.tracks, y.tracks)
    append!(x.photons, (Photon(p.track + offset, p.θc, p.θtrue, p.energy, p.own) for p in y.photons))
    return x
end

function reflectionPoint(E, D, C, R)
    a, b = E - C, D - C
    â = normalize(a)
    ĉ = normalize(b - dot(b, â) * â)
    mirrorpoint(φ) = C + R * (cos(φ) * â + sin(φ) * ĉ)
    function g(φ)                                  ## difference of the cosines of the two angles
        M = mirrorpoint(φ)
        m = normalize(M - C)
        dot(normalize(E - M), m) - dot(normalize(D - M), m)
    end
    lo, hi = 0., atan(dot(b, ĉ), dot(b, â))        ## g(lo) < 0 < g(hi)
    glo, ghi = g(lo), g(hi)
    side = 0
    for _ in 1:40
        mid = (lo * ghi - hi * glo) / (ghi - glo)  ## zero of the line through the two points
        gmid = g(mid)
        if gmid < 0
            lo, glo = mid, gmid
            side == -1 && (ghi /= 2)               ## the same end moved twice: halve the other one
            side = -1
        else
            hi, ghi = mid, gmid
            side == 1 && (glo /= 2)
            side = 1
        end
        (abs(gmid) < 1e-14 || hi - lo < 1e-12) && return mirrorpoint(mid)
    end
    return mirrorpoint((lo + hi) / 2)
end

function cherenkovAngle(track::Track, hit::Hit)
    E, t = track.emission, track.direction
    D = Vec3{Float64}(hit.position...)
    sph = sphericalMirrors[findfirst(m -> sign(m.centre[2]) == sign(D[2]), sphericalMirrors)]
    best, M₁ = Inf, E
    for flat in flatMirrors
        sign(flat.point[2]) == sign(D[2]) || continue
        n = normalize(flat.point - flat.centre)
        D′ = D - 2 * dot(D - flat.point, n) * n
        M = reflectionPoint(E, D′, sph.centre, sph.radius)
        u = D′ - M
        M₂ = M + dot(flat.point - M, n) / dot(u, n) * u
        dist = norm(M₂ - flat.point)
        dist < best && ((best, M₁) = (dist, M))
    end
    return acos(clamp(dot(normalize(M₁ - E), t), -1., 1.))
end

function expectedAngle(n, m, p)
    β = p / sqrt(p^2 + m^2)
    nβ = n * β
    return nβ > 1 ? acos(1/nβ) : NaN
end

const θwindow = 100mrad                            ## largest reconstructed angle kept
const minGasLength = 50cm                          ## shortest path in the gas of a track

function beginrun(run::G4Run, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.opticalphoton = FindParticle("opticalphoton")
    data.photocathode = GetVolume(G4LogicalVolumeStore!GetInstance(), prefix * "lvRichPMTPhCathode", false)
    data.gases = [G4Material!GetMaterial("_dd_Materials_RichMaterials_" * name) for name in ("C4F10", "R1RadiatorGas")]
    data.nevents, data.nGenerated, data.offloadTime = 0, 0, 0.
    empty!(data.tracks)
    empty!(data.photons)
    return
end

function beginevent(evt::G4Event, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    empty!(data.hits)
    empty!(data.gasPaths)
    empty!(data.points)
    empty!(data.detected)
    empty!(data.optphotons)
    empty!(data.parents)
    return
end

function stackaction(track::G4Track, app::G4JLApplication)::G4ClassificationOfNewTrack
    data = getSIMdata(app)
    GetParticleDefinition(track) == data.opticalphoton || return fUrgent
    data.nGenerated += 1
    data.mode == :geant4 && return fUrgent
    push!(data.optphotons, OpticalPhoton(vector(GetPosition(track)[]), vector(GetMomentumDirection(track)[]),
                                         vector(GetPolarization(track)[]), GetTotalEnergy(track),
                                         GetGlobalTime(track), false))
    push!(data.parents, GetParentID(track))
    return fKill
end

function pretrackaction(track::G4Track, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.recordPaths || return
    p = GetPosition(track)[]
    push!(get!(data.points, GetTrackID(track), Point3{Float64}[]), Point3{Float64}(x(p), y(p), z(p)))
    return
end

function stepaction(step::G4Step, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    track = GetTrack(step)
    pre = GetPreStepPoint(step)
    if data.recordPaths
        p = GetPosition(GetPostStepPoint(step))[]
        push!(data.points[GetTrackID(track)], Point3{Float64}(x(p), y(p), z(p)))
    end
    particle = GetParticleDefinition(track)
    if GetParentID(track) == 0 && GetPDGCharge(particle) != 0 && GetMaterial(pre) in data.gases
        path = get!(data.gasPaths, GetTrackID(track)) do
            mass, energy = GetPDGMass(particle), GetTotalEnergy(pre)
            GasPath(String(GetParticleName(particle)), mass, sqrt(energy^2 - mass^2),
                    vector(GetMomentumDirection(pre)[]), 0., zero(Vec3{Float64}))
        end
        len = GetStepLength(step)
        path.length += len
        path.centre += len * (vector(GetPosition(pre)[]) + vector(GetPosition(GetPostStepPoint(step))[])) / 2
        return
    end
    particle == data.opticalphoton || return
    GetLogicalVolume(GetPhysicalVolume(pre)) == data.photocathode || return
    SetTrackStatus(track, fStopAndKill)
    energy = GetTotalEnergy(track)
    rand() < quantumEfficiency(energy) || return
    p = GetPosition(pre)[]
    d = GetVertexMomentumDirection(track)[]
    push!(data.hits, Hit(Point3{Float64}(x(p), y(p), z(p)), energy, Vec3{Float64}(x(d), y(d), z(d)), GetParentID(track)))
    push!(data.detected, GetTrackID(track))
    return
end

function addHit!(data, i, position)
    photon = data.optphotons[i]
    rand() < quantumEfficiency(photon.energy) || return
    push!(data.hits, Hit(Point3{Float64}(position...), photon.energy, photon.direction, data.parents[i]))
end
gpuStates(::OpticalTracer{T}, photons) where T = [PhotonState{T}(p) for p in photons]
function propagatePhotons!(data::RICHSimData)
    isempty(data.optphotons) && return
    data.offloadTime += @elapsed if data.mode == :gpu
        results = offload(data.backend, data.gputracer, gpuStates(data.gputracer, data.optphotons))
        for (i, r) in enumerate(results)
            r.detected && addHit!(data, i, r.position)
        end
    else
        for i in eachindex(data.optphotons)
            position = propagate(data.tracer, data.optphotons[i])
            isnothing(position) || addHit!(data, i, position)
        end
    end
    return
end

function endevent(evt::G4Event, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.nevents += 1
    data.mode == :geant4 || propagatePhotons!(data)
    for id in sort!(collect(keys(data.gasPaths)))
        path = data.gasPaths[id]
        path.length > minGasLength || continue
        track = Track(id, path.particle, path.mass, path.momentum, path.direction, path.centre / path.length)
        push!(data.tracks, track)
        for hit in data.hits
            θc = cherenkovAngle(track, hit)
            θc < θwindow || continue
            own = hit.track == id
            θtrue = own ? acos(clamp(dot(hit.direction, track.direction), -1., 1.)) : NaN
            push!(data.photons, Photon(length(data.tracks), θc, θtrue, hit.energy, own))
        end
    end
    return
end

function endrun(run::G4Run, app::G4JLApplication)::Nothing
    if app.nthreads > 0 && G4Threading!G4GetThreadId() < 0     ## master thread
        foldl(merge!, app.simdata[2:end]; init=getSIMdata(app))
    end
    return
end

setall!(app; kwargs...) = foreach(d -> foreach(((k, v),) -> setproperty!(d, k, v), pairs(kwargs)), app.simdata)

nthreads = parse(Int, get(ENV, "RICH_G4_THREADS", "0"))
@printf "Geant4 worker threads: %d\n" nthreads
app = G4JLApplication(; detector = rich1,                             ## detector with parameters
                        simdata = RICHSimData(; mode, backend=gpu),   ## simulation data structure
                        generator = generator,                        ## primary particle generator
                        nthreads = nthreads,                          ## # of threads (0 = no MT)
                        physics_type = Rich1Physics,                  ## what physics list to instantiate
                        stepaction_method = stepaction,               ## step action method
                        stackaction_method = stackaction,             ## stacking action
                        pretrackaction_method = pretrackaction,       ## pre-tracking action
                        begineventaction_method = beginevent,         ## begin-event action
                        endeventaction_method = endevent,             ## end-event action
                        beginrunaction_method = beginrun,             ## begin run action
                        endrunaction_method = endrun                  ## end run action
                      );

configure(app)
initialize(app)

if mode != :geant4
    exported = exportGDML()
    present(name) = occursin("name=\"$name\"", read(exported, String))
    buildTracer(FT) = OpticalTracer{FT}(exported;
                          optics = filter(p -> present(p.first), optics),
                          energies = range(1.5eV, 7.5eV, length=241),
                          mirrors = filter(p -> present(p.first), mirrorOptics),
                          detectors = [prefix * "lvRichPMTPhCathode"])
    if mode == :offload
        setall!(app; tracer = buildTracer(Float64))
    else
        setall!(app; gputracer = todevice(gpu, buildTracer(T)))
        photon = OpticalPhoton(Vec3(0., 0., 1.5m), Vec3(0., 0., 1.), Vec3(1., 0., 0.), 3eV, 0., true)
        offload(gpu, getSIMdata(app).gputracer, [PhotonState{T}(photon)])
    end
end

setall!(app; mode = :geant4, recordPaths = true)
@time beamOn(app, 1)
setall!(app; mode, recordPaths = false)
evt = app.simdata[findlast(d -> !isempty(d.points), app.simdata)]
@printf "%d primary charged tracks in the gas, %d hits\n" length(evt.gasPaths) length(evt.hits)

if drawing
fig = Figure(size=(1000, 900))
s = LScene(fig[1,1], show_axis=false)
drawRich1!(s; transparency=true, alpha=0.3)
for (id, points) in evt.points
    if haskey(evt.gasPaths, id)
        lines!(s, points, color=:red, linewidth=2)
    elseif id in evt.detected
        lines!(s, points, color=(:blue, 0.1), linewidth=1)
    end
end
scatter!(s, [h.position for h in evt.hits], markersize=6, color=:yellow)
display(fig)
end

function frameLimits(side)
    p = only(p for p in findPlacements(worldLV, r"PhDetSupFrame") if sign(p.T[2]) == side)
    lo, hi = G4ThreeVector(), G4ThreeVector()
    BoundingLimits(p.solid[], lo, hi)
    corners = [p.R * Vec3(a, b, c) + p.T for a in (x(lo), x(hi)), b in (y(lo), y(hi)), c in (z(lo), z(hi))]
    return extrema(c -> c[1], corners), extrema(c -> c[2], corners)
end

function drawHits(hits, gasTracks)
    colours = Dict(id => Makie.wong_colors()[mod1(i, 7)] for (i, id) in enumerate(sort(gasTracks)))
    fig = Figure(size=(1000, 700))
    for (i, side) in enumerate((1, -1))
        ax = Axis(fig[i,1], title = side > 0 ? "Top photodetector" : "Bottom photodetector",
                  xlabel="x [cm]", ylabel="y [cm]", aspect=DataAspect())
        xr, yr = frameLimits(side)
        limits!(ax, xr ./ cm, yr ./ cm)
        h = [hit for hit in hits if sign(hit.position[2]) == side]
        scatter!(ax, [p.position[1]/cm for p in h], [p.position[2]/cm for p in h], markersize=5,
                 color=[get(colours, p.track, (:grey, 0.5)) for p in h])
    end
    return fig
end
if drawing
fig = drawHits(evt.hits, collect(keys(evt.gasPaths)))
display(fig)
end

nevents = parse(Int, get(ENV, "RICH_EVENTS", "100"))
runtime = @elapsed beamOn(app, nevents)
data = getSIMdata(app)
@printf "Mode %s: %.1f s for %d events (%.2f s per event), %.0f optical photons per event\n" mode runtime nevents runtime/nevents data.nGenerated/data.nevents
if mode != :geant4
    perphoton = 1e6data.offloadTime/data.nGenerated
    if nthreads > 0
        @printf "Time in the propagator, summed over %d threads: %.1f s (%.1f s per thread, %.2f µs per photon)\n" nthreads data.offloadTime data.offloadTime/nthreads perphoton
    else
        @printf "Time in the propagator: %.1f s (%.2f µs per photon)\n" data.offloadTime perphoton
    end
end

tracks, photons = data.tracks, data.photons
own = [p for p in photons if p.own]
@printf "%d events, %d tracks crossing the gas (%.1f per event), %d track-hit pairs (%d from the own photons of the tracks)\n" data.nevents length(tracks) length(tracks)/data.nevents length(photons) length(own)

meanEnergy = sum(p.energy for p in own) / length(own)
const nGas = interpolate(c4f10RIndex, meanEnergy)
@printf "Mean energy of the detected photons: %.2f eV, n - 1 = %.3e\n" meanEnergy/eV nGas-1

counts = Dict{String, Int}()
foreach(t -> counts[t.particle] = get(counts, t.particle, 0) + 1, tracks)
for (particle, n) in sort(collect(counts), by=last, rev=true)
    above = count(t -> t.particle == particle && !isnan(expectedAngle(nGas, t.mass, t.momentum)), tracks)
    @printf "%-12s %6d tracks, %5.1f%% above the threshold\n" particle n 100above/n
end

function core(Δθ)                                  ## mean and RMS within ±5 mrad
    c = filter(x -> abs(x) < 5, Δθ)
    μ = sum(c) / length(c)
    return μ, sqrt(sum(abs2, c .- μ) / length(c))
end
Δθ = Dict(true => Float64[], false => Float64[])
for p in photons
    t = tracks[p.track]
    θ = expectedAngle(nGas, t.mass, t.momentum)
    isnan(θ) || push!(Δθ[p.own], (p.θc - θ)/mrad)
end
σθ = core(Δθ[true])[2] * mrad
@printf "Single photon resolution: %.2f mrad\n" σθ/mrad

if drawing
fig = Figure(size=(800, 500))
ax = Axis(fig[1,1], title = @sprintf("Tracks above the threshold (σ = %.2f mrad)", σθ/mrad),
          xlabel="θc(reconstructed) - θc(expected) [mrad]", ylabel="Photons")
edges = range(-40, 40, length=161)
stephist!(ax, Hist1D(Δθ[true]; binedges=edges), label="Photons of the track")
stephist!(ax, Hist1D(Δθ[false]; binedges=edges), label="Photons of other tracks")
axislegend(ax, position=:lt)
display(fig)
end

const masses = Dict("pi" => 139.57MeV, "kaon" => 493.68MeV, "proton" => 938.27MeV)
θsat = acos(1/nGas)
photonsOf = [Photon[] for _ in tracks]
foreach(p -> push!(photonsOf[p.track], p), photons)
satTracks = [i for (i, t) in enumerate(tracks) if expectedAngle(nGas, t.mass, t.momentum) > 0.9θsat]
N∞ = sum(count(p -> p.own, photonsOf[i]) for i in satTracks) / length(satTracks)
@printf "N∞ = %.1f detected photons for a track with β = 1\n" N∞

gauss(θ, μ, σ) = exp(-(θ - μ)^2 / (2σ^2)) / (sqrt(2π) * σ)
function logL(θs, b, p, m)
    θh = expectedAngle(nGas, m, p)
    Nh = isnan(θh) ? 0. : N∞ * sin(θh)^2 / sin(θsat)^2
    return -Nh + sum(θ -> log(Nh * (isnan(θh) ? 0. : gauss(θ, θh, σθ)) + b * θ), θs; init=0.)
end
function dllKπ(i)
    t = tracks[i]
    θs = [p.θc for p in photonsOf[i]]
    nside = count(θ -> θ > 65mrad, θs)
    b = max(nside, 1) / ((θwindow^2 - (65mrad)^2) / 2)
    return logL(θs, b, t.momentum, masses["kaon"]) - logL(θs, b, t.momentum, masses["pi"])
end

istype(t, name) = t.particle in (name * "+", name * "-")
dll = [dllKπ(i) for i in eachindex(tracks)]
pedges = exp.(range(log(2GeV), log(100GeV), length=11))
function idFraction(name)
    pc, frac = Float64[], Float64[]
    for k in 1:length(pedges)-1
        idx = [i for (i, t) in enumerate(tracks) if istype(t, name) && pedges[k] <= t.momentum < pedges[k+1]]
        isempty(idx) && continue
        push!(pc, sqrt(pedges[k] * pedges[k+1]) / GeV)
        push!(frac, count(i -> dll[i] > 0, idx) / length(idx))
    end
    return pc, frac
end
@printf "%12s %8s %8s\n" "p [GeV/c]" "K → K" "π → K"
(pK, fK), (pπ, fπ) = idFraction("kaon"), idFraction("pi")
for (k, p) in enumerate(pπ)
    j = findfirst(==(p), pK)
    @printf "%12.1f %8s %7.1f%%\n" p isnothing(j) ? "-" : @sprintf("%.1f%%", 100fK[j]) 100fπ[k]
end

if drawing
pticks = [2, 5, 10, 20, 50, 100]
fig = Figure(size=(1200, 500))
ax1 = Axis(fig[1,1], title="C₄F₁₀ (ΔlnL clamped to ±100)", xlabel="Momentum [GeV/c]", ylabel="ΔlnL(K-π)",
           xscale=log10, xticks=pticks)
for (name, colour, label) in (("pi", (:red, 0.3), "π"), ("kaon", (:green, 0.6), "K"))
    idx = [i for (i, t) in enumerate(tracks) if istype(t, name) && t.momentum > 2GeV]
    scatter!(ax1, [tracks[i].momentum/GeV for i in idx], clamp.(dll[idx], -100, 100), color=colour,
             markersize=4, label=label)
end
hlines!(ax1, [0], color=:black)
axislegend(ax1, position=:lb)
ax2 = Axis(fig[1,2], title="ΔlnL(K-π) > 0", xlabel="Momentum [GeV/c]", ylabel="Fraction", xscale=log10,
           xticks=pticks)
scatterlines!(ax2, pK, fK, color=:green, label="K → K")
scatterlines!(ax2, pπ, fπ, color=:red, label="π → K")
ylims!(ax2, 0, 1)
axislegend(ax2, position=:rc)
display(fig)
end
