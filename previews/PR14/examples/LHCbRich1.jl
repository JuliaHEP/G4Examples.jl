using Geant4
using Geant4.SystemOfUnits
using Geant4.PhysicalConstants
using Geom4hep: Geom4hep, read_gdml, close_geometry, locate, compute_step, in_world, material_index,
                Volume, Box, Transformation3D, place_daughter!, extent
using FHist, GeometryBasics, Printf, Downloads
using LinearAlgebra: dot, normalize, norm      ## Geant4 also exports `dot`
using GLMakie

url = "https://raw.githubusercontent.com/JuliaHEP/Geant4.jl/master/docs/src/examples/LHCb_Upgrade_fullLHCb.gdml"
lhcbfile = joinpath(tempdir(), "LHCb_Upgrade_fullLHCb.gdml")
isfile(lhcbfile) || Downloads.download(url, lhcbfile)
gdml = read(lhcbfile, String);

rich1file = joinpath(tempdir(), "LHCb_Rich1.gdml")
write(rich1file, replace(gdml, r"<opticalsurface [^>]*type=\"1\"[^>]*>.*?</opticalsurface>"s =>
                         s -> replace(s, r"\s*<property name=\"(?:REFLECTIVITY|EFFICIENCY)\"[^>]*/>" => "")));

function gdmlmatrix(gdml, element, name, property)
    m = match(Regex("<$element [^>]*name=\"$(name)[^\"]*\"[^>]*>(.*?)</$element>", "s"), gdml)
    ref = match(Regex("<property name=\"$(property)\" ref=\"([^\"]*)\""), m[1])[1]
    mx = match(Regex("<matrix [^>]*name=\"$(ref)\"[^>]*/>"), gdml).match
    values = parse.(Float64, split(match(r"values=\"([^\"]*)\"", mx)[1]))
    return values[1:2:end], values[2:2:end]           ## (energies, values)
end
function interpolate((xs, ys), x)
    i = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    f = clamp((x - xs[i]) / (xs[i+1] - xs[i]), 0, 1)
    return ys[i] * (1 - f) + ys[i+1] * f
end

c4f10RIndex = gdmlmatrix(gdml, "material", "_dd_Materials_RichMaterials_C4F10", "RINDEX")
mirror1Reflectivity = gdmlmatrix(gdml, "opticalsurface", "_dd_Geometry_BeforeMagnetRegion_Rich1_Rich1Surfaces_Rich1Mirror1SurfaceQuad0", "REFLECTIVITY")
mirror2Reflectivity = gdmlmatrix(gdml, "opticalsurface", "_dd_Geometry_BeforeMagnetRegion_Rich1_Rich1Surfaces_Rich1Mirror2SurfaceQuad0", "REFLECTIVITY");

const qeTable = ([200., 230., 260., 300., 350., 400., 450., 500., 550., 600., 650.] .* nm,
                 [0.0, 0.20, 0.30, 0.34, 0.35, 0.32, 0.25, 0.15, 0.07, 0.02, 0.0])
quantumEfficiency(energy) = interpolate(qeTable, h_Planck * c_light / energy)

energies = range(1.5eV, 7.5eV, length=200)
fig = Figure(size=(1000, 400))
ax1 = Axis(fig[1,1], title="C₄F₁₀ refractive index", xlabel="Photon energy [eV]", ylabel="n - 1")
lines!(ax1, energies/eV, interpolate.(Ref(c4f10RIndex), energies) .- 1)
ax2 = Axis(fig[1,2], title="Mirror reflectivity", xlabel="Photon energy [eV]", ylabel="Reflectivity")
lines!(ax2, energies/eV, interpolate.(Ref(mirror1Reflectivity), energies), label="Spherical")
lines!(ax2, energies/eV, interpolate.(Ref(mirror2Reflectivity), energies), label="Flat")
axislegend(ax2, position=:lb)
ax3 = Axis(fig[1,3], title="Quantum efficiency", xlabel="Photon energy [eV]", ylabel="QE")
lines!(ax3, energies/eV, quantumEfficiency.(energies))
display(fig)

struct Rich1Detector <: G4JLDetector
    gdmlfile::String
    master::String                 ## name of the logical volume to take
    position::Float64              ## z of the volume in LHCb
end
Rich1Detector(gdmlfile) = Rich1Detector(gdmlfile, "_dd_Geometry_BeforeMagnetRegion_Rich1_lvRich1Master", 1.5m)

function construct(det::Rich1Detector)::CxxPtr{G4VPhysicalVolume}
    parser = G4GDMLParser()
    try
        Read(parser, det.gdmlfile, false)
    catch e
        @info "Ignored exception while reading $(det.gdmlfile): $e"
    end
    master = GetVolume(G4LogicalVolumeStore!GetInstance(), det.master, false)
    worldLV = G4LogicalVolume(move!(G4Box("World", 1.5m, 3m, 3m)), GetMaterial(master), "World")
    G4PVPlacement(nothing, G4ThreeVector(0, 0, det.position), master[], "Rich1Master", worldLV, false, 0, false)
    return G4PVPlacement(nothing, G4ThreeVector(), worldLV, "World", nothing, false, 0, false)
end
Geant4.getConstructor(::Rich1Detector) = construct

rich1 = Rich1Detector(rich1file)

lhcb = read_gdml(rich1file, Float64)
rich1vol = only(d.volume for d in lhcb.daughters if occursin("lvRich1Master", d.volume.label))
world = Volume{Float64}("World", Box{Float64}(1.5m, 3m, 3m), rich1vol.material)
place_daughter!(world, Transformation3D{Float64}(0, 0, rich1.position), rich1vol)

struct SphericalMirror
    name::String
    centre::Vec3{Float64}          ## centre of curvature
    radius::Float64
    point::Vec3{Float64}           ## centre of the surface
end

primitive(s) = s isa Geom4hep.BooleanShape ? primitive(s.left) : s    ## the sphere of a boolean
toworld(p, t) = Vec3{Float64}((Geom4hep.Point3{Float64}(p...) * t)...)

function findMirrors(vol, t=one(Transformation3D{Float64}), mirrors=SphericalMirror[])
    if occursin(r"Mirror1CarbonFibreInnerLayerQ\d|Mirror2Seg\d+", vol.label)
        s = primitive(vol.shape)
        θ, ϕ = s.θ₀ + s.Δθ/2, s.ϕ₀ + s.Δϕ/2
        point = s.rmin .* (sin(θ)*cos(ϕ), sin(θ)*sin(ϕ), cos(θ))
        push!(mirrors, SphericalMirror(vol.label, toworld((0, 0, 0), t), s.rmin, toworld(point, t)))
    end
    foreach(d -> findMirrors(d.volume, d.transformation * t, mirrors), vol.daughters)
    return mirrors
end
mirrors = findMirrors(world)
sphericalMirrors = filter(m -> occursin("Mirror1", m.name), mirrors)
flatMirrors = filter(m -> occursin("Mirror2", m.name), mirrors)
for m in mirrors
    @printf "%-40s centre = (%7.1f, %9.1f, %10.1f) mm, R = %9.1f mm\n" replace(m.name, r"^.*_lv|0x.*$" => "") (m.centre/mm)... m.radius/mm
end

model, index = close_geometry(world; with_index=true)
const gasIndices = Set(findall(m -> occursin(r"C4F10|R1RadiatorGas", m.name), index.materials))

const displayPattern = r"lvRich1Mirror1CarbonFibreInnerLayer|lvRich1Mirror2Seg\d\d|lvRich1GQuartzW|lvRich1PhDetSupFrame|lvUX851(Cyl|Cone|Win)"
displayWorld() = Volume{Float64}("Display", Box{Float64}(1.5m, 3m, 3m), rich1vol.material)
function displayVolumes!(display, vol, t=one(Transformation3D{Float64}))
    for d in vol.daughters
        dt = d.transformation * t
        if occursin(displayPattern, d.volume.label)
            place_daughter!(display, dt, d.volume)
        else
            displayVolumes!(display, d.volume, dt)
        end
    end
    return display
end
optics = displayVolumes!(displayWorld(), world)
sphericals = displayWorld()
foreach(d -> occursin("Mirror1", d.volume.label) && place_daughter!(sphericals, d.transformation, d.volume), optics.daughters)

function drawRich1!(s; kwargs...)
    Geom4hep.draw!(s, optics; maxlevel=6, kwargs...)
    Geom4hep.draw!(s, sphericals; colorby=:level, kwargs...)
    cam3d!(s.scene; eyeposition=Vec3f(-5m, 0.5m, 1.6m), lookat=Vec3f(0, 0, 1.6m), upvector=Vec3f(0, 1, 0), center=false)
end

fig = Figure(size=(1000, 900))
s = LScene(fig[1,1], show_axis=false)
drawRich1!(s)
display(fig)

struct Rich1Physics <: G4VUserPhysicsList
    function Rich1Physics(verbose)
        pl = FTFP_BERT(verbose)
        RegisterPhysics(pl, move!(G4OpticalPhysics(verbose)))
        return pl
    end
end

mutable struct RICHGunData <: G4JLGeneratorData
    gun::Union{Nothing, CxxPtr{G4ParticleGun}}
    particles::Vector{String}
    pmin::Float64
    pmax::Float64
    θmin::Float64
    θmax::Float64
    ##---the current track
    particle::String
    mass::Float64
    momentum::Float64
    direction::Vec3{Float64}
end

function RICHGunGenerator(; particles=["pi+", "kaon+", "proton"], pmin=2GeV, pmax=100GeV, θmin=30mrad, θmax=250mrad)
    data = RICHGunData(nothing, particles, pmin, pmax, θmin, θmax, "", 0., 0., Vec3(0.,0.,1.))
    function init(data::RICHGunData, ::Any)
        data.gun = move!(G4ParticleGun())
        SetParticlePosition(data.gun, G4ThreeVector(0, 0, 0))
    end
    function generate(evt::G4Event, data::RICHGunData)::Nothing
        gun = data.gun
        data.particle = rand(data.particles)
        SetParticleByName(gun, data.particle)
        data.mass = gun |> GetParticleDefinition |> GetPDGMass
        data.momentum = data.pmin * (data.pmax/data.pmin)^rand()
        cosθ = cos(data.θmin) - rand() * (cos(data.θmin) - cos(data.θmax))    ## uniform in solid angle
        sinθ, ϕ = sqrt(1 - cosθ^2), 2π * rand()
        data.direction = Vec3(sinθ * cos(ϕ), sinθ * sin(ϕ), cosθ)
        SetParticleEnergy(gun, sqrt(data.momentum^2 + data.mass^2) - data.mass)    ## kinetic energy
        SetParticleMomentumDirection(gun, G4ThreeVector(data.direction...))
        GeneratePrimaryVertex(gun, CxxPtr(evt))
    end
    G4JLPrimaryGenerator("RICHGun", data; init_method=init, generate_method=generate)
end
generator = RICHGunGenerator()

struct Hit
    position::Point3{Float64}
    energy::Float64
    vertex::Point3{Float64}        ## emission point
    direction::Vec3{Float64}       ## direction at the emission point
    primary::Bool                  ## produced by the primary track
end
struct Photon
    event::Int
    θc::Float64                    ## reconstructed Cherenkov angle
    θtrue::Float64                 ## true angle with the track at the emission point
    energy::Float64
    primary::Bool
end
struct Track
    particle::String
    mass::Float64
    momentum::Float64
    direction::Vec3{Float64}
end

mutable struct RICHSimData <: G4JLSimulationData
    ##---Cached pointers----------------------------------------------------------------------------
    opticalphoton::CxxPtr{G4ParticleDefinition}
    photocathode::CxxPtr{G4LogicalVolume}
    ##---Event data---------------------------------------------------------------------------------
    hits::Vector{Hit}
    paths::Dict{Int, Vector{Point3{Float64}}}     ## points of each track, when recordPaths is true
    detected::Set{Int}                             ## IDs of the tracks of detected photons
    recordPaths::Bool
    ##---Run data-----------------------------------------------------------------------------------
    tracks::Vector{Track}
    photons::Vector{Photon}
    eventHits::Vector{Vector{Hit}}                 ## hits of the first events, for the displays
    RICHSimData() = new(CxxPtr{G4ParticleDefinition}(C_NULL), CxxPtr{G4LogicalVolume}(C_NULL),
                        Hit[], Dict(), Set{Int}(), false, Track[], Photon[], [])
end

function emissionDistance(track::Track)
    p = Geom4hep.Point3{Float64}(0, 0, 0)
    d = Geom4hep.Vector3{Float64}(track.direction...)
    state, s, sum, len = locate(model, p), 0., 0., 0.
    while in_world(state) && p[3] < 3m
        step, next = compute_step(model, state, p, d, 10m)
        if material_index(model, state) in gasIndices
            sum += (s + step/2) * step
            len += step
        end
        s, p, state = s + step, p + step * d, next
    end
    return sum / len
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
    lo, hi = 0., atan(dot(b, ĉ), dot(b, â))
    for _ in 1:40
        mid = (lo + hi) / 2
        g(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    return mirrorpoint((lo + hi) / 2)
end

function cherenkovAngle(track::Track, hit::Hit, s::Float64)
    t = track.direction
    E = s * t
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

function beginrun(run::G4Run, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.opticalphoton = FindParticle("opticalphoton")
    data.photocathode = GetVolume(G4LogicalVolumeStore!GetInstance(), "_dd_Geometry_BeforeMagnetRegion_Rich1_lvRichPMTPhCathode", false)
    empty!(data.tracks)
    empty!(data.photons)
    empty!(data.eventHits)
    return
end

function beginevent(evt::G4Event, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    empty!(data.hits)
    empty!(data.paths)
    empty!(data.detected)
    return
end

function pretrackaction(track::G4Track, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    data.recordPaths || return
    p = GetPosition(track)[]
    push!(get!(data.paths, GetTrackID(track), Point3{Float64}[]), Point3{Float64}(x(p), y(p), z(p)))
    return
end

function stepaction(step::G4Step, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    track = GetTrack(step)
    pre = GetPreStepPoint(step)
    if data.recordPaths
        p = GetPosition(GetPostStepPoint(step))[]
        push!(data.paths[GetTrackID(track)], Point3{Float64}(x(p), y(p), z(p)))
    end
    GetParticleDefinition(track) == data.opticalphoton || return
    pv = GetPhysicalVolume(pre)
    GetLogicalVolume(pv) == data.photocathode || return
    SetTrackStatus(track, fStopAndKill)
    energy = GetTotalEnergy(track)
    rand() < quantumEfficiency(energy) || return
    p = GetPosition(pre)[]
    v = GetVertexPosition(track)[]
    d = GetVertexMomentumDirection(track)[]
    push!(data.hits, Hit(Point3{Float64}(x(p), y(p), z(p)), energy, Point3{Float64}(x(v), y(v), z(v)),
                         Vec3{Float64}(x(d), y(d), z(d)), GetParentID(track) == 1))
    push!(data.detected, GetTrackID(track))
    return
end

function endevent(evt::G4Event, app::G4JLApplication)::Nothing
    data = getSIMdata(app)
    gen = app.generator.data
    track = Track(gen.particle, gen.mass, gen.momentum, gen.direction)
    push!(data.tracks, track)
    ievt = length(data.tracks)
    s = emissionDistance(track)
    for hit in data.hits
        θtrue = acos(clamp(dot(hit.direction, track.direction), -1., 1.))
        push!(data.photons, Photon(ievt, cherenkovAngle(track, hit, s), θtrue, hit.energy, hit.primary))
    end
    length(data.eventHits) < 100 && push!(data.eventHits, copy(data.hits))
    return
end

app = G4JLApplication(; detector = rich1,                             ## detector with parameters
                        simdata = RICHSimData(),                      ## simulation data structure
                        generator = generator,                        ## primary particle generator
                        nthreads = 0,                                 ## # of threads (0 = no MT)
                        physics_type = Rich1Physics,                  ## what physics list to instantiate
                        stepaction_method = stepaction,               ## step action method
                        pretrackaction_method = pretrackaction,       ## pre-tracking action
                        begineventaction_method = beginevent,         ## begin-event action
                        endeventaction_method = endevent,             ## end-event action
                        beginrunaction_method = beginrun              ## begin run action
                      );

configure(app)
initialize(app)

data = getSIMdata(app)
data.recordPaths = true
gd = generator.data
gd.particles, gd.pmin, gd.pmax, gd.θmin, gd.θmax = ["pi+"], 20GeV, 20GeV, 150mrad, 150mrad
beamOn(app, 1)
data.recordPaths = false

fig = Figure(size=(1000, 900))
s = LScene(fig[1,1], show_axis=false)
drawRich1!(s; alpha=0.3)
for (id, path) in data.paths
    if id == 1
        lines!(s, path, color=:red, linewidth=2)
    elseif id in data.detected
        lines!(s, path, color=(:blue, 0.4), linewidth=1)
    end
end
hits = data.eventHits[end]
scatter!(s, [h.position for h in hits], markersize=6, color=:yellow)
display(fig)

gd.particles, gd.pmin, gd.pmax, gd.θmin, gd.θmax = ["pi+", "kaon+", "proton"], 2GeV, 100GeV, 30mrad, 250mrad
empty!(data.eventHits)
@time beamOn(app, 1000)

tracks, photons = data.tracks, data.photons
primaries = [p for p in photons if p.primary]
@printf "Number of tracks: %d, detected photons: %d (%d from the primary tracks)\n" length(tracks) length(photons) length(primaries)

meanEnergy = sum(p.energy for p in primaries) / length(primaries)
const nGas = interpolate(c4f10RIndex, meanEnergy)
@printf "Mean energy of the detected photons: %.2f eV, n - 1 = %.3e\n" meanEnergy/eV nGas-1
nfired = count(t -> expectedAngle(nGas, t.mass, t.momentum) > 0, tracks)
@printf "%.1f detected photons per track above threshold\n" length(primaries)/nfired

function frameLimits(side)
    d = only(d for d in optics.daughters if occursin("PhDetSupFrame", d.volume.label) &&
                                            sign(toworld((0, 0, 0), d.transformation)[2]) == side)
    lo, hi = extent(d.volume.shape)
    corners = [toworld((a, b, c), d.transformation) for a in (lo[1], hi[1]), b in (lo[2], hi[2]), c in (lo[3], hi[3])]
    return extrema(c -> c[1], corners), extrema(c -> c[2], corners)
end

fig = Figure(size=(1000, 700))
for (i, side) in enumerate((1, -1))
    ax = Axis(fig[i,1], title = side > 0 ? "Top photodetector" : "Bottom photodetector",
              xlabel="x [cm]", ylabel="y [cm]", aspect=DataAspect())
    xr, yr = frameLimits(side)
    limits!(ax, xr ./ cm, yr ./ cm)
    for hits in data.eventHits[1:20]
        h = [hit for hit in hits if sign(hit.position[2]) == side]
        isempty(h) && continue
        scatter!(ax, [p.position[1]/cm for p in h], [p.position[2]/cm for p in h], markersize=4,
                 color=[p.primary ? :blue : :orange for p in h])
    end
end
display(fig)

masses = Dict("pi+" => (139.57MeV, :red, "π"), "kaon+" => (493.68MeV, :green, "K"), "proton" => (938.27MeV, :blue, "p"))
pgrid = exp.(range(log(2GeV), log(100GeV), length=200))
fig = Figure(size=(800, 500))
axa = Axis(fig[1,1], title = "C₄F₁₀", xlabel="Momentum [GeV/c]", ylabel="θc [mrad]", xscale=log10)
scatter!(axa, [tracks[p.event].momentum/GeV for p in primaries], [p.θc/mrad for p in primaries],
         markersize=2, color=(:black, 0.2))
for (name, (m, c, label)) in masses
    lines!(axa, pgrid/GeV, expectedAngle.(nGas, m, pgrid)/mrad, color=c, label=label)
end
ylims!(axa, 0, 70)
axislegend(axa, position=:rb)
display(fig)

function core(Δθ)                                  ## mean and RMS within ±5 mrad
    c = filter(x -> abs(x) < 5, Δθ)
    μ = sum(c) / length(c)
    return μ, sqrt(sum(abs2, c .- μ) / length(c))
end
Δθ = Dict(:total => Float64[], :emission => Float64[], :reconstruction => Float64[])
for p in primaries
    t = tracks[p.event]
    θ = expectedAngle(nGas, t.mass, t.momentum)
    isnan(θ) && continue
    push!(Δθ[:total], (p.θc - θ)/mrad)
    push!(Δθ[:emission], (p.θtrue - θ)/mrad)
    push!(Δθ[:reconstruction], (p.θc - p.θtrue)/mrad)
end
fig = Figure(size=(1200, 450))
for (i, (key, title, xlabel)) in enumerate(((:total, "Total", "θc(reconstructed) - θc(expected)"),
                                             (:emission, "Emission", "θc(true) - θc(expected)"),
                                             (:reconstruction, "Reconstruction", "θc(reconstructed) - θc(true)")))
    μ, σ = core(Δθ[key])
    ax = Axis(fig[1,i], title = title * @sprintf(" (σ = %.2f mrad)", σ), xlabel = xlabel * " [mrad]", ylabel="Photons")
    stephist!(ax, Hist1D(Δθ[key]; binedges=range(-5, 5, length=101)))
end
display(fig)

function trackAngle(θs, σ)
    isempty(θs) && return NaN
    μ = sum(θs) / length(θs)
    for _ in 1:3
        sel = filter(θ -> abs(θ - μ) < 3σ, θs)
        isempty(sel) && return NaN
        μ = sum(sel) / length(sel)
    end
    return μ
end

σθ = core(Δθ[:total])[2] * mrad
θs = [Float64[] for _ in tracks]
foreach(p -> push!(θs[p.event], p.θc), primaries)
fig = Figure(size=(800, 500))
axm = Axis(fig[1,1], title = "C₄F₁₀", xlabel="Momentum [GeV/c]", ylabel="Reconstructed mass [MeV/c²]", xscale=log10)
for (name, (m, c, label)) in masses
    idx = [j for (j, t) in enumerate(tracks) if t.particle == name && length(θs[j]) >= 3]
    θ = [trackAngle(θs[j], σθ) for j in idx]
    mass = [tracks[j].momentum * sqrt(max(nGas^2 * cos(θ[k])^2 - 1, 0.)) for (k, j) in enumerate(idx)]
    scatter!(axm, [tracks[j].momentum/GeV for j in idx], mass/MeV, color=c, markersize=5, label=label)
end
ylims!(axm, 0, 1500)
axislegend(axm, position=:lt)
display(fig)
