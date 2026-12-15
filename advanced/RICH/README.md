# Example RICH

Simulation of a Ring Imaging Cherenkov (RICH) detector with two radiators, silica aerogel and
C₄F₁₀ gas. The layout follows the RICH1 detector of LHCb as described in its Technical Design
Report.

![Schematic of the RICH detector](Schematic-RICH-detector.png)

## Physics

A charged particle that is faster than light in a medium (β > 1/n) emits Cherenkov photons
on a cone with half-angle cos θc = 1/(nβ). If the momentum is measured, the angle
gives the velocity and therefore the mass of the particle. A spherical mirror focuses all photons
with the same direction to the same point, so each cone appears as a ring on the photodetectors.
The radius of the ring is about θc·R/2, where R is the radius of curvature of the mirror.

Each radiator covers a different momentum range:

| Radiator | n | θc max (β = 1) | π threshold | K threshold | p threshold |
|---|---|---|---|---|---|
| Aerogel | 1.03 | 241 mrad | 0.6 GeV/c | 2.0 GeV/c | 3.8 GeV/c |
| C₄F₁₀ (at 3.2 eV) | 1.0014 | 53 mrad | 2.6 GeV/c | 9.3 GeV/c | 17.6 GeV/c |

## Detector

The detector is defined in `RICHDetector.jl`. All dimensions are keyword parameters of the
`RICHDetector` structure.

- **Gas vessel**: a box filled with C₄F₁₀ from z = 1 m to z = 2.1 m. The refractive index
  depends on the wavelength (Sellmeier formula).
- **Beam pipe**: a beryllium tube of 3 cm radius along z.
- **Aerogel**: a 5 cm tile at the entrance of the vessel, with a hole for the beam pipe (a
  `G4SubtractionSolid`). Rayleigh scattering length λ⁴/C, about 5 cm at 400 nm.
- **Mirrors**: two spherical mirrors (top and bottom) with R = 2 m and 90% reflectivity. Each is
  a segment of a spherical shell (a `G4Sphere` with θ and ϕ ranges, its polar axis rotated to the y
  axis) covering one half of the vessel, with a polished `dielectric_metal` optical surface. The
  centres of curvature are at y = ±75 cm, so each mirror is tilted and focuses its light onto the
  photodetector plane of the same half.
- **Photodetectors**: two planes at z ≈ 1 m, between |y| = 45 cm and 135 cm, outside the
  acceptance. Their quantum efficiency peaks at 25% around 400 nm.

## What the example does

1. Shoots one π⁺, K⁺ or proton per event from the origin. The momentum is uniform in log p between
   1 and 80 GeV/c, and the polar angle is between 50 and 250 mrad.
2. Records each optical photon that reaches a photodetector in the stepping action, and keeps
   it with a probability equal to the quantum efficiency.
3. Reconstructs the Cherenkov angle of each detected photon from the hit position and the track.
   The emission point is taken at the middle of the radiator. The reflection point on the mirror
   is found by a bisection in the plane of the emission point, the hit and the centre of
   curvature. The direction of aerogel photons is corrected for the refraction at the exit
   of the tile.
4. Produces the following plots:
   - the optical properties: C₄F₁₀ index, aerogel scattering length, quantum efficiency
   - an event display of a 10 GeV/c pion, with the geometry cut in half
   - the hits of 20 events on the photodetectors, where the aerogel and gas rings are visible
   - the reconstructed θc against the momentum, with the expected curves for π, K and p
   - the single photon resolution for each radiator
   - the mass reconstructed for each track from its average θc and momentum

With 1000 events the example gives about 21 detected photons per track from the aerogel and
27 from the gas. The single photon resolution is about 1 mrad for the aerogel and 2 mrad for the
gas, and π, K and p are well separated in both radiators.

## Running

```sh
julia --project=. advanced/RICH/RICH.jl
```

The script uses GLMakie and opens a window for each figure. It takes about 35 s. The notebook
`RICH.ipynb` uses CairoMakie and shows the figures inline.

To try other configurations, change the detector or generator parameters in `RICH.lit`. For
example:

```julia
rich = RICHDetector(aerogelRIndex = 1.01, mirrorReflectivity = 0.8)
generator = RICHGunGenerator(particles = ["pi+", "kaon+"], pmin = 5GeV, pmax = 30GeV)
```

## Offloading the optical photons

`RICHOffload.lit` is a variant of the example in which Geant4 does not track the optical photons.

1. The **stacking action** (`stackaction_method`) receives each new optical photon, copies its
   position, direction, polarization, energy, time and origin (primary or not) into an
   `OpticalPhoton` (a plain bits structure), and returns `fKill`.
2. At the end of the event, the whole vector of photons is passed to `offload!`, which runs code
   outside Geant4. Here this is the ray tracer in `RICHTracer.jl`. It implements absorption,
   Rayleigh scattering, Fresnel reflection and refraction with polarization, mirror reflectivity,
   detection and absorption at surfaces without a refractive index, using the same algorithms as
   the Geant4 optical processes. The photons that reach a photodetector pass the
   quantum-efficiency test and become hits.
3. The hits are reconstructed as in `RICH.lit`. The same application can also run with the
   photons tracked by Geant4 (`data.offload = false`), so the script runs both modes and compares
   them.

The tracer gets the geometry from [Geom4hep.jl](https://github.com/JuliaHEP/Geom4hep.jl), a geometry
package written in Julia. After the initialization of the application, `exportGDML()` writes the
Geant4 geometry to a GDML file with the Geant4 GDML writer, and Geom4hep reads it and builds a flat
geometry model, which provides the navigation: the volume of a point, the distance to the next
boundary and the normal of a surface. The tracer adds:

- the optical properties of the materials, from `richOptics(det)` in `RICHDetector.jl`, the same
  functions used to build the Geant4 material properties tables. They are tabulated on the same
  energy grid and interpolated linearly, as in Geant4.
- the volumes with special surfaces, by name: the two mirrors (with their reflectivity) and the
  photodetectors.

Nothing in the tracer is specific to this detector, so it can be used with other geometries.

When the same Geant4-generated photons are tracked by Geant4 and propagated with the tracer, the
expected numbers of hits agree within 0.1% (50 879 and 50 866 for 1500 events, with the
detection probability of each photon in the tracer estimated from 20 propagations). The two modes
give the same photon yields and the same single-photon resolutions (1.01 mrad for the aerogel and
1.96 mrad for the gas, within 0.01 mrad). The offloaded run takes 0.7 s instead of 1.4 s for 1000
events, of which 0.4 s is spent in the tracer.

The interface between Geant4 and the external code is just the `Vector{OpticalPhoton}`. To use
another propagator (on several threads or on a GPU, or writing the photons to a file), replace
`offload!`.

## Offloading the optical photons to a GPU

`RICHOffloadGPU.lit` runs the same propagator in a
[KernelAbstractions.jl](https://github.com/JuliaGPU/KernelAbstractions.jl) kernel with one thread
per photon (`RICHTracerGPU.jl`), including the Geom4hep navigation: the tracer and the geometry
model are copied to the device with `Adapt.adapt`. It uses `CUDABackend()` on NVIDIA GPUs or
`MetalBackend()` on Apple GPUs, in Float32, and otherwise propagates the photons with Julia threads
in Float64. On data-centre NVIDIA GPUs with fast double precision (A100, H100) you can set
`T = Float64`.

- The tracer is parametric in the floating point type (Apple GPUs do not support Float64).
  Geom4hep uses a larger geometrical tolerance in single precision.
- The random numbers come from a counter-based generator (Philox2x32-10). Its key is a seed for the
  batch and its stream is the index of the photon, so the kernel keeps no generator state in memory,
  and the results of a photon are the same on the CPU and on the GPU.
- The photons of `batchSize` events (100 by default, about 40 000 photons) are offloaded together.
  The end-of-run action offloads the last batch. Larger batches are split into kernel launches of
  at most 200 000 photons: macOS aborts or hangs long-running kernels on the GPU that drives the
  display.

The script compares the CPU and GPU propagators, which give the same photon yields and
resolutions, and measures the time per photon as a function of the batch size. On an Apple M2:

| Photons per batch | 10² | 10³ | 10⁴ | 10⁵ | 10⁶ |
|---|---|---|---|---|---|
| CPU propagator (1 thread) | 1212 ns | 989 ns | 971 ns | 948 ns | 927 ns |
| CPU propagator (8 threads) | 1273 ns | 323 ns | 203 ns | 179 ns | 179 ns |
| GPU kernel, `MetalBackend()` | 12176 ns | 1469 ns | 405 ns | 237 ns | 233 ns |

The general navigation of Geom4hep is about 3 times slower than the hand-written intersections of
the first version of the tracer (about 300 ns per photon on one thread and 60 ns on the GPU). A
photon from the gas takes about 600 ns on one thread, one from the aerogel about 1400 ns: it
scatters and crosses the faces of the tile several times, and each time it leaves the tile it has to
be located again among the volumes of the vessel. Describing the mirrors as `G4Sphere` segments
instead of spherical shells intersected with boxes halved the time of the gas photons. The GPU is
faster than one thread above about 10⁴ photons per batch, and a bit slower than eight threads.

Run it with several threads:

```sh
julia --project=. -t auto advanced/RICH/RICHOffloadGPU.jl
```

## The real LHCb RICH1 detector

`LHCbRich1.lit` does the same simulation with the geometry of the upgraded LHCb RICH1. It reads
it from the GDML description of the full LHCb detector (`LHCb_Upgrade_fullLHCb.gdml`, 42 MB),
which is downloaded from the Geant4.jl repository into the temporary directory.

- **Geometry**: Geant4 reads the GDML file, and the logical volume `lvRich1Master`, with its
  17 848 daughter placements, is placed in an air box at z = 1.5 m (as in LHCb). It has a single
  radiator, C₄F₁₀ gas. Each half has two spherical carbon-fibre mirrors (R = 3.65 m) and eight
  flat glass mirrors, which send the light to 960 MaPMTs behind a quartz window.
- **Optical properties**: the refractive indices, absorption lengths and mirror reflectivities all
  come from the GDML file. The LHCb simulation uses its own boundary process. The standard
  `G4OpBoundaryProcess` would absorb every photon at the dielectric-dielectric surfaces (quartz
  windows and photocathodes), because their REFLECTIVITY is 0. The example therefore removes
  these properties from a copy of the file. The quantum efficiency of the photocathodes is not in
  the file, so the example uses an approximate super-bialkali curve with a peak of 35% at 350 nm.
- **Detection**: a photon is detected when it enters the volume `lvRichPMTPhCathode`, with a
  probability equal to the quantum efficiency.
- **Geant4 only**: everything uses the Geant4 geometry. The mirror parameters (centres of
  curvature, radii and positions) are found by walking the Geant4 volume tree and reading the
  `G4Sphere` parameters. The path of the primary track in the gas is accumulated in the stepping
  action, and its middle is used as the emission point. The drawings use the Makie extension of
  Geant4.jl, with `G4VisAttributes` that hide everything except the optical elements.
- **Reconstruction**: each hit is first reflected by the plane of a flat mirror. The reflection
  point on the spherical mirror is then found by the same bisection as in `RICH.lit`. Each flat
  mirror of the half is tried, and the reconstruction keeps the one whose plane is crossed
  closest to the mirror's centre.

The example uses π⁺, K⁺ and p between 2 and 100 GeV/c with polar angles between 30 and
250 mrad. In 1000 events, a track above threshold gives about 44 detected photons. The single
photon resolution is 0.75 mrad. With the Monte Carlo truth it can be separated into two parts:

- the emission: 0.60 mrad, from chromatic dispersion and multiple scattering;
- the reconstruction: 0.45 mrad, from the unknown emission point and mirror aberrations.

Pions, kaons and protons are separated from their thresholds up to several tens of GeV/c. The
run takes about 7 s for 1000 events. Reading the GDML file and initializing Geant4 take about
20 s.

```sh
julia --project=. advanced/RICH/LHCbRich1.jl
```

### LHCb RICH1 with PYTHIA8 events

`LHCbRich1Pythia.lit` replaces the particle gun of `LHCbRich1.lit` with PYTHIA8 (PYTHIA8.jl).
Each event is a pp collision at √s = 13.6 TeV that produces a b b̄ pair (`HardQCD:hardbbbar`).

- **Generator**: the final particles within 400 mrad of the beam axis (except the neutrinos) are
  given to Geant4 at their production vertex, so the decay products of the b hadrons start a few
  millimetres from the interaction point. Particles with cτ > 10 mm (K⁰s, Λ, ...) are decayed by
  Geant4. PYTHIA8 has a fixed seed.
- **Tracks**: the path in the gas of every primary charged track is accumulated in the stepping
  action. A track that crosses at least 50 cm of gas is reconstructed. There are about 28 such
  tracks per event, mostly pions, and about 60% of the pions are above the threshold.
- **Reconstruction**: the reconstruction does not know which track emitted each photon. For each
  track it computes the Cherenkov angle of every hit. The photons of the track make a peak, and
  the photons of the other tracks make a background that grows with the angle. The single photon
  resolution of the peak is 0.78 mrad, the same as with one track per event. The reflection point
  on the spherical mirror is found with the Illinois (false position) method instead of the
  bisection of `LHCbRich1.lit`, since an event needs about 20 000 angles. The reflection points
  agree within 10⁻⁸ mm. With this method and constant mirror lists, an event takes 0.33 s instead
  of 1.2 s in the `geant4` mode.
- **Particle identification**: for each track and each type (π, K, p), a log-likelihood describes
  the angles of the hits by a Gaussian signal, with a number of photons proportional to sin²θ, and
  a background linear in θ, whose slope is estimated from the hits between 65 and 100 mrad. The
  example plots ΔlnL(K-π) against the momentum, and prints the fractions of kaons and pions with
  ΔlnL(K-π) > 0. Between 3 and 50 GeV/c about 90–100% of the kaons have ΔlnL(K-π) > 0 and less
  than 5% of the pions.
- **Multithreading**: with `RICH_G4_THREADS=n` Geant4 runs on `n` worker threads. Each thread has
  its own PYTHIA8 instance, seeded with the seed of the generator plus the thread ID, and its own
  copy of the simulation data. The copies are merged at the end of the run, with the track indices
  of the photons shifted. With several threads the events change from run to run.
- **Offloading**: `RICH_MODE` selects who propagates the optical photons: `geant4`, `offload` (the
  propagator of `RICHTracer.jl` on the CPU, on the thread of the event) or `gpu` (the kernel of
  `RICHTracerGPU.jl`, with CUDA or Metal). The default is `gpu` if there is a GPU, and `geant4`
  otherwise. In the offload modes the stacking action keeps the photons and the ID of the track
  that emitted each one. They are propagated at the end of the event, about 15 000 photons, and
  the photons that reach a photocathode give hits, with the quantum efficiency, as in the Geant4
  mode. `RICH_GPU_PRECISION` and `RICH_INLINE` work as in `LHCbRich1Offload.lit`. The event
  display is always simulated with Geant4.

Times per event, with `RICH_DRAW=0`, on the M2 (Metal) and on a Tesla T4 (CUDA, Float32):

| Machine | Geant4 threads | Events | `geant4` | `offload` | `gpu` |
|---|---|---|---|---|---|
| M2 | 1 | 20 | 0.33 s | 0.34 s | 0.23 s |
| M2 | 8 | 80 | 0.09 s | | 0.06 s |
| T4 | 1 | 100 | 0.61 s | 0.35 s | 0.24 s (0.23 s with `RICH_INLINE=1`) |
| T4 | 8 | 500 | 0.11 s | | 0.05 s |

On one thread the propagator takes 11–12 µs per photon on the CPU, 3.0 µs on the M2 GPU and
3.6 µs on the T4 (3.2 µs inlined). An event has only about 13 000 photons, too few to fill the
T4, so the time per photon is higher than in `LHCbRich1Offload.lit`, where the photons of 100 events
are offloaded together. With the GPU, the propagator takes about 0.05 s of the 0.24 s of an event
on the T4: most of the time is now in Geant4, for the other particles, and in the reconstruction.
With several Geant4 threads, the time in the propagator printed by the example is summed over the
threads, and includes the time a thread waits while the GPU propagates the photons of the others,
so it can be larger than the time of the run.

The physics results (single photon resolution, number of photons, identification of kaons and
pions) are the same in all the modes. Set `RICH_EVENTS` to change the number of events (100 by
default), and `RICH_DRAW=0` to run without plots or drawings (for example on a machine without a
display):

```sh
julia --project=. advanced/RICH/LHCbRich1Pythia.jl
RICH_DRAW=0 RICH_MODE=gpu RICH_G4_THREADS=8 RICH_EVENTS=500 julia --project=. advanced/RICH/LHCbRich1Pythia.jl
```

### Offloading the optical photons of the LHCb RICH1

`LHCbRich1Offload.lit` runs the LHCb RICH1 simulation with the optical photons offloaded to the
propagator of `RICHTracer.jl`, as in `RICHOffload.lit`, on one thread or on all the threads, and
on a GPU if there is one (an NVIDIA GPU with CUDA, or an Apple GPU with Metal), with the kernel of
`RICHTracerGPU.jl`. It compares the numbers of photons generated and detected, and the time spent,
with Geant4 tracking. It does not reconstruct the Cherenkov angles. It plots the refractive index
of the C₄F₁₀, the reflectivity of the spherical and flat mirrors and the quantum efficiency used by
the propagator, and draws one event of a 20 GeV/c pion with the paths of the detected photons
computed by the propagator (recorded with the `path` keyword of `propagate`).

- The Geant4 geometry is exported to GDML and read by Geom4hep (2750 volumes).
- The refractive indices and absorption lengths of the 7 optical materials, and the reflectivities
  of the 20 mirrors, are read from the GDML file of LHCb. The mirrors are the volumes entered
  through a border surface. Their reflectivity depends on the photon energy, which the tracer now
  supports.
- In all the modes a photon is detected when it arrives at a photocathode, with the quantum
  efficiency of the LHCb RICH1 example.
- On the GPU the photons of 100 events (about 45 000 photons) are offloaded together, in single
  precision by default. The flat mirrors of RICH1 are segments of spheres with radii of up to
  2.7 km: in single precision Geom4hep (0.3.1 or later) moves their frames close to the segments
  (`Geom4hep.recenter`, done by `close_geometry`). Older versions lose about 7% of the photons in
  single precision.

An event has about 425 optical photons, and 6.9–7.0% of them are detected, with Geant4 tracking
and with the propagator alike. With 2000 events (about 850 000 photons per mode, a statistical
precision of 0.4%), the detected fractions of the four modes agree within 0.05% (absolute), and
with 8 Geant4 threads and 10 000 events (4.3 million photons per mode) within 0.04%. The deficit of
about 1% (relative) of the propagator reported before, measured with 500 events, was within the
statistical precision of those runs, and is not seen with more events. On an Apple M2 with 8
Julia threads and 2000 events (three runs):

| Mode | Time of the run | Time per photon | Speedup of the run | Speedup of the photons |
|---|---|---|---|---|
| Geant4 tracking | 10.4–10.7 s | 11.2–11.5 µs | 1 | 1 |
| Propagator, 1 thread | 6.7–7.3 s | 7.1–7.4 µs | 1.5–1.6 | 1.6 |
| Propagator, 8 threads | 2.6 s | 2.0–2.1 µs | 3.9–4.1 | 5.4–5.7 |
| Propagator, Apple M2 GPU (Float32) | 1.9–2.1 s | 1.3–1.4 µs | 5.1–5.4 | 8.1–8.8 |

The time of the GPU includes the conversion of the photons and the copies to and from the GPU (the
kernel alone takes 1.2–1.4 µs per photon). Geant4 without the optical photons takes 0.8–0.9 s, so
the speedup of the run is limited by the rest of the Geant4 simulation. A photon takes much longer
than in the simple RICH geometry (about 1 µs). Most photons are emitted in `lvRich1SubMaster`, a
boolean solid with 36 daughters, and most of the time of a step is spent computing the distance to
its boundary with the general boolean algorithm of Geom4hep.

On a dedicated Linux server with an NVIDIA Tesla T4, with 2000 events (about 850 000 photons, 20
batches on the GPU), and 1, 8 or 16 Julia threads, with and without `RICH_INLINE=1` (one run per
configuration, seven runs):

| Mode | Time of the run | Time per photon | Speedup of the run | Speedup of the photons |
|---|---|---|---|---|
| Geant4 tracking | 29.7–32.0 s | 32.9–35.2 µs | 1 | 1 |
| Propagator, 1 thread | 11.2–11.6 s | 10.2–11.2 µs | 2.6–2.8 | 3.0–3.4 |
| Propagator, 8 threads | 4.4–4.5 s | 2.9–3.0 µs | 7.0 | 11.6–12.0 |
| Propagator, 16 threads | 3.5 s | 1.8 µs | 8.6 | 18.6 |
| Tesla T4 GPU (Float32) | 3.5–3.7 s | 1.9–2.2 µs | 8.2–8.6 | 15.9–17.9 |
| Tesla T4 GPU (Float32), `RICH_INLINE=1` | 3.2–3.6 s | 1.5–1.8 µs | 8.5–9.9 | 18.8–23.5 |
| Tesla T4 GPU (Float64) | 5.0 s | 3.1 µs | 6.2 | 11.1 |
| Tesla T4 GPU (Float64), `RICH_INLINE=1` | 3.9 s | 2.1 µs | 8.2 | 16.9 |

Geant4 without the optical photons takes 1.9–2.5 s.

- In Float32, the T4 is about 6 times faster than one CPU thread and faster than eight threads.
  With `RICH_INLINE=1` it is as fast as sixteen threads.
- The kernel takes 1.7 µs per photon, or 1.1–1.5 µs with `RICH_INLINE=1`. The times vary by up
  to 30% from run to run, independently of the number of Julia threads.
- Float64 is only 1.2–1.7 times slower than Float32, although the T4 computes 32 times slower in
  double precision. The kernel is limited by the many registers and the large stack per thread of
  the Geom4hep navigation, which limit the occupancy of the GPU, not by the arithmetic.
- The results on the GPU depend strongly on the GPU model. On the shared T4 of an interactive
  lxplus node, the same kernel was up to 3 times slower in some runs, so timings should be made on
  a dedicated GPU.

```sh
julia --project=. -t auto advanced/RICH/LHCbRich1Offload.jl
```

Geant4 can also run on several worker threads, with `RICH_G4_THREADS=n`. Each worker propagates the
photons of its own events (`:offload` mode) or sends them to the GPU in its own batches, and the
counters of the workers are merged at the end of the run. The `:threads` mode is not used. The time
of Geant4 without the optical photons is now measured with a run that kills them (`:nophotons`
mode), in both cases. By default the example simulates 2000 events, or 10 000 with several Geant4
threads (`RICH_EVENTS=n` to change it). On an Apple M2 with 8 Geant4 threads and 2000 events (three
runs):

| Mode | Time of the run | Time per photon | Speedup of the run | Speedup of the photons |
|---|---|---|---|---|
| Geant4 tracking | 2.2–2.4 s | 2.2–2.4 µs | 1 | 1 |
| Propagator, in the worker threads | 1.5–1.6 s | 1.4–1.5 µs | 1.3–1.5 | 1.5–1.7 |
| Propagator, Apple M2 GPU (Float32) | 1.6–1.8 s | 1.5–1.7 µs | 1.2–1.4 | 1.3–1.5 |

Geant4 without the optical photons takes 0.3 s. Geant4 tracks the photons about 5 times faster
with 8 threads than with one (2.3 instead of 11.4 µs per photon), and the propagator in the worker
threads keeps an advantage of 1.5–1.7. The GPU helps less than the worker threads. The eight
workers send their batches at about the same time, and the kernel times measured by the workers add
up to 10–11 µs per photon, about eight times the time of a kernel alone: the GPU seems to run the
kernels of the workers one after the other.

On the Linux server with the Tesla T4, with 8 Geant4 threads, 8 Julia threads and 10 000 events
(about 4.3 million photons per mode, one run without and one with `RICH_INLINE=1`):

| Mode | Time of the run | Time per photon | Speedup of the run | Speedup of the photons |
|---|---|---|---|---|
| Geant4 tracking | 22.1–24.5 s | 4.8–5.4 µs | 1 | 1 |
| Propagator, in the worker threads | 8.1 s | 1.5 µs | 2.7–3.0 | 3.2–3.5 |
| Propagator, Tesla T4 GPU (Float32) | 7.5 s | 1.4 µs | 3.0 | 3.5 |
| Propagator, Tesla T4 GPU (Float32), `RICH_INLINE=1` | 5.3 s | 0.9 µs | 4.6 | 6.2 |

Geant4 without the optical photons takes 1.6 s. Geant4 tracks the photons about 7 times faster
with 8 threads than with one (about 5 µs per photon instead of 34 µs). Here the GPU helps more than
propagating the photons in the worker threads, especially with `RICH_INLINE=1`. Unlike on the M2,
the kernels of the workers partly run at the same time: with `RICH_INLINE=1` the photons cost
0.87 µs per photon of wall-clock time, less than a kernel alone (1.1–1.5 µs per photon in the runs
with one Geant4 thread). A batch of about 43 000 photons fills the GPU only about twice, and
CUDA.jl gives each Julia task its own stream, so kernels of different workers can share the GPU.
The kernel times measured by the workers (6.6–10.5 µs per photon) are summed over the eight
workers and include the time each batch waits for the GPU.

With several Geant4 threads, the GPU kernel must be compiled before the runs, on the main thread.
CUDA compiles a kernel by running NVIDIA's `ptxas` program, and waiting for a program needs the
event loop of Julia, which runs on the main thread. During `beamOn` the main thread waits for the
Geant4 workers, so a worker that compiled the kernel would wait forever. The example compiles the
kernel by propagating one photon from the main thread after building the tracer.

```sh
RICH_G4_THREADS=8 julia --project=. advanced/RICH/LHCbRich1Offload.jl
```

The GPU is chosen automatically: CUDA on Linux if `CUDA.functional()`, Metal on macOS. On an
NVIDIA data-centre GPU (A100, H100), which is fast in double precision, the GPU propagator can also
run in Float64:

```sh
RICH_GPU_PRECISION=Float64 julia --project=. -t auto advanced/RICH/LHCbRich1Offload.jl
```

With `RICH_DRAW=0` the script makes no plots and no drawings, and does not load Makie, which saves
its loading time on a server:

```sh
RICH_DRAW=0 julia --project=. -t auto advanced/RICH/LHCbRich1Offload.jl
```

In the GPU mode, the photons of `RICH_BATCH` events (100 by default) are offloaded together. A GPU
runs faster per photon with larger batches, up to the number of photons it can propagate at once.

On NVIDIA GPUs, `RICH_INLINE=1` compiles the kernel with all its functions inlined
(`always_inline=true`). On a Tesla T4 the kernel is then about 25% faster (1.1–1.5 µs instead of
1.7–2.1 µs per photon, in runs of 2000 events), but its compilation takes about 1.5 minutes.

`RICHKernelInfo.jl` (NVIDIA GPUs only) reports the registers, the local memory and the occupancy of
the GPU kernel, the kernel time per photon for several workgroup sizes, batch sizes and limits of
registers per thread, with all the functions inlined or compiled separately (`always_inline=true`,
`rdc=true`), the stack frame and the register spills of each function of the kernel, and the variables
that its main functions keep on the stack (from the LLVM code). It does not need Nsight Compute:

```sh
julia --project=. advanced/RICH/RICHKernelInfo.jl
```

The kernel times are measured with the photons of about 1250 events (500 000 photons), simulated
with the generator of the example. With the photons of a single event, which come from one track,
the times are not representative and can rank the variants differently from full runs.

## Simplifications

- One particle per event, and no magnetic field.
- The reconstruction takes the track direction and momentum from the generator, as if a tracking
  system measured them perfectly. It also takes the radiator of each photon from the Monte Carlo
  truth.
- The photodetectors have no pixels, so the hit position is exact.
- The aerogel refractive index is constant, so there is no chromatic dispersion for the aerogel.
  Its resolution is therefore better than for a real aerogel.
- The light goes directly from the spherical mirrors to the photodetectors. The final LHCb RICH1
  design adds flat secondary mirrors.
- The run uses one thread.

## Files

- `RICH.lit`: Literate source of the example (source of truth)
- `RICH.jl`, `RICH.ipynb`: script and notebook generated from `RICH.lit`
- `RICHDetector.jl`: detector parameters, materials, optical properties and geometry
- `RICHOffload.lit`, `RICHOffload.jl`, `RICHOffload.ipynb`: variant with the optical photons offloaded
- `RICHOffloadGPU.lit`, `RICHOffloadGPU.jl`, `RICHOffloadGPU.ipynb`: variant with the photons offloaded to a GPU in batches
- `RICHTracer.jl`: stand-alone propagator of optical photons (module `RICHOptics`) using the Geom4hep
  navigation, and `exportGDML`/`RICHTracer` to build it for this detector
- `RICHTracerGPU.jl`: kernel, random number generator and batch transfer to run the propagator on a
  GPU (module `RICHGPU`)
- `Schematic-RICH-detector.png`: schematic of the detector
- `LHCbRich1.lit`, `LHCbRich1.jl`, `LHCbRich1.ipynb`: the simulation with the real LHCb RICH1 geometry read from GDML
- `LHCbRich1Offload.lit`, `LHCbRich1Offload.jl`, `LHCbRich1Offload.ipynb`: the LHCb RICH1 simulation with the optical photons offloaded to `RICHTracer.jl`
- `LHCbRich1Pythia.lit`, `LHCbRich1Pythia.jl`, `LHCbRich1Pythia.ipynb`: the LHCb RICH1 simulation with b b̄ events from PYTHIA8 and particle identification with overlapping rings

After you edit `RICH.lit`, regenerate the script and the notebook:

```julia
using Literate
Literate.script("advanced/RICH/RICH.lit", "advanced/RICH", name="RICH", keep_comments=false, documenter=true, credit=false)
Literate.notebook("advanced/RICH/RICH.lit", "advanced/RICH", name="RICH", execute=false, documenter=true)
```
