# Resources and occupancy of the GPU kernel of LHCbRich1Offload (NVIDIA GPUs only), without Nsight Compute.
#
#   julia --project advanced/RICH/RICHKernelInfo.jl
#
# Runs LHCbRich1Offload.jl with a few events and no drawings, then compiles the propagation kernel for
# several workgroup sizes and prints, for each: registers per thread, local memory per thread (stack and
# register spills, which live in slow device memory), theoretical occupancy, and kernel time per photon
# for a batch made of the photons of one event, repeated.
#
# KernelAbstractions does not expose the compiled CUDA kernel, so a method of `cufunction`, more specific
# than CUDA.jl's, records it. This relies on KernelAbstractions compiling through `cufunction`, which is
# the case for CUDACore 0.x of CUDA.jl 6 (checked against CUDACore 9UHJS).

ENV["RICH_DRAW"] = "0"
haskey(ENV, "RICH_EVENTS") || (ENV["RICH_EVENTS"] = "20")
include(joinpath(@__DIR__, "LHCbRich1Offload.jl"))

gpu isa CUDABackend || error("this script needs an NVIDIA GPU")

const CU = parentmodule(CUDA.cufunction)               # CUDACore (CUDA itself in older versions)
const recorded = Ref{Any}(nothing)
function CU.cufunction(f::typeof(RICHGPU.gpu_propagate_kernel!), tt::Type=Tuple{}; kwargs...)
    kernel = invoke(CU.cufunction, Tuple{Any,Any}, f, tt; kwargs...)
    recorded[] = (kernel, values(kwargs))
    return kernel
end

dev = CU.device()
attr(a) = CU.attribute(dev, a)
nsm = attr(CU.DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT)
@printf "\n%s, compute capability %s, %d SMs, %d registers and %d threads per SM, stack limit %d bytes\n" CU.name(dev) CU.capability(dev) nsm attr(CU.DEVICE_ATTRIBUTE_MAX_REGISTERS_PER_MULTIPROCESSOR) attr(CU.DEVICE_ATTRIBUTE_MAX_THREADS_PER_MULTIPROCESSOR) CU.limit(CU.LIMIT_STACK_SIZE)

if !@isdefined(evt)                                       # the example simulates an event only to draw it
    setall!(app; mode = :offload, recordPaths = true)
    while all(d -> isempty(d.eventPhotons), app.simdata)
        beamOn(app, 1)
    end
    setall!(app; recordPaths = false)
    evt = app.simdata[findlast(d -> !isempty(d.eventPhotons), app.simdata)]
end
photons = [PhotonState{T}(p) for p in evt.eventPhotons]
nbatch = parse(Int, get(ENV, "RICH_KERNEL_PHOTONS", "200000"))
photons = repeat(photons, cld(nbatch, length(photons)))[1:nbatch]
@printf "kernel time for %d photons (one event of %d photons, repeated), precision %s\n\n" nbatch length(evt.eventPhotons) T

@printf "%9s %10s %9s %10s %10s %9s %9s %11s\n" "workgroup" "maxthreads" "registers" "local [B]" "shared [B]" "blocks/SM" "occupancy" "per photon"
for wg in (32, 64, 128, 256, 512)
    recorded[] = nothing
    offload(gpu, data.gputracer, photons[1:wg]; workgroupsize=wg)          # compiles the kernel
    if isnothing(recorded[])
        @warn "the kernel was not compiled through `cufunction`: this CUDA.jl version is not supported"
        break
    end
    kernel, options = recorded[]
    mem = CU.memory(kernel)
    blocks = CU.active_blocks(kernel.fun, wg)
    times = Dict{Symbol,Float64}()
    offload(gpu, data.gputracer, photons; workgroupsize=wg, times)
    @printf "%9d %10s %9d %10d %10d %9d %8.1f%% %8.2f µs\n" wg something(get(options, :maxthreads, nothing), "-") CU.registers(kernel) mem[:local] mem[:shared] blocks 100CU.occupancy(kernel.fun, wg) 1e6times[:kernel]/nbatch
end
