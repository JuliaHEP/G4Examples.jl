# Resources and occupancy of the GPU kernel of LHCbRich1Offload (NVIDIA GPUs only), without Nsight Compute.
#
#   julia --project advanced/RICH/RICHKernelInfo.jl
#
# Runs LHCbRich1Offload.jl with a few events and no drawings, then, with the photons of one event repeated:
#  1. compiles the propagation kernel for several workgroup sizes and prints, for each: registers per
#     thread, local memory per thread (stack and register spills, which live in slow device memory),
#     theoretical occupancy, and kernel time per photon;
#  2. prints the kernel time per photon for several batch sizes (number of photons per launch);
#  3. saves the PTX code of the kernel and lists the local memory (stack frame) of each of its functions,
#     with the size of the values they return, which go through the stack.
#
# KernelAbstractions does not expose the compiled CUDA kernel, so a method of `cufunction`, more specific
# than CUDA.jl's, records it. This relies on KernelAbstractions compiling through `cufunction`, which is
# the case for CUDA.jl 6.6 (CUDACore 6.6).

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
batches = (5_000, 10_000, 20_000, 50_000, 100_000, 200_000, 500_000)
nbatch = parse(Int, get(ENV, "RICH_KERNEL_PHOTONS", "200000"))
photons = [PhotonState{T}(p) for p in evt.eventPhotons]
photons = repeat(photons, cld(max(nbatch, maximum(batches)), length(photons)))
@printf "photons of one event (%d photons), repeated, precision %s\n" length(evt.eventPhotons) T

# kernel time per photon for the first `n` photons, launched at once, repeated to measure ≥ 200 000 photons
function kerneltime(n; workgroupsize=256)
    times = Dict{Symbol,Float64}()
    reps = cld(200_000, n)
    for _ in 1:reps
        offload(gpu, data.gputracer, photons[1:n]; workgroupsize, maxlaunch=n, times)
    end
    return times[:kernel] / (reps * n)
end

#---1. Workgroup sizes---------------------------------------------------------------------------------
ptxfile = joinpath(pwd(), "RICHKernel_$T.ptx")
kernels = Dict{Int,Any}()
@printf "\nkernel time for %d photons\n" nbatch
@printf "%9s %10s %9s %10s %10s %9s %9s %11s\n" "workgroup" "maxthreads" "registers" "local [B]" "shared [B]" "blocks/SM" "occupancy" "per photon"
for wg in (32, 64, 128, 256, 512)
    recorded[] = nothing
    if wg == 128      # a size the example did not compile: the PTX hook only sees kernels being compiled
        open(io -> CUDA.@device_code_ptx(io=io, offload(gpu, data.gputracer, photons[1:wg]; workgroupsize=wg)), ptxfile, "w")
    else
        offload(gpu, data.gputracer, photons[1:wg]; workgroupsize=wg)      # compiles the kernel
    end
    if isnothing(recorded[])
        @warn "the kernel was not compiled through `cufunction`: this CUDA.jl version is not supported"
        break
    end
    kernel, options = recorded[]
    kernels[wg] = kernel
    mem = CU.memory(kernel)
    @printf "%9d %10s %9d %10d %10d %9d %8.1f%% %8.2f µs\n" wg something(get(options, :maxthreads, nothing), "-") CU.registers(kernel) mem[:local] mem[:shared] CU.active_blocks(kernel.fun, wg) 100CU.occupancy(kernel.fun, wg) 1e6kerneltime(nbatch; workgroupsize=wg)
end

#---2. Batch sizes-------------------------------------------------------------------------------------
if haskey(kernels, 256)
    resident = nsm * CU.active_blocks(kernels[256].fun, 256) * 256
    @printf "\nkernel time per photon vs photons per launch (workgroup 256, %d threads resident on the GPU)\n" resident
    @printf "%10s %8s %11s\n" "photons" "waves" "per photon"
    for n in batches
        @printf "%10d %8.2f %8.2f µs\n" n n/resident 1e6kerneltime(n)
    end
end

#---3. Stack frames of the functions of the kernel, from the PTX code-----------------------------------
# a function starts with `.entry name(` or `.func (.param ... func_retval0[N]) name(`; its local memory
# is declared as `.local .align A .b8 __local_depotK[N];`. Declarations without a body end with `;`.
function stackframes(ptxfile)
    frames = Tuple{String,Int,Int,Int}[]                  # (function, local depot, returned bytes, byval params)
    name, retval, params, inheader = "", 0, 0, false
    for line in eachline(ptxfile)
        if (m = match(r"^\s*(?:\.visible\s+|\.weak\s+)?(\.entry|\.func)\s*(?:\(.*?func_retval0\[(\d+)\]\s*\))?\s*(?:\([^)]*\)\s*)?([\w$]+)\s*\(?", line)) !== nothing
            name = m[1] == ".entry" ? "KERNEL " * m[3] : m[3]
            retval = isnothing(m[2]) ? 0 : parse(Int, m[2])
            params, inheader = 0, !endswith(rstrip(line), ";")
        elseif inheader && (m = match(r"_param_\d+\[(\d+)\]", line)) !== nothing
            params += parse(Int, m[1])
        elseif inheader && (strip(line) == ";" || startswith(strip(line), ")") && endswith(rstrip(line), ";"))
            inheader = false                               # a declaration
        elseif inheader && strip(line) == "{"
            inheader = false
            push!(frames, (name, 0, retval, params))
        elseif (m = match(r"__local_depot\d+\[(\d+)\]", line)) !== nothing && !isempty(frames) && frames[end][1] == name && frames[end][2] == 0
            frames[end] = (name, parse(Int, m[1]), retval, params)
        end
    end
    return sort!(frames; by = f -> -f[2])
end
if isfile(ptxfile) && filesize(ptxfile) > 0
    frames = stackframes(ptxfile)
    short(s) = replace(s, r"^julia_" => "", r"_\d+$" => "")
    @printf "\nPTX code saved in %s (workgroup 128): %d functions, local memory per function (before ptxas)\n" ptxfile length(frames)
    @printf "%10s %12s %12s  %s\n" "local [B]" "returns [B]" "params [B]" "function"
    for (f, depot, ret, par) in frames
        (depot > 0 || ret > 0) && @printf "%10d %12d %12d  %s\n" depot ret par first(short(f), 100)
    end
    @printf "%10d %12s %12s  total of the frames (a call chain uses a subset)\n" sum(f -> f[2], frames; init=0) "" ""
else
    @warn "no PTX code captured"
end
