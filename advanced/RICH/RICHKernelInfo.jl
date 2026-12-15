# Resources and occupancy of the GPU kernel of LHCbRich1Offload (NVIDIA GPUs only), without Nsight Compute.
#
#   julia --project advanced/RICH/RICHKernelInfo.jl
#
# Runs LHCbRich1Offload.jl with a few events and no drawings, then simulates enough events to collect
# 500 000 optical photons (RICH_KERNEL_PHOTONS if larger) and, with these photons:
#  1. compiles the propagation kernel for several workgroup sizes and prints, for each: registers per
#     thread, local memory per thread (stack and register spills, which live in slow device memory),
#     theoretical occupancy, and kernel time per photon;
#  2. prints the kernel time per photon for several batch sizes (number of photons per launch);
#  3. compiles the kernel with several limits of registers per thread (`maxregs`) and prints the same
#     quantities: more registers mean fewer spills to local memory, but fewer threads per SM;
#  4. compiles the kernel with all its functions inlined (`always_inline=true`, no calls into Geom4hep)
#     and as relocatable device code (`rdc=true`, each function gets its own registers), and prints the
#     same quantities with the compilation time;
#  5. saves the PTX code of the kernel (all its functions) and assembles it again with `ptxas --verbose`,
#     which reports the register spills of each function and, with `--compile-only` (where the stacks of
#     the functions are not added to the kernel's), the stack frame of each function;
#  6. saves the LLVM code of the kernel and lists the stack variables (`alloca`) of its main functions,
#     with their LLVM types and sizes: the structs that the compiler could not keep in registers.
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
const extraoptions = Ref{NamedTuple}((;))                # compiler options added to KernelAbstractions'
function CU.cufunction(f::typeof(RICHGPU.gpu_propagate_kernel!), tt::Type=Tuple{}; kwargs...)
    kernel = invoke(CU.cufunction, Tuple{Any,Any}, f, tt; kwargs..., extraoptions[]...)
    recorded[] = (kernel, values(kwargs))
    return kernel
end

dev = CU.device()
attr(a) = CU.attribute(dev, a)
nsm = attr(CU.DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT)
@printf "\n%s, compute capability %s, %d SMs, %d registers and %d threads per SM, stack limit %d bytes\n" CU.name(dev) CU.capability(dev) nsm attr(CU.DEVICE_ATTRIBUTE_MAX_REGISTERS_PER_MULTIPROCESSOR) attr(CU.DEVICE_ATTRIBUTE_MAX_THREADS_PER_MULTIPROCESSOR) CU.limit(CU.LIMIT_STACK_SIZE)

batches = (5_000, 10_000, 20_000, 50_000, 100_000, 200_000, 500_000)
nbatch = parse(Int, get(ENV, "RICH_KERNEL_PHOTONS", "200000"))

# Sample of photons: the photons of as many events as needed for the largest launch, simulated with the
# generator of the example (π, K and p between 2 and 100 GeV/c), in the order of the events as in the
# batches of the example. `recordPaths` makes each worker append the photons of its events to
# `eventPhotons`. The photons of a single event are not representative: they come from one track, and
# the time of a photon depends on where it is emitted.
function samplephotons(nphotons; perevent=400)
    sample = PhotonState{T}[]
    nevents = 0
    setall!(app; mode = :offload, recordPaths = true)
    while length(sample) < nphotons
        foreach(d -> empty!(d.eventPhotons), app.simdata)
        n = max(10, cld(nphotons - length(sample), perevent))
        beamOn(app, n)
        nevents += n
        for d in app.simdata
            append!(sample, PhotonState{T}(p) for p in d.eventPhotons)
        end
    end
    setall!(app; recordPaths = false)
    foreach(d -> empty!(d.eventPhotons), app.simdata)
    return sample, nevents
end
tsample = @elapsed photons, nevents = samplephotons(max(nbatch, maximum(batches)))
@printf "photons of %d events (%d photons, simulated in %.0f s), precision %s\n" nevents length(photons) tsample T

# kernel time per photon for the first `n` photons, launched at once, repeated to measure ≥ 200 000 photons
function kerneltime(n; workgroupsize=256, backend=gpu)
    times = Dict{Symbol,Float64}()
    reps = cld(200_000, n)
    for _ in 1:reps
        offload(backend, data.gputracer, photons[1:n]; workgroupsize, maxlaunch=n, times)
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
        open(io -> CUDA.@device_code_ptx(io=io, dump_module=true, offload(gpu, data.gputracer, photons[1:wg]; workgroupsize=wg)), ptxfile, "w")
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

#---3. Register limits--------------------------------------------------------------------------------
@printf "\nkernel time for %d photons vs limit of registers per thread (workgroup 256)\n" nbatch
@printf "%8s %9s %10s %9s %9s %11s\n" "maxregs" "registers" "local [B]" "blocks/SM" "occupancy" "per photon"
for maxregs in (64, 80, 96, 128, 168, 255)
    extraoptions[] = (; maxregs)
    recorded[] = nothing
    offload(gpu, data.gputracer, photons[1:256]; workgroupsize=256)        # compiles the kernel
    isnothing(recorded[]) && break
    kernel, _ = recorded[]
    @printf "%8d %9d %10d %9d %8.1f%% %8.2f µs\n" maxregs CU.registers(kernel) CU.memory(kernel)[:local] CU.active_blocks(kernel.fun, 256) 100CU.occupancy(kernel.fun, 256) 1e6kerneltime(nbatch)
end
extraoptions[] = (;)

#---4. Inlined and relocatable variants of the kernel---------------------------------------------------
@printf "\nkernel time for %d photons, variants of the compilation (workgroup 256)\n" nbatch
@printf "%-22s %9s %10s %9s %9s %11s %12s\n" "backend" "registers" "local [B]" "blocks/SM" "occupancy" "per photon" "compile [s]"
for (label, backend) in [("default", CUDABackend()), ("always_inline=true", CUDABackend(always_inline=true)),
                         ("rdc=true", CUDABackend(rdc=true))]
    recorded[] = nothing
    try
        tcompile = @elapsed offload(backend, data.gputracer, photons[1:256]; workgroupsize=256)
        kernel, _ = recorded[]
        @printf "%-22s %9d %10d %9d %8.1f%% %8.2f µs %12.1f\n" label CU.registers(kernel) CU.memory(kernel)[:local] CU.active_blocks(kernel.fun, 256) 100CU.occupancy(kernel.fun, 256) 1e6kerneltime(nbatch; backend) tcompile
    catch err
        @printf "%-22s failed: %s\n" label first(sprint(showerror, err), 300)
    end
end

#---5. Stack frames of the functions of the kernel---------------------------------------------------
# The PTX module of the kernel (with all its functions, `dump_module=true`) is assembled again with
# `ptxas --verbose`, which reports for each function its stack frame and register spills:
#   ptxas info    : Function properties for julia__trace_10_27031
#       6144 bytes stack frame, 120 bytes spill stores, 120 bytes spill loads
#   ptxas info    : Used 128 registers, 6904 bytes cumulative stack size, ...
function ptxasframes(ptxfile, arch; options=String[])
    buf = IOBuffer()                                       # ptxas writes its report to stdout or stderr
    run(pipeline(ignorestatus(`$(CU.CUDA_Compiler.ptxas()) --verbose $options --gpu-name $arch --output-file /dev/null $ptxfile`); stdout=buf, stderr=buf))
    log = String(take!(buf))
    frames = Tuple{String,Int,Int,Int}[]                  # (function, stack frame, spill stores, spill loads)
    name = ""
    for line in split(log, '\n')
        if (m = match(r"Function properties for (\S+)", line)) !== nothing
            name = m[1]
        elseif (m = match(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", line)) !== nothing
            push!(frames, (name, parse(Int, m[1]), parse(Int, m[2]), parse(Int, m[3])))
        end
    end
    used = [m.match for m in eachmatch(r"Used \d+ registers[^\n]*", log)]
    return sort!(frames; by = f -> -f[2]), used, log
end

# without ptxas: the local memory that the PTX code declares in each function (`__local_depotK[N]`)
function ptxframes(ptxfile)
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

short(s) = first(replace(s, r"^julia_" => "", r"_\d+$" => ""), 100)
if isfile(ptxfile) && filesize(ptxfile) > 0
    arch = "sm_" * join(Int[CU.capability(dev).major, CU.capability(dev).minor])
    frames, used, log = try
        ptxasframes(ptxfile, arch)
    catch err
        Tuple{String,Int,Int,Int}[], String[], sprint(showerror, err)
    end
    if !isempty(frames)
        @printf "\nptxas --verbose on %s (workgroup 128, %d functions)\n" ptxfile length(frames)
        foreach(u -> println("  ", u), used)
        @printf "%12s %14s %13s  %s\n" "stack [B]" "spill stores" "spill loads" "function"
        for (f, stack, st, ld) in frames
            (stack > 0 || st > 0) && @printf "%12d %14d %13d  %s\n" stack st ld short(f)
        end
        @printf "%d functions without stack frame\n" count(f -> f[2] == 0 && f[3] == 0, frames)
        cframes, _, clog = try
            ptxasframes(ptxfile, arch; options=["--compile-only"])
        catch err
            Tuple{String,Int,Int,Int}[], String[], sprint(showerror, err)
        end
        if isempty(cframes)
            @warn "ptxas --compile-only did not report the functions" log=first(clog, 2000)
        else
            @printf "\nptxas --verbose --compile-only: stack frame of each function (the kernel's stack is its own frame plus\nthe frames of the deepest chain of calls)\n"
            @printf "%12s %14s %13s  %s\n" "stack [B]" "spill stores" "spill loads" "function"
            for (f, stack, st, ld) in cframes
                (stack > 0 || st > 0) && @printf "%12d %14d %13d  %s\n" stack st ld short(f)
            end
            @printf "%d functions without stack frame\n" count(f -> f[2] == 0 && f[3] == 0, cframes)
        end
    else
        @warn "ptxas did not report the functions, local memory from the PTX code instead" log=first(log, 2000)
        frames = ptxframes(ptxfile)
        @printf "\nPTX code in %s: %d functions, local memory per function (before ptxas)\n" ptxfile length(frames)
        @printf "%10s %12s %12s  %s\n" "local [B]" "returns [B]" "params [B]" "function"
        for (f, depot, ret, par) in frames
            (depot > 0 || ret > 0) && @printf "%10d %12d %12d  %s\n" depot ret par short(f)
        end
    end
else
    @warn "no PTX code captured"
end

#---6. Stack variables of the functions, from the LLVM code-------------------------------------------
# The LLVM code (optimized, as given to the back-end) of the kernel and all its functions is saved;
# the variables that remain on the stack are its `alloca` instructions, e.g.
#   %"new::NavState" = alloca [172 x i8], align 4
# The sizes ignore the padding inside structs. ptxas adds the spills to these.

# size in bytes of an LLVM type, without padding (0 if unknown)
function llvmsize(t::AbstractString)
    t = strip(t)
    t in ("float", "i32") && return 4
    t in ("double", "i64", "ptr") && return 8
    t == "half" && return 2
    endswith(t, "*") && return 8
    startswith(t, "ptr addrspace") && return 8
    (m = match(r"^i(\d+)$", t)) !== nothing && return cld(parse(Int, m[1]), 8)
    (m = match(r"^[\[<](\d+) x (.+)[\]>]$", t)) !== nothing && return parse(Int, m[1]) * llvmsize(m[2])
    if (m = match(r"^<?\{(.*)\}>?$", t)) !== nothing        # struct: split at the top-level commas
        total, depth, start = 0, 0, 1
        body = m[1]
        for (k, c) in pairs(body)
            c in "[{<(" && (depth += 1)
            c in "]}>)" && (depth -= 1)
            if c == ',' && depth == 0
                total += llvmsize(body[start:prevind(body, k)]); start = nextind(body, k)
            end
        end
        return total + llvmsize(body[start:end])
    end
    return 0
end

function stackvariables(llfile)
    vars = Dict{String,Vector{Tuple{String,String,Int}}}()   # function => (variable, type, bytes)
    fname = ""
    for line in eachline(llfile)
        if (m = match(r"^define\b.*?@(\"[^\"]+\"|[\w.$]+)\(", line)) !== nothing
            fname = strip(m[1], '"')
        elseif startswith(line, "}")
            fname = ""
        elseif !isempty(fname) && (m = match(r"^\s*(%\S+) = alloca (.+?)(?:, align \d+)?(?:, addrspace\(\d+\))?(?:, !.*)?$", line)) !== nothing
            push!(get!(vars, fname, Tuple{String,String,Int}[]), (m[1], m[2], llvmsize(m[2])))
        end
    end
    return vars
end

llfile = joinpath(pwd(), "RICHKernel_$T.ll")
try
    open(io -> CUDA.@device_code_llvm(io=io, dump_module=true, debuginfo=:none,
                                      offload(gpu, data.gputracer, photons[1:192]; workgroupsize=192)), llfile, "w")
catch err
    @warn "could not save the LLVM code" exception=err
end
if isfile(llfile) && filesize(llfile) > 0
    vars = stackvariables(llfile)
    totals = sort!([(f, sum(v -> v[3], vs; init=0)) for (f, vs) in vars]; by = x -> -x[2])
    @printf "\nLLVM code saved in %s (workgroup 192): stack variables of %d functions\n" llfile length(vars)
    @printf "%10s %10s  %s\n" "bytes" "variables" "function"
    for (f, total) in totals
        @printf "%10d %10d  %s\n" total length(vars[f]) short(f)
    end
    for (f, total) in totals[1:min(end, 6)]
        @printf "\n%s: %d bytes in %d variables\n" short(f) total length(vars[f])
        for (v, t, bytes) in sort(vars[f]; by = x -> -x[3])
            @printf "%8d  %-40s %s\n" bytes first(v, 40) first(t, 80)
        end
    end
else
    @warn "no LLVM code captured"
end

