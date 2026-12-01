# Command-line runner for the simulation study. See sim/README.md.
#
#   julia --project=sim -t auto sim/run.jl --task 1 [options]
#
# Options:
#   --task N       task 1–6 (required)
#   --cells A:B    run only cells A to B (default: all)
#   --reduced      100 replicates and 200 permutations per cell
#   --nrep N       replicates per cell (overrides --reduced)
#   --nperm N      permutations / bootstrap replicates (overrides --reduced)
#   --outdir DIR   output directory (default: sim/results)
#   --kr           load the Kenward–Roger comparator (needs RCall and R)
#   --list         print the cells of the task and exit

using LinearAlgebra

include(joinpath(@__DIR__, "src", "PermSim.jl"))
using .PermSim

function parse_args(args)
    opts = Dict{String,Any}("outdir" => joinpath(@__DIR__, "results"),
                            "cells" => Colon(), "reduced" => false,
                            "kr" => false, "list" => false,
                            "nrep" => nothing, "nperm" => nothing)
    i = 1
    while i <= length(args)
        arg = args[i]
        key = lstrip(arg, '-')
        if key in ("reduced", "kr", "list")
            opts[key] = true
        elseif key in ("task", "nrep", "nperm")
            opts[key] = parse(Int, args[i + 1])
            i += 1
        elseif key == "cells"
            a, b = parse.(Int, split(args[i + 1], ':'))
            opts[key] = a:b
            i += 1
        elseif key == "outdir"
            opts[key] = args[i + 1]
            i += 1
        else
            error("unknown argument $arg")
        end
        i += 1
    end
    haskey(opts, "task") || error("--task is required")
    if opts["reduced"]
        opts["nrep"] = something(opts["nrep"], 100)
        opts["nperm"] = something(opts["nperm"], 200)
    end
    return opts
end

function main(args)
    opts = parse_args(args)
    if opts["list"]
        grid = task_grid(opts["task"])
        show(stdout, MIME("text/plain"), PermSim.DataFrame(flatten_cell.(grid));
             allrows=true, allcols=true)
        println()
        return nothing
    end
    # parallelize over replicates, not within linear algebra
    BLAS.set_num_threads(1)
    @info "running with $(Threads.nthreads()) threads"
    run_task(opts["task"]; outdir=opts["outdir"], cells=opts["cells"],
             nrep=opts["nrep"], nperm=opts["nperm"])
    return nothing
end

# loaded at top level, before `main` runs, to avoid world-age errors
if "--kr" in ARGS
    include(joinpath(@__DIR__, "src", "kenwardroger.jl"))
end

main(ARGS)
