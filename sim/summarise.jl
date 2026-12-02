# Rejection rates for a finished (or partly finished) task. See sim/README.md.
#
#   julia --project=sim sim/summarise.jl --task 7 [options]
#
# Options:
#   --task N       task 1–7 (required)
#   --outdir DIR   output directory of the run (default: sim/results)
#   --all          also show one-sided tests and uncalibrated rows
#
# Prints a Markdown table of two-sided rejection rates at α = 0.05 with exact
# 95% intervals, and writes all rows to DIR/task<N>/summary.arrow.

include(joinpath(@__DIR__, "src", "PermSim.jl"))
using .PermSim
using .PermSim: Arrow, DataFrame, summarise_task

function parse_args(args)
    opts = Dict{String,Any}("outdir" => joinpath(@__DIR__, "results"), "all" => false)
    i = 1
    while i <= length(args)
        key = lstrip(args[i], '-')
        if key == "all"
            opts[key] = true
        elseif key == "task"
            opts[key] = parse(Int, args[i + 1])
            i += 1
        elseif key == "outdir"
            opts[key] = args[i + 1]
            i += 1
        else
            error("unknown argument $(args[i])")
        end
        i += 1
    end
    haskey(opts, "task") || error("--task is required")
    return opts
end

function fmt(x)
    return x isa AbstractFloat ? string(round(x; digits=3)) : string(x)
end

function markdown_table(io, df)
    println(io, "| ", join(names(df), " | "), " |")
    println(io, "|", repeat("---|", size(df, 2)))
    for row in eachrow(df)
        println(io, "| ", join(fmt.(values(row)), " | "), " |")
    end
    return nothing
end

function main(args)
    opts = parse_args(args)
    dir = joinpath(opts["outdir"], "task$(opts["task"])")
    s = summarise_task(dir)
    Arrow.write(joinpath(dir, "summary.arrow"), s)
    shown = opts["all"] ? s : s[(s.side .== "twosided") .& s.calibrated, :]
    cols = [:cell, :method, :formula, :nsubj, :nitem, :residuals, :coefname,
            :statistic, :side, :n, :nerr, :singular, :rate, :lower, :upper]
    markdown_table(stdout, shown[:, cols])
    return nothing
end

main(ARGS)
