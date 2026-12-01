# Running cells and tasks; replaces LMMPerm's Slurm/DrWatson/Distributed runner.

"""
    WarningCounter()

Logger that counts warnings by kind instead of printing them: optimizer limits (`maxtime`, `maxeval`), roundoff, the [`inflation_factor`](@ref) rank warning, and anything else.
"""
struct WarningCounter <: AbstractLogger
    counts::Dict{Symbol,Int}
end

const WARNING_KINDS = (:maxtime, :maxeval, :roundoff, :rank, :other)

function WarningCounter()
    return WarningCounter(Dict(k => 0 for k in WARNING_KINDS))
end

function Logging.min_enabled_level(::WarningCounter)
    return Logging.Warn
end

function Logging.shouldlog(::WarningCounter, args...)
    return true
end

function Logging.catch_exceptions(::WarningCounter)
    return true
end

function Logging.handle_message(logger::WarningCounter, level, message, args...;
                                kwargs...)
    msg = string(message)
    kind = if occursin("MAXTIME_REACHED", msg)
        :maxtime
    elseif occursin("MAXEVAL_REACHED", msg)
        :maxeval
    elseif occursin("roundoff", msg)
        :roundoff
    elseif occursin("rank", msg)
        :rank
    else
        :other
    end
    logger.counts[kind] += 1
    return nothing
end

"""
    replicate_seed(c, rep)

Seed for replicate `rep` of cell `c`.
As in LMMPerm, the seed depends only on `rep`: cells that share the data parameters analyse the same data sets (common random numbers), so methods and variants can be compared replicate by replicate.
Results do not depend on the number of threads or the order in which replicates run.
"""
function replicate_seed(c, rep::Integer)
    return rep
end

"""
    run_replicate(c, rep)

Simulate one data set for cell `c`, fit the analysis model and apply the cell's method.
Returns the method's result rows, each with the replicate number, whether the analysis model's fit is singular, the runtime and the warning counts added.
Errors are caught and recorded in the `error` column, so that a single failing replicate does not stop the run.
"""
function run_replicate(c, rep::Integer)
    rng = StableRNG(replicate_seed(c, rep))
    logger = WarningCounter()
    err = ""
    singular = missing
    rows = NamedTuple[]
    runtime = @elapsed with_logger(logger) do
        try
            dat = simulate_design(rng, c)
            dat.dv = simulate_response(rng, c, dat)
            dat.cB = Float64.(dat.condition .== "B")
            m = fit_analysis(c, dat)
            singular = issingular(m)
            rows = METHOD_FUNCTIONS[c.method](rng, c, m, dat)
        catch e
            err = sprint(showerror, e)
        end
        return nothing
    end
    if isempty(rows)
        rows = [(; coefname="", statistic="", side="",
                 pval=missing, reject=false)]
    end
    counts = (; (Symbol(:warn_, k) => logger.counts[k] for k in WARNING_KINDS)...)
    return [merge((; c.task, c.cell, rep), r, (; singular, runtime, error=err),
                  counts)
            for r in rows]
end

"""
    run_cell(c; progress=true)

Run all `c.nrep` replicates of cell `c`, multithreaded over replicates, and return the results as a `DataFrame`.
"""
function run_cell(c; progress=true)
    results = Vector{Vector{NamedTuple}}(undef, c.nrep)
    done = Threads.Atomic{Int}(0)
    Threads.@threads :dynamic for rep in 1:(c.nrep)
        results[rep] = run_replicate(c, rep)
        n = Threads.atomic_add!(done, 1) + 1
        if progress && (n % max(1, c.nrep ÷ 10) == 0)
            @info "task $(c.task) cell $(c.cell): $n / $(c.nrep) replicates"
        end
    end
    return DataFrame(reduce(vcat, results))
end

"""
    run_task(task; outdir, cells=:, nrep=nothing, nperm=nothing, progress=true)

Run the cells of `task` and write one Arrow file per cell to `outdir/task<task>/`, plus `grid.arrow` with the parameters of all cells.
Cells whose output file already exists are skipped, so an interrupted run can be resumed.

`cells` selects a subset of cells by number; `nrep` and `nperm` override the cell parameters (for a reduced run).
"""
function run_task(task::Integer; outdir, cells=:, nrep=nothing, nperm=nothing,
                  progress=true)
    grid = task_grid(task)
    if !isnothing(nrep)
        grid = [merge(c, (; nrep)) for c in grid]
    end
    if !isnothing(nperm)
        grid = [merge(c, (; nperm)) for c in grid]
    end
    dir = mkpath(joinpath(outdir, "task$task"))
    Arrow.write(joinpath(dir, "grid.arrow"), DataFrame(flatten_cell.(grid)))
    for c in grid[cells]
        file = joinpath(dir, "cell$(lpad(c.cell, 4, '0')).arrow")
        if isfile(file)
            @info "skipping task $task cell $(c.cell): $file exists"
            continue
        end
        @info "task $task cell $(c.cell) / $(length(grid))" flatten_cell(c)
        t = @elapsed res = run_cell(c; progress)
        Arrow.write(file, res)
        nerr = count(!isempty, res.error)
        @info "finished task $task cell $(c.cell) in $(round(t; digits=1)) s" nerr
    end
    return dir
end
