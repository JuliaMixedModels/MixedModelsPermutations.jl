# Rejection rates from the per-cell result files.

"""
    calibrated(method, formula, coefname)

Whether the rows for `coefname` are a calibrated test of that coefficient.
The permutation test only tests the coefficients in `FORMULAS[formula].tested` (the others are fixed at their estimates); the other methods test every coefficient.
"""
function calibrated(method::AbstractString, formula::AbstractString,
                    coefname::AbstractString)
    method == "permutation" || return true
    return coefname in FORMULAS[Symbol(formula)].tested
end

"""
    clopper_pearson(k, n, level=0.95)

Exact (Clopper–Pearson) confidence interval for a binomial proportion with `k` successes out of `n`.
"""
function clopper_pearson(k::Integer, n::Integer, level=0.95)
    a = (1 - level) / 2
    lower = k == 0 ? 0.0 : quantile(Beta(k, n - k + 1), a)
    upper = k == n ? 1.0 : quantile(Beta(k + 1, n - k), 1 - a)
    return lower, upper
end

"""
    summarise_task(dir; level=0.95)

Read `grid.arrow` and the cell files in `dir` (one task's output directory) and return the rejection rate for every cell, coefficient, statistic and side, with an exact `level` confidence interval.
Failed replicates are excluded and counted in `nerr`.
The `calibrated` column marks the rows that test their coefficient (see [`calibrated`](@ref)); under H₀ their rejection rate is the type-I error rate.
"""
function summarise_task(dir; level=0.95)
    grid = DataFrame(Arrow.Table(joinpath(dir, "grid.arrow")))
    files = sort(filter(f -> startswith(f, "cell") && endswith(f, ".arrow"),
                        readdir(dir)))
    parts = DataFrame[]
    for f in files
        res = DataFrame(Arrow.Table(joinpath(dir, f)))
        nerr = length(unique(res.rep[.!isempty.(res.error)]))
        ok = filter(r -> isempty(r.error), res)
        nrow(ok) == 0 && continue
        s = combine(groupby(ok, [:task, :cell, :coefname, :statistic, :side]),
                    :reject => length => :n,
                    :reject => count => :k,
                    :singular => (x -> mean(skipmissing(x))) => :singular)
        s.nerr .= nerr
        push!(parts, s)
    end
    isempty(parts) && error("no results in $dir")
    s = reduce(vcat, parts)
    s.rate = s.k ./ s.n
    ci = clopper_pearson.(s.k, s.n, level)
    s.lower = first.(ci)
    s.upper = last.(ci)
    s = innerjoin(grid, s; on=[:task, :cell])
    s.calibrated = calibrated.(s.method, s.formula, s.coefname)
    return s
end
