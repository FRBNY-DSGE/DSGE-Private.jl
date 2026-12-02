#!/usr/bin/env julia
# Submitted with: julia1126-batch 16 1 benchmarks/precompile_item10/run_on_sge.jl
const root = @__DIR__
const run_dir = joinpath(root, "run")
const julia = "/apps/julia-1.12.6/bin/julia"
const source_depot = joinpath(homedir(), ".julia")
const site_depots = ("/apps/julia-1.12.6/local/share/julia", "/apps/julia-1.12.6/share/julia")

function completed(stage, setup, rep)
    if stage == "likelihood"
        return isfile(joinpath(run_dir, "likelihood_$setup.txt"))
    end
    file = joinpath(run_dir, "measurements.tsv")
    isfile(file) || return false
    any(eachline(file)) do line
        columns = split(line, '\t')
        length(columns) >= 3 && columns[1] == stage &&
            columns[2] == setup && columns[3] == string(rep)
    end
end

function launch(stage, setup, rep)
    if completed(stage, setup, rep)
        println("SKIP completed ", stage, " ", setup, " ", rep)
        return
    end
    envdir = joinpath(run_dir, setup, "env")
    depot = joinpath(run_dir, setup, "depot")
    cmd = `$julia --startup-file=no --project=$envdir $(joinpath(root, "measure.jl")) $stage $setup $rep`
    env = copy(ENV)
    env["JULIA_DEPOT_PATH"] = join((depot, source_depot, site_depots...), ':')
    env["JULIA_PROJECT"] = envdir
    env["JULIA_PKG_PRECOMPILE_AUTO"] = "0"
    env["JULIA_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["GKSwstype"] = "100"
    println("START ", stage, " ", setup, " ", rep, " at ", time())
    flush(stdout)
    run(setenv(cmd, env))
end

println("HOST ", get(ENV, "HOSTNAME", ""), " JOB_ID ", get(ENV, "JOB_ID", ""))
println("A and B use separate writable depots; installed dependencies and existing caches fall back to the shared source depot")
flush(stdout)
for setup in ("A", "B")
    launch("precompile", setup, 0)
end
for stage in ("using", "model")
    for rep in 1:3, setup in ("A", "B")
        launch(stage, setup, rep)
    end
end
for rep in 1:3, setup in ("A", "B")
    launch("workers", setup, rep)
end
for setup in ("A", "B")
    launch("likelihood", setup, 1)
end
println("COMPLETE")
