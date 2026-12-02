using Distributed, ClusterManagers, frbny

ENV["frbnyjuliamemory"] = "8G,h_rt=04:00:00"
worker_dir = joinpath(root, "run", setup, "workers", string(repetition))
mkpath(worker_dir)
cd(worker_dir)
t = time_ns()
added = addprocs_frbny(96; exeflags = `--project=$envdir --startup-file=no --compiled-modules=existing`)
try
    @assert length(added) == 96
    @everywhere using DSGE
    @everywhere benchmark_model = Model1002("ss104")
    @assert length(added) == nworkers()
    record((time_ns() - t) / 1e9; detail = "workers=96")
finally
    rmprocs(added)
end
