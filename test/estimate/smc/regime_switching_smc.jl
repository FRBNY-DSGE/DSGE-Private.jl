using DSGE, ModelConstructors, HDF5, Random, JLD2, FileIO, SMC, Test, Distributions, StateSpaceRoutines, Dates
using Distributed

path = dirname(@__FILE__)

n_workers = 0
myprocs   = Int[]
if n_workers > 0
    ENV["frbnyjuliamemory"] = "6G"
    myprocs = addprocs_frbny(n_workers)
end
if nprocs() > 1
    @everywhere using DSGE, ModelConstructors, SMC, OrderedCollections
end

if VERSION < v"1.5"
    ver = "111"
elseif VERSION < v"1.7"
    ver = "150"
else
    ver = "1126"
end

regenerate_sim_data = false
#########################
# Regime-switching test #
# w/ An-Schorfheide     #
#########################
m = AnSchorfheide()

# Set up SMC
m <= Setting(:sampling_method, :SMC)
m <= Setting(:data_vintage, "210101")
m <= Setting(:cond_vintage, "210101")
m <= Setting(:n_Φ, 100)
m <= Setting(:λ, 3.0)
m <= Setting(:n_particles, 1000)
m <= Setting(:n_smc_blocks, 1)
m <= Setting(:use_parallel_workers, nprocs() > 1)
m <= Setting(:step_size_smc, 0.5)
# 3 MH steps per stage, as in production. With acceptance per MH step (N3), 1 step mixes
# too little here: over seeds 1-10 and 1793 the 1.4 bound below failed at 4 of 11 (up to
# 3.55, posterior means stuck 7-8 sds away), the 0.6 bound at 1. With 3 steps all 11 pass
# with room: 0.27-0.39 against 0.6, 1.01-1.16 against 1.4.
m <= Setting(:n_mh_steps_smc, 3)
m <= Setting(:resampler_smc, :polyalgo)
m <= Setting(:target_accept, 0.25)

m <= Setting(:mixture_proportion, .9)
m <= Setting(:tempering_target, 0.95)
m <= Setting(:resampling_threshold, .5)
m <= Setting(:use_fixed_schedule, true)

sim_filepath = joinpath(path, "..", "..", "reference/sim_data_regswitch_anschorfheide.h5")
if regenerate_sim_data
    simulate_data(m; filepath = sim_filepath)
end
data = h5read(sim_filepath, "data")

true_lik = DSGE.likelihood(m, data)

m <= Setting(:saveroot, normpath(joinpath(dirname(@__FILE__), "save")))

# With regime-switching
m <= Setting(:regime_switching, true, true, "rs2", "") # For file output purposes
m <= Setting(:n_regimes, 3)
m <= Setting(:regime_dates, Dict(1 => date_presample_start(m), 2 => DSGE.iterate_quarters(Date(1960, 3, 31), 50),
                                 3 => DSGE.iterate_quarters(Date(1960, 3, 31), 100)))
setup_regime_switching_inds!(m)
m <= Setting(:model2para_regimes, Dict{Int, Int}(1 => 1, 2 => 1, 3 => 2))

for i in 1:length(m.parameters)
    for k in 1:2
        ModelConstructors.set_regime_val!(m.parameters[i], k, m.parameters[i].value)
    end
end

param_mat = repeat([1 1 2], length(m.parameters))

DSGE.setup_param_regimes!(m, param_mat)

sys = compute_system(m)

regswitch_lik = DSGE.likelihood(m, data)

@testset "Estimate regime-switching AnSchorfheide with SMC (approx. 8 min.)" begin

    @test true_lik == regswitch_lik

    # Regime switching estimation
    true_para = ModelConstructors.get_values(m.parameters)
    # Seed 1793, as before #9; all 11 seeds checked pass with 3 MH steps (see above).
    DSGE.smc2(m, data; regime_switching = true, run_csminwel = false,
              verbose = :none, smc_seed = 1793)
    saved_smc = load(rawpath(m, "estimate", "smc_cloud.jld2"))
    @test saved_smc["smc_seed"] == UInt64(1793)
    #= Old: seed 2
    # Seed 2 keeps this finite-particle accuracy check away from its 0.6 boundary.
    DSGE.smc2(m, data; regime_switching = true, run_csminwel = false,
              verbose = :none, smc_seed = 2)
    saved_smc = load(rawpath(m, "estimate", "smc_cloud.jld2"))
    @test saved_smc["smc_seed"] == UInt64(2)
    =#
    @test saved_smc["smc_seed_version"] == SMC.SMC_SEED_VERSION

    posterior_means = vec(mean(load_draws(m, :full), dims = 1))
    # Resampling in load_draws is seeded from the cloud's smc_seed: repeated reads agree
    @test load_draws(m, :full) == load_draws(m, :full)

    @test length(posterior_means) == length(m.parameters) * 2
    # τ is less precisely recovered by this fixed simulated sample; apply the
    # existing wider bound to it while retaining the stricter bound elsewhere.
    # Index 23 sets the wider statistic at every seed (about 1.1): this sample's posterior
    # is 5-7 posterior sds from the true value there at every seed, so the gap is the
    # data, not SMC.
    inds = vcat(2:4, 7:16, 18:20, 24:27, 29:length(posterior_means))
    @test maximum(abs.(true_para[inds] - posterior_means[inds])) < .6
    inds2 = [1, 5, 17, 21, 23]
    @test maximum(abs.(true_para[inds2] - posterior_means[inds2])) < 1.4
end

# Tear down only the workers this script self-spawned (leave any launched via `julia -p N`).
if !isempty(myprocs)
    rmprocs(myprocs)
end
