# Generates test/reference/log_mdd_clouds.jld2 for test/estimate/log_mdd.jl (not run by the suite): two
# well-converged An–Schorfheide SMC runs (N = 2,000, adaptive tempering 0.95, 3 MH steps, about 200 stages,
# 20–40 minutes each),
#   - "full": on test/estimate/smc/reference/smc.h5, with the stage closest to φ = 0.3 kept;
#   - "sub":  the same data with obs_nominalrate missing in the last 4 quarters. This run uses the standard
#             Kalman filter: with use_chand_recursion = true the likelihood is NaN when data are missing.
# Stored as plain matrices (SMC particle layout [parameters loglh logprior old_loglh accept weight]) so the
# file does not depend on the Cloud type. A 40-stage, 2-step run is not good enough for the MDD checks: its SMC
# log MDD is 5 log points low and its cloud puts the bridge below the IS lower bound.
#
# ENV["LOG_MDD_REF_PART"] = "full" or "sub" runs one half (e.g. as two SGE jobs) into the directory
# ENV["LOG_MDD_REF_TMP"]; "merge" writes the reference file from the two halves; "all" (default) does everything.
using DSGE, ModelConstructors, SMC, HDF5, JLD2, FileIO, Random

const data = h5read(joinpath(dirname(@__FILE__), "smc", "reference", "smc.h5"), "data")
const workdir = mktempdir()
const PART = get(ENV, "LOG_MDD_REF_PART", "all")
const TMP = get(ENV, "LOG_MDD_REF_TMP", workdir)

function as_model(name, seed; chand = true)
    m = AnSchorfheide()
    m <= Setting(:saveroot, joinpath(workdir, name))
    m <= Setting(:n_particles, 2_000)
    m <= Setting(:n_Φ, 100)
    m <= Setting(:λ, 2.0)
    m <= Setting(:n_smc_blocks, 1)
    m <= Setting(:use_parallel_workers, false)
    m <= Setting(:step_size_smc, 0.5)
    m <= Setting(:n_mh_steps_smc, 3)
    m <= Setting(:resampler_smc, :systematic)
    m <= Setting(:target_accept, 0.25)
    m <= Setting(:mixture_proportion, 0.9)
    m <= Setting(:use_fixed_schedule, false)
    m <= Setting(:adaptive_tempering_target_smc, 0.95)
    m <= Setting(:resampling_threshold, 0.5)
    m <= Setting(:smc_iteration, 0)
    m <= Setting(:use_chand_recursion, chand)
    m <= Setting(:smc_seed, seed)
    return m
end
const periods = collect(size(data, 2)-3:size(data, 2))

if PART in ("all", "full")
    m = as_model("full", 11)
    cloud = DSGE.smc2(m, data; verbose = :none, run_csminwel = false, save_intermediate = true,
                      intermediate_stage_increment = 1)
    file = rawpath(m, "estimate", "smc_cloud.jld2")
    stagefiles = Base.filter(f -> occursin("_stage=", f), readdir(dirname(file); join = true))
    φs = [load(f, "cloud").tempering_schedule[end] for f in stagefiles]
    s = argmin(abs.(φs .- 0.3)); F = load(stagefiles[s])
    jldsave(joinpath(TMP, "log_mdd_ref_full.jld2"); full_particles = cloud.particles,
            full_smc_log_mdd = load(file, "log_mdd_estimates")["smc"], full_stages = cloud.stage_index,
            stage_particles = F["cloud"].particles, stage_phi = φs[s], stage_index = F["cloud"].stage_index,
            stage_smc_log_mdd = SMC.smc_log_mdd(F["w"], F["W"]))
    println("full: ", cloud.stage_index, " stages, stage ", F["cloud"].stage_index, " φ ", φs[s])
end
if PART in ("all", "sub")
    ms = as_model("sub", 12; chand = false)
    data_sub = copy(data); data_sub[ms.observables[:obs_nominalrate], periods] .= NaN
    csub = DSGE.smc2(ms, data_sub; verbose = :none, run_csminwel = false)
    jldsave(joinpath(TMP, "log_mdd_ref_sub.jld2"); sub_particles = csub.particles, sub_periods = periods,
            sub_obs = "obs_nominalrate", sub_stages = csub.stage_index,
            sub_smc_log_mdd = load(rawpath(ms, "estimate", "smc_cloud.jld2"), "log_mdd_estimates")["smc"])
    println("sub: ", csub.stage_index, " stages")
end
if PART in ("all", "merge")
    out = joinpath(dirname(@__FILE__), "..", "reference", "log_mdd_clouds.jld2")
    A = load(joinpath(TMP, "log_mdd_ref_full.jld2")); B = load(joinpath(TMP, "log_mdd_ref_sub.jld2"))
    jldsave(out; (Symbol(k) => v for (k, v) in merge(A, B))...,
            settings = "AnSchorfheide, smc.h5, N 2000, adaptive 0.95, n_mh 3, λ 2, seeds 11 (full) / 12 (sub, no Chandrasekhar)")
    println("wrote ", out, ": full SMC log MDD ", A["full_smc_log_mdd"], ", stage φ ", A["stage_phi"],
            ", sub SMC log MDD ", B["sub_smc_log_mdd"])
end
