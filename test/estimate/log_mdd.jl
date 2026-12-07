# Tests for src/estimate/log_mdd.jl (estimate_log_mdd and friends) and the :bridge / :harmonic_mean
# paths of marginal_data_density(m, data), on An–Schorfheide (about 3 minutes).
# The estimators themselves are tested against analytic MDDs in SMC.jl (test/mdd_estimators.jl:
# conjugate Gaussian, gamma and beta cases, d = 10–15, and an opt-in d = 93 case); here we test
# the DSGE kernel, the slot layout (regime switching included), the two-step API, the prior
# normalization, the tempered-stage kernel and the subset correction.
#
# The MDD checks use stored, well-converged SMC clouds (test/reference/log_mdd_clouds.jld2, made by
# log_mdd_make_reference.jl: N = 2,000, adaptive tempering 0.95, 3 MH steps, about 200 stages).
# A run short enough for the suite (40 stages, 2 MH steps) is not a good posterior sample: its SMC
# log MDD is 5 log points low and its bridge falls below the IS lower bound. Short live runs check
# that the kernel reproduces SMC's stored loglh/logprior bitwise (with and without regime switching).
module TestLogMDD

using DSGE, ModelConstructors, SMC, HDF5, JLD2, FileIO, Random, Test, Statistics, Dates, Printf, Distributions

const path = joinpath(dirname(@__FILE__), "smc")
const data = h5read(joinpath(path, "reference/smc.h5"), "data")
const REF = load(joinpath(dirname(@__FILE__), "..", "reference", "log_mdd_clouds.jld2"))
const workdir = mktempdir()

function as_model(name; n_particles = 200, seed = 11, n_mh = 1, n_Φ = 10)
    m = AnSchorfheide()
    m <= Setting(:saveroot, joinpath(workdir, name))
    m <= Setting(:n_particles, n_particles)
    m <= Setting(:n_Φ, n_Φ)
    m <= Setting(:λ, 2.0)
    m <= Setting(:n_smc_blocks, 1)
    m <= Setting(:use_parallel_workers, false)
    m <= Setting(:step_size_smc, 0.5)
    m <= Setting(:n_mh_steps_smc, n_mh)
    m <= Setting(:resampler_smc, :systematic)
    m <= Setting(:target_accept, 0.25)
    m <= Setting(:mixture_proportion, 0.9)
    m <= Setting(:use_fixed_schedule, true)
    m <= Setting(:adaptive_tempering_target_smc, 0.95)
    m <= Setting(:resampling_threshold, 0.5)
    m <= Setting(:smc_iteration, 0)
    m <= Setting(:use_chand_recursion, true)
    m <= Setting(:smc_seed, seed)
    return m
end

# z-type agreement: |a - b| below k combined SEs plus a slack
agree(a, b, se; k = 4, slack = 0.05) = abs(a - b) <= k * se + slack

m = as_model("full")
# the stored posterior cloud (SMC particle layout) and an SMC.Cloud file for marginal_data_density
const cloud = REF["full_particles"]
θ = cloud[:, 1:end-5]; N = size(θ, 1)
smc_est = REF["full_smc_log_mdd"]
const file = joinpath(workdir, "smc_cloud.jld2")
jldsave(file; cloud = SMC.Cloud(cloud, [1.0], [Float64(N)], REF["full_stages"], REF["full_stages"], 0, 0.5, 0.25, 0.0))

const LN = effective_prior_lognorm(m, data; n_draws = 1_000, seed = 3)

@testset "log_mdd: kernel reproduces SMC's loglh and logprior" begin
    # live short run: bitwise
    ml = as_model("live")
    cl = DSGE.smc2(ml, data; verbose = :none, run_csminwel = false)
    for i in (1, 17, 100, 200)
        ll, lp = log_mdd_kernel(ml, data, cl.particles[i, 1:end-5])
        @test ll === cl.particles[i, end-4]
        @test lp === cl.particles[i, end-3]
    end
    # the stored cloud (made on another machine, possibly): to rounding
    for i in (1, 17, N ÷ 2, N)
        ll, lp = log_mdd_kernel(m, data, θ[i, :])
        @test isapprox(ll, cloud[i, end-4]; rtol = 1e-10)
        @test isapprox(lp, cloud[i, end-3]; rtol = 1e-10)
    end
    # outside the bounds: -Inf, no error
    v = copy(θ[1, :]); k = findfirst(p -> !p.fixed && isfinite(p.valuebounds[2]), m.parameters)
    v[k] = m.parameters[k].valuebounds[2] + 1.0
    @test log_mdd_kernel(m, data, v) == (-Inf, -Inf)
end

@testset "log_mdd: effective prior normalization" begin
    @test isfinite(LN.lognorm) && LN.lognorm >= 0            # -Σ log P(in bounds) - log P(valid) ≥ 0
    @test LN.sum_log_mass <= 0
    @test 0 < LN.p_valid <= 1 && LN.n_draws == 1_000
    @test LN.lognorm ≈ -LN.sum_log_mass - log(LN.p_valid)
    @test LN.lognorm < 2                                      # An–Schorfheide: wide bounds, few invalid draws
    @test LN.lognorm_se >= 0
    # the same constant from (n_valid, n_draws), as when P(valid) is summed over SGE tasks
    @test effective_prior_lognorm(m; p_valid = (LN.n_valid, LN.n_draws)).lognorm == LN.lognorm
    @test effective_prior_lognorm(m; p_valid = 1.0).lognorm == -LN.sum_log_mass
    @test_throws ArgumentError effective_prior_lognorm(m)
    # seeded and the global RNG restored
    Random.seed!(5); a = rand()
    Random.seed!(5); effective_prior_lognorm(m, data; n_draws = 20, seed = 3); b = rand()
    @test a == b
    @test effective_prior_lognorm(m, data; n_draws = 50, seed = 3).n_valid ==
          effective_prior_lognorm(m, data; n_draws = 50, seed = 3).n_valid
end

const BR = estimate_log_mdd(m, data, cloud; lognorm = LN.lognorm, M = 1_000, rng = Xoshiro(1))
const IB = log_mdd_is_bound(m, data, cloud; lognorm = LN.lognorm, M = 1_000, τ = 0.9)
const MH = log_mdd_mhm(m, cloud; lognorm = LN.lognorm, data = data, n_support_lik = 200)
@printf "log_mdd test: bridge %.4f (FS SE %.4f, batch SE %.4f), IS %.4f, IS bound %.4f (SE %.4f), MHM p=.5 %.4f (SE %.4f), lognorm %.4f, SMC %.4f\n" BR.log_mdd BR.nse BR.nse_batch BR.is_log_mdd IB.log_bound IB.nse_boot MH.by_p[5] MH.se_by_p[5] LN.lognorm smc_est

@testset "log_mdd: bridge, IS bound and MHM agree" begin
    @test BR.converged && BR.method == :bridge && BR.lognorm == LN.lognorm && BR.φ == 1.0
    @test 0 < BR.nse < 0.1
    @test BR.n_prop == 1_000 && BR.n_prop_finite > 950
    # IS from the same proposal draws
    @test agree(BR.is_log_mdd, BR.log_mdd, BR.is_nse + BR.nse)
    # IS lower bound below the bridge (in expectation), and its point estimate close to it
    @test IB.log_bound <= BR.log_mdd + 3 * IB.nse_boot + 0.05
    @test agree(IB.log_point, BR.log_mdd, IB.nse_boot + BR.nse; slack = 0.1)
    # real-line MHM, per p, with the finite-likelihood share (≈ 0 here)
    for k in (1, 5, 9)
        @test agree(MH.by_p[k], BR.log_mdd, MH.se_by_p[k] + BR.nse; slack = 0.1)
    end
    @test all(MH.log_V .<= 0) && all(MH.n_V .> 0)
    # model-space MHM with the bounds correction is not above the raw one
    mraw = log_mdd_mhm(m, cloud; lognorm = LN.lognorm, real_line = false)
    mcor = log_mdd_mhm(m, cloud; lognorm = LN.lognorm, real_line = false, support_correction = true)
    @test all(mcor.by_p .<= mraw.by_p) && all(mcor.log_F .<= 0)
    # SMC's own estimate is on the same scale (effective prior): close for this small, well-mixed run
    @test abs(smc_est - BR.log_mdd) < 0.5
    # lognorm options
    r0 = estimate_log_mdd(m, data, cloud; lognorm = :none, M = 1_000, rng = Xoshiro(1))
    @test r0.lognorm == 0.0 && isapprox(r0.log_mdd, BR.log_mdd - LN.lognorm; atol = 1e-10)
    rb = estimate_log_mdd(m, data, cloud; lognorm = :bounds, M = 1_000, rng = Xoshiro(1))
    @test isapprox(rb.log_mdd, BR.log_mdd - LN.lognorm - LN.sum_log_mass; atol = 1e-10)
    rc = estimate_log_mdd(m, data, cloud; lognorm = :compute, n_lognorm_draws = 1_000, lognorm_seed = 3,
                          M = 1_000, rng = Xoshiro(1))
    @test rc.log_mdd == BR.log_mdd && rc.lognorm_detail.n_valid == LN.n_valid
    # method switch
    @test estimate_log_mdd(m, data, cloud; method = :is_bound, lognorm = LN.lognorm).log_bound == IB.log_bound
    @test estimate_log_mdd(m, data, cloud; method = :mhm, lognorm = LN.lognorm, n_support_lik = 200).log_mdd == MH.log_mdd
end

@testset "log_mdd: two-step (SGE chunks) == one-shot, bitwise" begin
    md = log_mdd_draws(m, cloud; M = 1_000, rng = Xoshiro(1))
    @test md isa LogMDDDraws && length(md) == 1_000
    K = 3
    rows = [log_mdd_chunk_rows(length(md), k, K) for k in 1:K]
    @test reduce(vcat, collect.(rows)) == collect(1:1_000)
    loglh = fill(-Inf, length(md)); logprior = fill(-Inf, length(md))
    for r in rows
        md_k = log_mdd_draws(m, cloud; M = 1_000, rng = Xoshiro(1))     # as an SGE task rebuilds it
        ev = log_mdd_evaluate(m, data, md_k; rows = r)
        loglh[r] = ev.loglh; logprior[r] = ev.logprior
    end
    r2 = log_mdd_combine(md, loglh, logprior; lognorm = LN.lognorm)
    @test r2.log_mdd === BR.log_mdd
    @test r2.nse === BR.nse && r2.nse_batch === BR.nse_batch && r2.is_log_mdd === BR.is_log_mdd
    # stored proposal draws reproduce the same draws
    md2 = log_mdd_draws(m, cloud; y_prop = md.bridge.y_prop, split = (md.bridge.fit, md.bridge.est))
    @test md2.bridge.θ_prop == md.bridge.θ_prop
    @test log_mdd_combine(md2, loglh, logprior; lognorm = LN.lognorm).log_mdd === BR.log_mdd
    # the matrix method of log_mdd_evaluate on the proposal parameters
    P = SMC.proposal_parameters(md.bridge)
    ev = log_mdd_evaluate(m, data, P; rows = 1:5)
    @test ev.loglh == loglh[1:5] && ev.logprior == logprior[1:5]
    # the explicit-columns method equals the cloud method
    md3 = log_mdd_draws(m, θ, cloud[:, end-4], cloud[:, end-3], cloud[:, end];
                        M = 1_000, rng = Xoshiro(1))
    @test md3.bridge.θ_prop == md.bridge.θ_prop
end

@testset "log_mdd: tempered stage (φ < 1) vs SMC's running sum" begin
    φ = REF["stage_phi"]; scl = REF["stage_particles"]
    running = REF["stage_smc_log_mdd"]                       # SMC.smc_log_mdd(w, W) of the stage file
    @test 0.05 < φ < 0.9
    rs = estimate_log_mdd(m, data, scl; φ = φ, lognorm = LN.lognorm, M = 1_000, rng = Xoshiro(2))
    ms = log_mdd_mhm(m, scl; φ = φ, lognorm = LN.lognorm)
    r1 = estimate_log_mdd(m, data, scl; φ = 1.0, lognorm = LN.lognorm, M = 1_000, rng = Xoshiro(2))
    @printf "log_mdd test: stage φ = %.3f: SMC running sum %.4f, bridge %.4f (SE %.4f), MHM p=.5 %.4f; bridge at φ = 1 on this cloud %.4f\n" φ running rs.log_mdd rs.nse ms.by_p[5] r1.log_mdd
    @test rs.φ == φ && rs.converged
    @test abs(rs.log_mdd - running) < 0.5
    @test agree(ms.by_p[5], rs.log_mdd, ms.se_by_p[5] + rs.nse; slack = 0.1)
    # log Z(φ) is far from log p(Y): the kernel uses φ
    @test rs.log_mdd - BR.log_mdd > 10
    # φ = 0 needs a φ = 0 cloud (prior draws): with the φ ≈ 0.3 cloud the posterior side is not drawn
    # from the φ = 0 kernel and the bridge is far from log Z(0) = 0 (about -22, with an SE of 0.04);
    # the bridge and the IS estimate from the same draws then disagree by several log points
    r0 = estimate_log_mdd(m, data, scl; φ = 0.0, lognorm = LN.lognorm, M = 1_000, rng = Xoshiro(2))
    @test abs(r0.log_mdd - r0.is_log_mdd) > 1      # the mismatch diagnostic fires
end

# ------------------------------------------------------------------ subset correction
@testset "log_mdd: subset correction" begin
    # identity: dropping nothing gives Δ = 0 bitwise and a zero correction
    sc0 = log_mdd_subset_correction(m, data, cloud, Int[]; n_particles = 50)
    # (the stored loglh may come from another machine: equal to rounding; recomputed: bitwise)
    w0 = cloud[sc0.rows, end] ./ sum(cloud[sc0.rows, end])
    @test maximum(abs, sc0.Δ) < 1e-8 && abs(sc0.correction) < 1e-8 && isapprox(sc0.ess, 1 / sum(abs2, w0); rtol = 1e-6)
    sc0r = log_mdd_subset_correction(m, data, cloud, Symbol[]; n_particles = 20, recompute_full = true)
    @test all(sc0r.Δ .== 0) && sc0r.correction == 0
    # drop the policy rate in the last 4 quarters; check against a separate SMC + bridge on that data
    per = REF["sub_periods"]; @test per == collect(size(data, 2)-3:size(data, 2))
    sc = log_mdd_subset_correction(m, data, cloud, :obs_nominalrate; periods = per)
    @test sc.n == count(cloud[:, end] .> 0) && sc.ess > 0.5 * sc.n
    data_sub = copy(data); data_sub[m.observables[:obs_nominalrate], per] .= NaN
    # the stored SMC run on data_sub (as the full one, without Chandrasekhar recursions)
    csub = REF["sub_particles"]
    rsub = estimate_log_mdd(m, data_sub, csub; lognorm = LN.lognorm, M = 1_000, rng = Xoshiro(4),
                            use_chand_recursion = false)   # the sub run used the standard Kalman filter (NaNs)
    @printf "log_mdd test: subset correction %.4f (SE %.4f, ESS %.0f of %d); bridge full + correction %.4f vs bridge on subset data %.4f (SE %.4f)\n" sc.correction sc.nse_boot sc.ess sc.n (BR.log_mdd + sc.correction) rsub.log_mdd rsub.nse
    @test agree(BR.log_mdd + sc.correction, rsub.log_mdd, sqrt(BR.nse^2 + rsub.nse^2 + sc.nse_boot^2); slack = 0.1)
    # the Δ method
    s2 = log_mdd_subset_correction(sc.Δ, cloud[sc.rows, end])
    @test s2.correction == sc.correction && s2.ess == sc.ess
    @test log_mdd_subset_correction([0.0, 0.0], [1.0, 3.0]).correction == 0
    @test log_mdd_subset_correction([1.0, 1.0], [1.0, 1.0]).correction ≈ -1
    @test_throws ArgumentError log_mdd_subset_correction([0.0, Inf], [1.0, 1.0])
    @test_throws DimensionMismatch log_mdd_subset_correction([0.0], [1.0, 1.0])
end

# ------------------------------------------------------------------ marginal_data_density(m, data)
@testset "log_mdd: marginal_data_density :bridge and :harmonic_mean" begin
    mb = marginal_data_density(m, data; calculation_method = :bridge, smc_estimate_file = file,
                               n_bridge_draws = 1_000, mdd_rng = Xoshiro(1), lognorm = LN.lognorm)
    @test mb == BR.log_mdd
    mh = marginal_data_density(m, data; calculation_method = :harmonic_mean, smc_estimate_file = file,
                               lognorm = LN.lognorm)
    @test mh == MH.log_mdd
    # default lognorm = :compute (1,000 prior draws, seed 0): same scale
    mhc = marginal_data_density(m, data; calculation_method = :harmonic_mean, smc_estimate_file = file)
    @test abs(mhc - mh) < 0.1
    # the legacy harmonic mean (deprecated) is no longer what :harmonic_mean returns
    legacy = marginal_data_density(Matrix(θ'), cloud[:, end-4] .+ cloud[:, end-3],
                                   findall(p -> !p.fixed, m.parameters))
    @printf "log_mdd test: marginal_data_density :harmonic_mean %.4f (legacy %.4f), :bridge %.4f\n" mh legacy mb
    # the :mh / new_prior path: the kernel recomputed at the draws, equal weights
    w = cloud[:, end]; keep = rand(Xoshiro(3), Categorical(w ./ sum(w)), N)   # equal-weight draws
    mn = marginal_data_density(m, data; calculation_method = :harmonic_mean, new_prior = true,
                               new_params = Matrix(θ[keep, :]'), lognorm = LN.lognorm)
    @test agree(mn, BR.log_mdd, maximum(MH.se_by_p) + BR.nse; slack = 0.2)
    @test_throws String marginal_data_density(m, data; calculation_method = :foo, smc_estimate_file = file)
end

# ------------------------------------------------------------------ regime-switching layout
@testset "log_mdd: regime-switching slots" begin
    mr = AnSchorfheide()                    # as estimate/smc/regime_switching_smc.jl, with its simulated data
    datar = h5read(joinpath(dirname(@__FILE__), "..", "reference", "sim_data_regswitch_anschorfheide.h5"), "data")
    mr <= Setting(:data_vintage, "210101"); mr <= Setting(:cond_vintage, "210101")
    mr <= Setting(:saveroot, joinpath(workdir, "rs"))
    mr <= Setting(:regime_switching, true)
    mr <= Setting(:n_regimes, 3)
    mr <= Setting(:regime_dates, Dict(1 => date_presample_start(mr), 2 => DSGE.iterate_quarters(Date(1960, 3, 31), 50),
                                      3 => DSGE.iterate_quarters(Date(1960, 3, 31), 100)))
    setup_regime_switching_inds!(mr)
    mr <= Setting(:model2para_regimes, Dict{Int, Int}(1 => 1, 2 => 1, 3 => 2))
    for p in mr.parameters, k in 1:2
        ModelConstructors.set_regime_val!(p, k, p.value)
    end
    DSGE.setup_param_regimes!(mr, repeat([1 1 2], length(mr.parameters)))
    # a regime-2 value bound narrower than regime 1's for one free parameter
    k = findfirst(p -> !p.fixed && all(isfinite, p.valuebounds), mr.parameters)
    p = mr.parameters[k]; lo, hi = p.valuebounds
    ModelConstructors.set_regime_valuebounds!(p, 1, (lo, hi))
    ModelConstructors.set_regime_valuebounds!(p, 2, (lo, (lo + hi) / 2))
    free = ModelConstructors.get_free_para_inds(mr.parameters; regime_switching = true)
    nslots = length(mr.parameters) + count(q -> haskey(q.regimes, :value), mr.parameters)
    @test length(free) > count(q -> !q.fixed, mr.parameters)
    # SMC on the regime-switching layout (short, coarse adaptive schedule: only the layout and the kernel matter)
    mr <= Setting(:n_particles, 300); mr <= Setting(:n_Φ, 30); mr <= Setting(:λ, 2.0)
    mr <= Setting(:n_smc_blocks, 1); mr <= Setting(:use_parallel_workers, false)
    mr <= Setting(:step_size_smc, 0.5); mr <= Setting(:n_mh_steps_smc, 1)
    mr <= Setting(:resampler_smc, :systematic); mr <= Setting(:target_accept, 0.25)
    mr <= Setting(:mixture_proportion, 0.9); mr <= Setting(:use_fixed_schedule, false)
    mr <= Setting(:adaptive_tempering_target_smc, 0.5); mr <= Setting(:resampling_threshold, 0.5)
    mr <= Setting(:smc_iteration, 0); mr <= Setting(:use_chand_recursion, false); mr <= Setting(:smc_seed, 5)
    cr = DSGE.smc2(mr, datar; regime_switching = true, verbose = :none, run_csminwel = false)
    @test size(cr.particles, 2) - 5 == nslots
    for i in (1, 150, 300)
        ll, lp = log_mdd_kernel(mr, datar, cr.particles[i, 1:end-5])
        @test ll === cr.particles[i, end-4] && lp === cr.particles[i, end-3]
    end
    md = log_mdd_draws(mr, cr; M = 300)
    bt = md.bridge.transform
    @test length(bt) == length(free) && md.bridge.free_para_inds == free
    j = findfirst(==(nslots - count(q -> haskey(q.regimes, :value), mr.parameters) + k), free)  # p's regime-2 slot
    @test j !== nothing && bt.ub[j] == (lo + hi) / 2 && bt.lb[j] == lo
    @test all(md.bridge.θ_prop[:, j] .< (lo + hi) / 2)
    ev = log_mdd_evaluate(mr, datar, md)
    r = log_mdd_combine(md, ev.loglh, ev.logprior)
    @test isfinite(r.log_mdd) && r.converged
    # the wrong layout is caught
    @test_throws DimensionMismatch log_mdd_draws(mr, cr; regime_switching = false)
    lnr = effective_prior_lognorm(mr; p_valid = 1.0)
    @test length(lnr.log_mass) == length(free)
end

# ------------------------------------------------------------------ arguments and edge cases
@testset "log_mdd: arguments" begin
    @test_throws ArgumentError estimate_log_mdd(m, data, cloud; method = :foo, lognorm = 0.0)
    @test_throws ArgumentError estimate_log_mdd(m, data, cloud; lognorm = :foo)
    @test_throws ArgumentError estimate_log_mdd(m, data, cloud; φ = 1.5, lognorm = 0.0)
    @test_throws ArgumentError log_mdd_draws(m, cloud; φ = -0.1)
    @test_throws ArgumentError log_mdd_draws(m, DSGE.Cloud(m, 10))
    @test_throws DimensionMismatch log_mdd_draws(m, hcat(zeros(N), cloud))
    md = log_mdd_draws(m, cloud; M = 10)
    @test_throws DimensionMismatch log_mdd_combine(md, zeros(9), zeros(9))
    @test_throws DimensionMismatch log_mdd_combine(md, zeros(10), zeros(9))
    @test_throws ArgumentError log_mdd_combine(md, fill(NaN, 10), zeros(10))   # unevaluated rows (missing chunk)
    @test_throws ArgumentError log_mdd_chunk_rows(10, 0, 3)
    @test_throws ArgumentError log_mdd_chunk_rows(10, 4, 3)
    @test log_mdd_chunk_rows(10, 3, 3) == 7:10 && isempty(log_mdd_chunk_rows(2, 1, 3))
    @test_throws ArgumentError log_mdd_mhm(m, cloud; n_support_lik = 10)
    @test_throws ArgumentError log_mdd_subset_correction(m, data, cloud, [99])
    # weights override: equal weights on the cloud
    r1 = log_mdd_draws(m, cloud; M = 10, weights = ones(N))
    @test r1.bridge.weights == ones(N)
end

end # module TestLogMDD
nothing
