# The file's log MDD from the incremental weights. Prefer the estimate SMC saved: since SMC fix B1
# the saved w of a μ = 0 bridge with log_prob_old_data leave out log p̃(Ỹ), which SMC adds to
# log_mdd_estimates["smc"] once, so recomputing from w would return the increment, not the level.
# Pooled (n_smc_groups) files have no single weight history and always carry the estimate.
# Files without log_mdd_estimates (older SMC) are recomputed from w as before.
function smc_file_log_mdd(file)
    haskey(file, "log_mdd_estimates") && return file["log_mdd_estimates"]["smc"]
    w, W    = file["w"], file["W"]
    n_parts = sum(W[:, 1])
    w_W     = w[:, 2:end] .* W[:, 1:end-1] ./ n_parts
    return sum(log.(sum(w_W, dims = 1)))
end

"""
```
marginal_data_density(m, data; estimation_method = :smc, calculation_method = :incremental_weights)
```

For calculating the log marginal data density for a given posterior sample.

### Inputs

- `m::Union{AbstractDSGEModel,AbstractVARModel}`
- `data::Matrix{Float64}`

### Keyword Arguments

- `estimation_method::Symbol`: either `:smc` or `:mh`
- `calculation_method::Symbol`:
    - `:incremental_weights` (default): SMC's own estimate, the running sum of the log mean incremental
      weights saved in the file (no computation). It is **biased low** when the SMC mutation does not keep up
      with the tempered posterior (few MH steps, many parameters): on a 93-parameter DSGE it was 48–56 log
      points below the bridge estimate (see `SMC.smc_log_mdd`). Use `:bridge` for model comparison.
    - `:bridge`: bridge sampling on the final cloud (`estimate_log_mdd(m, data, cloud; method = :bridge)`):
      a multivariate t proposal on the real line, `n_bridge_draws` likelihood evaluations (default: the
      number of particles) plus `n_lognorm_draws` for `lognorm`. Recommended; for large models run the
      two-step version (`log_mdd_draws`, `log_mdd_evaluate`, `log_mdd_combine`) as an SGE array.
    - `:harmonic_mean`: Geweke's modified harmonic mean, `SMC.modified_harmonic_mean` on the real line
      (logit / log on the free slots' value bounds, regime slots included) with the particle weights, plus
      the share of the weighting density's draws with a finite likelihood (`n_support_lik` likelihood
      evaluations; `estimate_log_mdd(...; method = :mhm)`). Cheap, but noisy in many dimensions.
      Before this change it called the deprecated `marginal_data_density(params, logpost, free_para_inds)`
      (dropped free regime slots, unweighted, unnormalized prior; see its warning), so values differ.
  `:bridge` and `:harmonic_mean` are relative to SMC's effective prior (the prior truncated to the value
  bounds and to a finite likelihood, the scale of `:incremental_weights`) through `lognorm`: `:compute`
  (default; `effective_prior_lognorm` from `n_lognorm_draws` prior draws), `:bounds` (in-bounds masses only),
  `:none` or a number. With `estimation_method = :mh` the kernel is recomputed at the thinned draws (equal
  weights, no regime slots).
- `parallel::Bool`
- `bridge_vec::Vector{String}`: Estimation cloud files for all the bridges up to a scratch estimation.
    Used for incremental weights calculation of MDD. Scratch is last. Use of this input is ONLY NECESSARY
    if log_prob_old_data was NOT passed into SMC. Otherwise, the file's log MDD estimate already
    includes the old-data MDD, and adding the old cloud through `bridge_vec` counts it twice.
    Each file contributes its saved `log_mdd_estimates["smc"]` (see `smc_file_log_mdd`), or, for
    files written before SMC saved it, the log MDD recomputed from its incremental weights.
- `smc_estimate_file::String`: Specify estimation cloud file to use if estimation_method is SMC
"""
function marginal_data_density(m::Union{AbstractDSGEModel,AbstractVARModel},
                               data; # = Matrix{Float64}(undef, 0, 0);
                               estimation_method::Symbol = :smc,
                               calculation_method::Symbol = :incremental_weights,
                               parallel::Bool = false, bridge_vec::Vector = [],
                               smc_estimate_file::String = rawpath(m, "estimate", "smc_cloud.jld2"),
                               new_prior::Bool = false, new_params = Matrix{Float64}(undef,0,0),
                               lognorm = :compute, n_lognorm_draws::Integer = 1_000,
                               n_support_lik::Integer = 200,
                               n_bridge_draws::Union{Nothing, Integer} = nothing,
                               mdd_rng::AbstractRNG = Xoshiro(0))
    mdd_kw = (lognorm = lognorm, n_lognorm_draws = n_lognorm_draws, n_support_lik = n_support_lik,
              M = n_bridge_draws, rng = mdd_rng)
    if estimation_method == :mh && calculation_method == :incremental_weights
        throw("Can only calculation MDD with incremental weights if the estimation method is :smc")
    end

    if calculation_method == :incremental_weights
        log_mdd = 0

        for bridge in length(bridge_vec):-1:1 ## Assuming that all bridges are SMC and so incremental method works
            read_h5 = bridge_vec[bridge][end-1:end] == "h5"
            file        = read_h5 ? h5read(bridge_vec[bridge], "smcparams") : load(bridge_vec[bridge])
            log_mdd += smc_file_log_mdd(file)    # also covers pooled (n_smc_groups) files
        end

        read_h5 = smc_estimate_file[end-1:end] == "h5"
        file        = read_h5 ? h5read(smc_estimate_file, "smcparams") : load(smc_estimate_file)
        return log_mdd + smc_file_log_mdd(file)
        #= Old: recomputed from w (except pooled files). Since SMC fix B1 the saved w of a μ = 0
        # bridge with log_prob_old_data leave out log p̃(Ỹ), so this returned the increment
        for bridge in length(bridge_vec):-1:1
            read_h5 = bridge_vec[bridge][end-1:end] == "h5"
            file        = read_h5 ? h5read(bridge_vec[bridge], "smcparams") : load(bridge_vec[bridge])
            if haskey(file, "n_smc_groups") # pooled run with particle groups (see below)
                log_mdd += file["log_mdd_estimates"]["smc"]
                continue
            end
            cloud, w, W = file["cloud"], file["w"], file["W"]
            n_parts     = sum(W[:, 1])
            w_W = w[:, 2:end] .* W[:, 1:end-1] ./ n_parts
            log_mdd += sum(log.(sum(w_W, dims = 1))) # sum over particles, take log, sum over param
        end
        read_h5 = smc_estimate_file[end-1:end] == "h5"
        file        = read_h5 ? h5read(smc_estimate_file, "smcparams") : load(smc_estimate_file)
        if haskey(file, "n_smc_groups")
            return log_mdd + file["log_mdd_estimates"]["smc"]
        end
        cloud, w, W = file["cloud"], file["w"], file["W"]
        n_parts     = sum(W[:, 1])
        w_W = w[:, 2:end] .* W[:, 1:end-1] ./ n_parts
        log_mdd += sum(log.(sum(w_W, dims = 1))) # sum over particles, take log, sum over params
        return log_mdd
        =#

    elseif calculation_method in (:harmonic_mean, :bridge)
        if estimation_method == :smc && !new_prior
            cloud = load(smc_estimate_file, "cloud")
            return _cloud_log_mdd(m, data, cloud, calculation_method; mdd_kw...)

        elseif estimation_method == :mh || new_prior
            if isempty(data)
                throw("For calculating the MDD with a :mh sample, one must provide the data as the
                      second positional argument to this function")
            end
            if new_prior
                params = new_params
            else
                all_params = h5read(rawpath(m, "estimate", "mhsave.h5"), "mhparams")
                all_params = map(Float64, all_params)
                params = Matrix(thin_mh_draws(m, all_params; jstep = 5)')
            end
            return _draws_log_mdd(m, data, Matrix{Float64}(params'), calculation_method;
                                  parallel = parallel, mdd_kw...)
            #= Old: the deprecated harmonic mean on the free non-regime slots, with logpost from posterior!
            free_para_inds = findall(x -> x.fixed == false, get_parameters(m))
            n_draws = size(params, 2)
            if parallel
                logpost = @distributed (vcat) for i in 1:n_draws
                    posterior!(m, params[:, i], data)
                end
            else
                logpost = Vector{Float64}(undef, n_draws)
                for i in 1:n_draws
                    logpost[i] = posterior!(m, params[:, i], data)
                end
            end
            return marginal_data_density(params, logpost, free_para_inds)
            =#

        else
            throw("Invalid estimation method. Must use either :smc or :mh")
        end
        #= Old (:harmonic_mean, :smc): the deprecated harmonic mean, which drops the free regime slots
        free_para_inds = findall(x -> x.fixed == false, get_parameters(m))
        cloud = load(smc_estimate_file, "cloud")
        return marginal_data_density(get_vals(cloud), get_logpost(cloud), free_para_inds)
        =#
    else
        throw("Invalid MDD calculation method. Must use either :incremental_weights, :harmonic_mean or :bridge")
    end

end

# :harmonic_mean / :bridge on an SMC cloud: SMC.modified_harmonic_mean on the real line (with the
# finite-likelihood support correction when data are given) or the bridge, both with lognorm
function _cloud_log_mdd(m::AbstractDSGEModel, data, cloud, calculation_method::Symbol;
                        lognorm = :compute, n_lognorm_draws::Integer = 1_000,
                        n_support_lik::Integer = 200, M = nothing, rng::AbstractRNG = Xoshiro(0),
                        regime_switching::Bool = _default_regime_switching(m))
    cloud isa DSGE.Cloud && (cloud = old_to_new_cloud(cloud))
    nodata = data === nothing || isempty(data)
    if nodata && lognorm === :compute
        @warn "marginal_data_density: no data, so lognorm = :bounds (P(finite likelihood) = 1 assumed)"
        lognorm = :bounds
    end
    if calculation_method == :bridge
        nodata && throw(ArgumentError("calculation_method = :bridge needs the data"))
        return estimate_log_mdd(m, data, cloud; method = :bridge, lognorm = lognorm,
                                n_lognorm_draws = n_lognorm_draws, M = M, rng = rng,
                                regime_switching = regime_switching).log_mdd
    end
    return estimate_log_mdd(m, nodata ? zeros(0, 0) : data, cloud; method = :mhm, lognorm = lognorm,
                            n_lognorm_draws = n_lognorm_draws, rng = rng, regime_switching = regime_switching,
                            n_support_lik = nodata ? 0 : n_support_lik).log_mdd
end

# :harmonic_mean / :bridge on MH draws (full parameter vectors in the rows of θ, without regime
# slots; equal weights): the kernel is recomputed as SMC computes it, then as _cloud_log_mdd
function _draws_log_mdd(m::AbstractDSGEModel, data, θ::Matrix{Float64}, calculation_method::Symbol;
                        parallel::Bool = false, kwargs...)
    # MH saves the regime slots when it runs with regime switching (n_parameters_regime_switching)
    rs = _default_regime_switching(m) && size(θ, 2) != length(m.parameters)
    ev = log_mdd_evaluate(m, data, θ; mapfun = parallel ? pmap : map, regime_switching = rs)
    P = hcat(θ, ev.loglh, ev.logprior, zeros(size(θ, 1), 2), ones(size(θ, 1)))
    return _cloud_log_mdd(m, data, P, calculation_method; regime_switching = rs, kwargs...)
end
_cloud_log_mdd(m::AbstractVARModel, args...; kwargs...) =
    throw(ArgumentError("calculation_method = :harmonic_mean / :bridge is implemented for DSGE models only " *
                        "(use SMC.modified_harmonic_mean / SMC.bridge_sampling on the VAR cloud)"))
_draws_log_mdd(m::AbstractVARModel, args...; kwargs...) = _cloud_log_mdd(m)

function tt2string(time_temper::Symbol)
    if time_temper == :new
        return "new"
    elseif time_temper == :old
        return "old"
    elseif time_temper == :whole
        return "whole"
    end
end

# Deprecated: the harmonic-mean port of margdensim.m (reviewed 13 Nov 2026). Kept, unchanged,
# for existing callers; each call emits this deprecation warning (shown with --depwarn=yes).
const LEGACY_MDD_DEPRECATION =
    "is deprecated (the harmonic-mean port of margdensim.m) and will be removed. Known defects: " *
    "(1) its callers pass free_para_inds = the non-fixed parameters, which drops the free regime-switching " *
    "slots from θ, Σ and d; (2) eigenvalues of Σ below an absolute 1e-6 are dropped from log|Σ| and Σ⁻¹ while " *
    "d = n_free_para is kept in χ²_d and (2π)^(-d/2), so the dimension is inconsistent; (3) the draws are " *
    "averaged with equal weights (marginal_data_density_weighted uses the weights only for the mean and " *
    "covariance); (4) the terms are exponentiated after centering on mean(logpost) instead of being summed " *
    "in log space, so they can overflow or underflow. Use SMC.bridge_sampling (preferred) or " *
    "SMC.modified_harmonic_mean (Geweke's estimator on the weighted cloud, with real_line = true for " *
    "bounded parameters); for a DSGE model, estimate_log_mdd or marginal_data_density(m, data; " *
    "calculation_method = :bridge)."

function marginal_data_density(params::Matrix{Float64}, logpost::Vector{Float64},
                               free_para_inds::Vector{Int64})
    Base.depwarn("marginal_data_density(params, logpost, free_para_inds) " * LEGACY_MDD_DEPRECATION,
                 :marginal_data_density)
    # From margdensim.m
    n_draws = size(params, 2)
    n_free_para = length(free_para_inds)

    θ_all = params
    θ_bar = mean(θ_all, dims = 2)

    p = 0.1:0.1:0.8
    pcrit = map(x -> chisqinvcdf(n_free_para, x), p)
    densfac = mean(logpost)

    θ_free = θ_all[free_para_inds, :]
    θ_bar_free = vec(mean(θ_free, dims = 2))

    # # Computing the covariance matrix with the built-in function
    # Σ_bar = cov(θ_free, 2)
    # Computing covariance matrix the manual way
    Σ_bar = zeros(n_free_para, n_free_para)
    for i in 1:n_draws
        Σ_bar += θ_free[:, i] * θ_free[:, i]'
    end
    Σ_bar = Σ_bar/n_draws - θ_bar_free * θ_bar_free'

    # Outright invert it
    # Σ_bar_inv = inv(Σ_bar)
    # Or
    F = svd(Σ_bar)
    U, S, V = F.U, F.S, F.V
    bigev = findall(x -> x > 1e-6, S)
    parasigdim = length(bigev)
    parasiglndet = 0
    S = diagm(0 => S)
    for i in 1:n_free_para
        if i > parasigdim
            S[i, i] = 0
        else
            parasiglndet = parasiglndet + log(S[i, i])
            S[i, i] = 1/S[i, i]
        end
    end
    Σ_bar_inv = U * S * U'

    all_invlike = Matrix{Float64}(undef, length(p), 0)

    ####################################
    # TEMPORARY
    ####################################
    all_exp_terms = Matrix{Float64}(undef, length(p), n_draws)
    all_indpara = similar(all_exp_terms)
    all_lnfpara = similar(all_exp_terms)
    ####################################

    for i in 1:n_draws
        θ = θ_free[:, i]
        post = logpost[i]
        res = θ - θ_bar_free

        # If outright inverting Σ_bar
        # lnfpara = -log.(p) - .5 * n_free_para * log(2*pi) - .5 * log(det(Σ_bar)) - .5 * res' * Σ_bar_inv * res
        # If not outright inverting Σ_bar
        lnfpara = -log.(p) .- .5 * n_free_para * log(2*pi) .- .5 * parasiglndet .- .5 * res' * Σ_bar_inv * res
        indpara = (res' * Σ_bar_inv * res) .< pcrit
        invlike = exp.(lnfpara .- post .+ densfac) .* indpara

        ####################################
        # TEMPORARY
        ####################################
        all_exp_terms[:, i] = lnfpara .- post .+ densfac

        all_lnfpara[:, i] = lnfpara
        all_indpara[:, i] = indpara
        ####################################

        !any(isinf, invlike) && (all_invlike = hcat(all_invlike, invlike))
    end

    mean_invlike = mean(all_invlike, dims = 2)
    mean_invlike = Base.filter(x -> isfinite(x), mean_invlike)

    return mean(densfac .- log.(mean_invlike))
end

function marginal_data_density_weighted(params::Matrix{Float64},
                                        logpost::Vector{Float64},
                                        free_para_inds::Vector{Int64}, cloud)
    Base.depwarn("marginal_data_density_weighted " * LEGACY_MDD_DEPRECATION, :marginal_data_density_weighted)
    # From margdensim.m
    n_draws = size(params, 2)
    n_free_para = length(free_para_inds)

    θ_all = params
    θ_bar = weighted_mean(cloud)

    p = 0.1:0.1:0.8
    pcrit = map(x -> chisqinvcdf(n_free_para, x), p)
    densfac = mean(logpost)

    θ_free = θ_all[free_para_inds, :]
    θ_bar_free = θ_bar[free_para_inds] #vec(mean(θ_free, 2))

    # # Computing the covariance matrix with the built-in function
    # Σ_bar = cov(θ_free, 2)
    # Computing covariance matrix the manual way
    #Σ_bar = zeros(n_free_para, n_free_para)
    #for i in 1:n_draws
    #    Σ_bar += θ_free[:, i] * θ_free[:, i]'
    #end
    #Σ_bar = Σ_bar/n_draws - θ_bar_free * θ_bar_free'
    # Computing weighted covariance matrix
    Σ_bar = weighted_cov(cloud)
    Σ_bar = Σ_bar[free_para_inds, free_para_inds]

    # Outright invert it
    # Σ_bar_inv = inv(Σ_bar)
    # Or
    F = svd(Σ_bar)
    U, S, V = F.U, F.S, F.V
    bigev = findall(x -> x > 1e-6, S)
    parasigdim = length(bigev)
    parasiglndet = 0
    S = diagm(0 => S)
    for i in 1:n_free_para
        if i > parasigdim
            S[i, i] = 0
        else
            parasiglndet = parasiglndet + log(S[i, i])
            S[i, i] = 1/S[i, i]
        end
    end
    Σ_bar_inv = U * S * U'

    all_invlike = Matrix{Float64}(undef, length(p), 0)

    ####################################
    # TEMPORARY
    ####################################
    all_exp_terms = Matrix{Float64}(undef, length(p), n_draws)
    all_indpara = similar(all_exp_terms)
    all_lnfpara = similar(all_exp_terms)
    ####################################

    for i in 1:n_draws
        θ = θ_free[:, i]
        post = logpost[i]
        res = θ - θ_bar_free

        # If outright inverting Σ_bar
        # lnfpara = -log.(p) - .5 * n_free_para * log(2*pi) - .5 * log(det(Σ_bar)) - .5 * res' * Σ_bar_inv * res
        # If not outright inverting Σ_bar
        lnfpara = -log.(p) .- .5 * n_free_para * log(2*pi) .- .5 * parasiglndet .- .5 * res' * Σ_bar_inv * res
        indpara = (res' * Σ_bar_inv * res) .< pcrit
        invlike = exp.(lnfpara .- post .+ densfac) .* indpara

        ####################################
        # TEMPORARY
        ####################################
        all_exp_terms[:, i] = lnfpara .- post .+ densfac

        all_lnfpara[:, i] = lnfpara
        all_indpara[:, i] = indpara
        ####################################

        !any(isinf, invlike) && (all_invlike = hcat(all_invlike, invlike))
    end

    mean_invlike = mean(all_invlike, dims = 2)
    mean_invlike = Base.filter(x -> isfinite(x), mean_invlike)

    return mean(densfac .- log.(mean_invlike))
end


function marginal_data_density_frontier(m::AbstractDSGEModel,
                                        data::Matrix{Float64} = Matrix{Float64}(undef, 0, 0);
                                        estimation_method::Symbol = :smc,
                                        calculation_method = :incremental_weights,
                                        parallel::Bool = false)

    if estimation_method == :mh && calculation_method == :incremental_weights
        throw("Can only calculation the MDD with incremental weights if estimation method is :smc")
    end

    if calculation_method == :incremental_weights
        #file = load(rawpath(m, "estimate", "smc_cloud.jld2", ["adpt="*string(get_setting(m, :tempering_target))]))
        file = load(rawpath(m, "estimate", "smc_cloud.jld2"))
        return smc_file_log_mdd(file)    # see smc_file_log_mdd (SMC fix B1); also divides by N
        #= Old: recomputed from w, without ./ n_parts
        cloud, w, W = file["cloud"], file["w"], file["W"]
        w_W = w[:, 2:end] .* W[:, 1:end-1]
        return sum(log.(sum(w_W, dims = 1))) # sum across particles, take log, sum across params
        =#

    elseif calculation_method in (:harmonic_mean, :bridge)
        # As marginal_data_density(m, data; calculation_method); the deprecated
        # marginal_data_density(params, logpost, free_para_inds) is no longer called
        if estimation_method == :smc
            cloud = load(rawpath(m, "estimate", "smc_cloud.jld2"), "cloud")
            return _cloud_log_mdd(m, data, cloud, calculation_method)

        elseif estimation_method == :mh
            if isempty(data)
                throw("For calculating the MDD with a :mh sample, one must provide the data as the
                      second positional argument to this function")
            end
            all_params = h5read(rawpath(m, "estimate", "mhsave.h5"), "mhparams")
            all_params = map(Float64, all_params)
            params = thin_mh_draws(m, all_params; jstep = 5)'
            return _draws_log_mdd(m, data, Matrix{Float64}(params'), calculation_method; parallel = parallel)

        else
            throw("Invalid estimation method. Must use either :smc or :mh")
        end
    else
        throw("Invalid MDD calculation method. Must use either " *
              ":incremental_weights, :harmonic_mean or :bridge")
    end
end
