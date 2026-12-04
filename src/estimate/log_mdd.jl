# Log marginal data density of a DSGE model from an SMC cloud, with SMC.jl's estimators
# (src/mdd_estimators.jl and modified_harmonic_mean in SMC.jl):
#
#   estimate_log_mdd            one shot: :bridge (default), :is_bound or :mhm
#   log_mdd_draws               bridge step 1 (no likelihoods): proposal draws
#   log_mdd_evaluate            loglh / logprior at parameter rows (e.g. one SGE chunk)
#   log_mdd_combine             bridge step 2 (no likelihoods)
#   effective_prior_lognorm     normalizing constant of SMC's effective prior
#   log_mdd_is_bound            importance-sampling lower bound
#   log_mdd_mhm                 Geweke's modified harmonic mean (no likelihoods), with support corrections
#   log_mdd_subset_correction   log p(Y_subset) - log p(Y) from the posterior given Y
#
# Conventions. The kernel at a parameter vector is φ ⋅ loglh + logprior, where loglh is the
# likelihood that `smc2` uses (`likelihood(m, data; sampler = false, catch_errors = true)` after
# `update!(m, parameters; regime_switching)`) and logprior is the stored, unnormalized log prior
# `prior(m.parameters)`, both computed as SMC computes them, so that they reproduce the cloud's
# stored columns bitwise. φ = 1 is the posterior; φ < 1 is an intermediate SMC stage, whose
# normalizing constant is log Z(φ). Estimates are log ∫ kernel + `lognorm`; with
# `lognorm = effective_prior_lognorm(m, data).lognorm` they are relative to SMC's effective prior
# (the prior truncated to the value bounds and to a finite likelihood), the scale of SMC's own
# incremental-weight estimate. Parameters are mapped to the real line on the free slots' value
# bounds (`SMC.bounds_transform(m.parameters; regime_switching)`, regime-specific bounds where
# set), in the order of `get_free_para_inds(m.parameters; regime_switching)`.

"""
```
LogMDDDraws
```
Step 1 of the two-step bridge (see `log_mdd_draws`): `bridge` (an `SMC.BridgeDraws`), the
tempering exponent `φ` of the kernel and the `regime_switching` flag used for the free slots.
"""
struct LogMDDDraws
    bridge::SMC.BridgeDraws
    φ::Float64
    regime_switching::Bool
end
Base.length(md::LogMDDDraws) = size(md.bridge.y_prop, 1)

_default_regime_switching(m::AbstractDSGEModel) =
    haskey(get_settings(m), :regime_switching) && get_setting(m, :regime_switching)

_default_chand(m::AbstractDSGEModel) =
    haskey(get_settings(m), :use_chand_recursion) && get_setting(m, :use_chand_recursion)

# Full parameter vectors (one per row), loglh, logprior and weights of a cloud (SMC layout:
# [parameters loglh logprior old_loglh accept weight])
function _cloud_columns(P::AbstractMatrix{<:Real})
    n = size(P, 2)
    n > 5 || throw(ArgumentError("a particle matrix has the parameters, then loglh, logprior, old_loglh, accept and weight"))
    return Matrix{Float64}(P[:, 1:n-5]), Vector{Float64}(P[:, n-4]), Vector{Float64}(P[:, n-3]),
           Vector{Float64}(P[:, n])
end
_cloud_columns(cloud::SMC.Cloud) = _cloud_columns(cloud.particles)
_cloud_columns(cloud) =
    throw(ArgumentError("the cloud must be an SMC.Cloud or its particle matrix, not a $(typeof(cloud)) " *
                        "(convert a DSGE.Cloud with old_to_new_cloud)"))

# The free slots and their bounds; checks the cloud's width against the parameter slots
function _free_slots(m::AbstractDSGEModel, npara::Integer, regime_switching::Bool)
    free = ModelConstructors.get_free_para_inds(m.parameters; regime_switching = regime_switching, toggle = true)
    slots = SMC.parameter_slots(m.parameters; regime_switching = regime_switching, toggle = true)
    length(slots) == npara ||
        throw(DimensionMismatch("the cloud has $npara parameter columns but the model has $(length(slots)) " *
                                "slots with regime_switching = $regime_switching"))
    findall(s -> !s.fixed, slots) == free ||
        error("parameter_slots and get_free_para_inds disagree on the free slots")
    return free, SMC.bounds_transform(m.parameters; regime_switching = regime_switching, toggle = true)
end

_kernel(φ::Real, loglh::Real, logprior::Real) =
    isfinite(loglh) ? (φ == 1 ? loglh + logprior : φ * loglh + logprior) : -Inf
_kernel(φ::Real, loglh::AbstractVector, logprior::AbstractVector) = _kernel.(Ref(φ), loglh, logprior)

function _check_φ(φ::Real)
    0 <= φ <= 1 || throw(ArgumentError("φ must be in [0, 1], got $φ"))
end

"""
```
log_mdd_kernel(m, data, v; regime_switching = <m's setting>, add_zlb_duration = (false, 1),
               use_chand_recursion = <m's setting>)
```
`(loglh, logprior)` at the full parameter vector `v` (all slots, regime slots included), computed
as SMC computes them in `smc2`: `update!` the parameters and the model, the likelihood with
`sampler = false, catch_errors = true`, then the stored (unnormalized) log prior. Both are -Inf
when the likelihood is not finite or the parameters cannot be set (out of bounds, solution
failure). Leaves `m.parameters` at `v`, toggled to regime 1. With `use_chand_recursion = true` and
missing values (NaN) in `data` the likelihood is NaN, hence -Inf here: use the standard Kalman filter
(`use_chand_recursion = false`) for such data, as the estimation must.
"""
function log_mdd_kernel(m::AbstractDSGEModel, data::AbstractMatrix, v::AbstractVector;
                        regime_switching::Bool = _default_regime_switching(m),
                        add_zlb_duration::Tuple{Bool, Int} = (false, 1),
                        use_chand_recursion::Bool = _default_chand(m))
    try
        ModelConstructors.toggle_regime!(m.parameters, 1)
        ModelConstructors.update!(m.parameters, Vector{Float64}(v))
        update!(m, m.parameters; regime_switching = regime_switching)
        m <= Setting(:preprocessed_transitions, Dict())
        loglh = likelihood(m, Matrix{Float64}(data); sampler = false, catch_errors = true,
                           add_zlb_duration = add_zlb_duration,
                           use_chand_recursion = use_chand_recursion, verbose = :none)
        ModelConstructors.toggle_regime!(m.parameters, 1)
        (isnan(loglh) || !isfinite(loglh)) && return (-Inf, -Inf)
        ModelConstructors.update!(m.parameters, Vector{Float64}(v))
        ModelConstructors.toggle_regime!(m.parameters, 1)
        return (Float64(loglh), Float64(ModelConstructors.prior(m.parameters)))
    catch err
        if isa(err, ParamBoundsError) || isa(err, SingularException) || isa(err, DomainError) ||
           isa(err, LinearAlgebra.LAPACKException) || isa(err, PosDefException) || isa(err, GensysError)
            ModelConstructors.toggle_regime!(m.parameters, 1)
            return (-Inf, -Inf)
        end
        rethrow(err)
    end
end

"""
```
log_mdd_draws(m, cloud; φ = 1.0, weights = nothing, regime_switching = <m's setting>,
              real_line = true, ν = 7.0, M = <number of particles>, split = :half,
              rng = Xoshiro(0), clusters = :duplicates, y_prop = nothing)
log_mdd_draws(m, θ, loglh, logprior, weights; kwargs...)
```
Step 1 of the two-step bridge-sampling estimate of the log MDD (no likelihood evaluations):
fits a multivariate t proposal to a random half of the cloud on the real line and draws `M`
proposals from it (`SMC.bridge_draws`). Returns a `LogMDDDraws`.

- `cloud`: an `SMC.Cloud` (or its particle matrix) from `smc2`, final (`φ = 1`) or an
  intermediate stage at tempering exponent `φ` (then the kernel is φ ⋅ loglh + logprior and the
  estimate is log Z(φ); comparable with SMC's running sum of log incremental weights up to that
  stage, `SMC.smc_log_mdd(w, W)` of the stage file, once `lognorm` is added). `φ` must be the
  exponent the cloud was drawn at, and the run must temper the likelihood from the prior (a
  time-tempered / bridge run, whose stage kernel also has (1 - φ) ⋅ old_loglh, is not
  supported): with a mismatched cloud the estimate is wrong while its SE stays small (watch
  `is_log_mdd` vs `log_mdd`). The second method
  takes the full parameter vectors θ (one per row), the stored loglh and logprior and the
  weights directly.
- `weights`: the posterior weights; `nothing` uses the cloud's. Pass equal weights for a cloud
  whose last column is not a weight (for example a health-polished cloud).
- `regime_switching`: the regime-switching layout of the cloud's columns (default: the model's
  `:regime_switching` setting, as the estimation).
- `real_line`, `ν`, `M`, `split`, `rng`, `clusters`, `y_prop`: see `SMC.bridge_draws`. `split`
  can be a tuple `(fit_rows, est_rows)` to reproduce an earlier split.

Then evaluate the kernel at `SMC.proposal_parameters(md.bridge)` with `log_mdd_evaluate` (in
one call, or in chunks, e.g. as an SGE array) and call `log_mdd_combine`. For SGE, rebuild the
same draws in each task with the same `rng` seed (step 1 is deterministic and cheap) and
evaluate only that task's rows. The rebuilt draws are bitwise identical only on the same
CPU/BLAS; on a mixed cluster save `md.bridge.y_prop`, `md.bridge.fit` and `md.bridge.est` once
and rebuild with `y_prop = …, split = (fit, est)`:

```julia
# every task (k = 1, …, K), and the combine job:
cloud = load(cloud_file, "cloud")
md = log_mdd_draws(m, cloud; M = 15_000, rng = Xoshiro(2026))
# task k: about M/K likelihood evaluations
rows = log_mdd_chunk_rows(length(md), k, K)
ev = log_mdd_evaluate(m, data, md; rows = rows)
jldsave("chunk_\$k.jld2"; rows = rows, loglh = ev.loglh, logprior = ev.logprior)
# combine job, after all tasks (no likelihood evaluations):
loglh = fill(NaN, length(md)); logprior = fill(NaN, length(md))   # NaN: log_mdd_combine refuses unevaluated rows
for k in 1:K
    c = load("chunk_\$k.jld2"); loglh[c["rows"]] = c["loglh"]; logprior[c["rows"]] = c["logprior"]
end
ln = effective_prior_lognorm(m; p_valid = (n_valid, n_draws))   # see effective_prior_lognorm
res = log_mdd_combine(md, loglh, logprior; lognorm = ln.lognorm)
```
"""
function log_mdd_draws(m::AbstractDSGEModel, θ::AbstractMatrix, loglh::AbstractVector,
                       logprior::AbstractVector, weights::AbstractVector; φ::Real = 1.0,
                       regime_switching::Bool = _default_regime_switching(m), real_line::Bool = true,
                       ν::Real = 7.0, M::Integer = size(θ, 1), split = :half,
                       rng::AbstractRNG = Xoshiro(0), clusters = :duplicates,
                       y_prop::Union{Nothing, AbstractMatrix} = nothing)
    _check_φ(φ)
    free, bt = _free_slots(m, size(θ, 2), regime_switching)
    lk = _kernel(φ, loglh, logprior)
    bd = SMC.bridge_draws(Matrix{Float64}(θ), lk, weights; free_para_inds = free, bounds = bt,
                          real_line = real_line, ν = ν, M = M, split = split, rng = rng,
                          clusters = clusters, y_prop = y_prop)
    return LogMDDDraws(bd, Float64(φ), regime_switching)
end
function log_mdd_draws(m::AbstractDSGEModel, cloud; weights = nothing, kwargs...)
    θ, loglh, logprior, w = _cloud_columns(cloud)
    return log_mdd_draws(m, θ, loglh, logprior, weights === nothing ? w : weights; kwargs...)
end

"""
```
log_mdd_chunk_rows(n, k, K)
```
Rows of chunk `k` of `K` (contiguous, sizes differing by at most one) of `n` draws, for an SGE
array over the proposal draws of `log_mdd_draws`.
"""
function log_mdd_chunk_rows(n::Integer, k::Integer, K::Integer)
    (K >= 1 && 1 <= k <= K) || throw(ArgumentError("need 1 ≤ k ≤ K, got k = $k, K = $K"))
    return (div((k - 1) * n, K) + 1):div(k * n, K)
end

"""
```
log_mdd_evaluate(m, data, md::LogMDDDraws; rows = 1:length(md), mapfun = map, kwargs...)
log_mdd_evaluate(m, data, P::AbstractMatrix; rows = axes(P, 1), in_support = nothing,
                 mapfun = map, regime_switching = <m's setting>, add_zlb_duration = (false, 1),
                 use_chand_recursion = <m's setting>)
```
`(loglh, logprior)`, vectors over `rows`, at the proposal draws of `md` (step 1 of the bridge)
or at the rows of a parameter matrix `P` (full parameter vectors, e.g.
`SMC.proposal_parameters(SMC.is_bound_draws(...))`). See `log_mdd_kernel`. Draws outside the
support (`md.bridge.in_support`, or `in_support` for a matrix) get -Inf without being evaluated.
`mapfun` may be `pmap` (the model and data are then copied to the workers).
"""
function log_mdd_evaluate(m::AbstractDSGEModel, data::AbstractMatrix, P::AbstractMatrix;
                          rows = axes(P, 1), in_support = nothing, mapfun = map,
                          regime_switching::Bool = _default_regime_switching(m),
                          add_zlb_duration::Tuple{Bool, Int} = (false, 1),
                          use_chand_recursion::Bool = _default_chand(m))
    rows = collect(Int, rows)
    ev = [in_support === nothing || in_support[j] for j in rows]
    todo = rows[ev]
    D = Matrix{Float64}(data)
    vals = mapfun(j -> log_mdd_kernel(m, D, P[j, :]; regime_switching = regime_switching,
                                      add_zlb_duration = add_zlb_duration,
                                      use_chand_recursion = use_chand_recursion), todo)
    loglh = fill(-Inf, length(rows)); logprior = fill(-Inf, length(rows))
    loc = findall(ev)
    for (k, i) in enumerate(loc)
        loglh[i], logprior[i] = vals[k]
    end
    return (loglh = loglh, logprior = logprior)
end
function log_mdd_evaluate(m::AbstractDSGEModel, data::AbstractMatrix, md::LogMDDDraws;
                          rows = 1:length(md), kwargs...)
    return log_mdd_evaluate(m, data, SMC.proposal_parameters(md.bridge); rows = rows,
                            in_support = md.bridge.in_support,
                            regime_switching = md.regime_switching, kwargs...)
end

"""
```
log_mdd_combine(md::LogMDDDraws, loglh, logprior; lognorm = 0.0, se_method = :cluster,
                n_batches = 10, batch_rng = Xoshiro(99), tol = 1e-10, maxiter = 10_000)
```
Step 2 of the bridge (no likelihood evaluations): the Meng–Wong optimal bridge estimate of
log ∫ (φ ⋅ loglh + logprior) + `lognorm` from the proposal draws' `loglh` and `logprior`
(vectors over all `length(md)` draws, -Inf where not finite). Returns `SMC.bridge_combine`'s
named tuple (`log_mdd`, `nse` (Frühwirth-Schnatter, cluster-robust), `nse_batch`,
`is_log_mdd`, `is_max_share`, …) plus `φ`.
"""
function log_mdd_combine(md::LogMDDDraws, loglh::AbstractVector, logprior::AbstractVector;
                         lognorm::Real = 0.0, se_method::Symbol = :cluster, n_batches::Integer = 10,
                         batch_rng::AbstractRNG = Xoshiro(99), tol::Real = 1e-10,
                         maxiter::Integer = 10_000)
    length(loglh) == length(logprior) == length(md) ||
        throw(DimensionMismatch("$(length(loglh)) loglh and $(length(logprior)) logprior for $(length(md)) draws"))
    # log_mdd_evaluate never returns NaN: a NaN here is a draw no chunk evaluated
    (any(isnan, loglh) || any(isnan, logprior)) &&
        throw(ArgumentError("loglh/logprior contain NaN: some proposal draws were not evaluated (missing SGE chunk?)"))
    lk = _kernel(md.φ, loglh, logprior)
    res = SMC.bridge_combine(md.bridge, lk; lognorm = lognorm, se_method = se_method,
                             n_batches = n_batches, batch_rng = batch_rng, tol = tol, maxiter = maxiter)
    return merge(res, (φ = md.φ,))
end

"""
```
effective_prior_lognorm(m::AbstractDSGEModel, data = nothing; regime_switching = <m's setting>,
                        p_valid = nothing, n_draws = 1_000, seed = 0,
                        add_zlb_duration = (false, 1), use_chand_recursion = <m's setting>,
                        mc_draws = 100_000)
```
The log normalizing constant of SMC's effective prior for `m`,

    lognorm = -Σⱼ log Pⱼ(lbⱼ < θⱼ < ubⱼ) - log P(finite likelihood | in bounds),

over the free slots (regime slots included). Add it to an estimate of log ∫ L π computed with
the stored log prior to put it on SMC's scale: SMC's initial cloud draws each free slot from its
prior within its value bounds and keeps only draws with a finite likelihood.

- The in-bounds masses come from the priors' CDFs (`SMC.prior_inbounds_logmass`).
- P(valid): from `p_valid` (a probability, or `(n_valid, n_draws)` summed over SGE tasks), or
  estimated from `n_draws` prior draws as SMC's `one_draw` makes them (`rand(m.parameters;
  regime_switching)`, the global RNG seeded with `seed` and restored afterwards), each solved
  and evaluated on `data` with the likelihood of `smc2`. For SGE, run this in each task with a
  different `seed`, sum `n_valid` and `n_draws`, and call it again with `p_valid`.

Returns `SMC.effective_prior_lognorm`'s named tuple: `lognorm`, `lognorm_se` (delta method,
from P(valid)), `sum_log_mass`, `log_mass`, `p_valid`, `n_valid`, `n_draws`, ….
"""
function effective_prior_lognorm(m::AbstractDSGEModel, data::Union{Nothing, AbstractMatrix} = nothing;
                                 regime_switching::Bool = _default_regime_switching(m),
                                 p_valid = nothing, n_draws::Integer = 1_000, seed::Integer = 0,
                                 add_zlb_duration::Tuple{Bool, Int} = (false, 1),
                                 use_chand_recursion::Bool = _default_chand(m),
                                 mc_draws::Integer = 100_000)
    if p_valid !== nothing
        return SMC.effective_prior_lognorm(m.parameters; regime_switching = regime_switching,
                                           p_valid = p_valid, mc_draws = mc_draws)
    end
    data === nothing &&
        throw(ArgumentError("pass `data` to estimate P(valid), or `p_valid` (1.0 to ignore it)"))
    D = Matrix{Float64}(data)
    loglik = function (parameters, _)
        update!(m, parameters; regime_switching = regime_switching)
        m <= Setting(:preprocessed_transitions, Dict())
        L = likelihood(m, D; sampler = false, catch_errors = true, add_zlb_duration = add_zlb_duration,
                       use_chand_recursion = use_chand_recursion, verbose = :none)
        return isnan(L) ? -Inf : L
    end
    out = SMC.effective_prior_lognorm(m.parameters; regime_switching = regime_switching,
                                      loglikelihood = loglik, data = D, n_draws = n_draws,
                                      seed = seed, mc_draws = mc_draws)
    ModelConstructors.toggle_regime!(m.parameters, 1)
    return out
end

# lognorm = :compute (both terms; `n_lognorm_draws` likelihood evaluations), :bounds (the
# in-bounds masses only, P(valid) = 1), :none (0) or a number
function _resolve_lognorm(m, data, lognorm; regime_switching, n_draws, seed,
                          add_zlb_duration, use_chand_recursion)
    lognorm isa Real && return (lognorm = Float64(lognorm), lognorm_se = 0.0, detail = nothing)
    lognorm === :none && return (lognorm = 0.0, lognorm_se = 0.0, detail = nothing)
    d = if lognorm === :compute
        effective_prior_lognorm(m, data; regime_switching = regime_switching, n_draws = n_draws,
                                seed = seed, add_zlb_duration = add_zlb_duration,
                                use_chand_recursion = use_chand_recursion)
    elseif lognorm === :bounds
        effective_prior_lognorm(m; regime_switching = regime_switching, p_valid = 1.0)
    else
        throw(ArgumentError("lognorm must be :compute, :bounds, :none or a number"))
    end
    return (lognorm = d.lognorm, lognorm_se = d.lognorm_se, detail = d)
end

"""
```
log_mdd_is_bound(m, data, cloud; φ = 1.0, τ = 0.9, M = 1_000, real_line = true,
                 rng = Xoshiro(0), weights = nothing, regime_switching = <m's setting>,
                 lognorm = 0.0, mapfun = map, n_boot = 500, boot_rng = Xoshiro(1), kwargs...)
```
Importance-sampling lower bound on log ∫ kernel + `lognorm` (`SMC.is_lower_bound`): M draws
from the normal fitted to the cloud (on the real line by default), truncated to its
τ-ellipsoid; mean(kernel/f) is unbiased for p(Y) ⋅ P_post(ellipsoid), so its log is a lower
bound in expectation. An MDD estimate clearly below it is wrong. `M` likelihood evaluations.
`kwargs` go to `log_mdd_kernel` (`add_zlb_duration`, `use_chand_recursion`). For SGE, use
`SMC.is_bound_draws`, `log_mdd_evaluate` on `SMC.proposal_parameters` and `SMC.is_bound_combine`.

Returns `(log_bound, nse_boot, log_point, post_mass, max_share, n_zero, n_draws, lognorm, τ,
real_line, φ)`.
"""
function log_mdd_is_bound(m::AbstractDSGEModel, data::AbstractMatrix, cloud; φ::Real = 1.0,
                          τ::Real = 0.9, M::Integer = 1_000, real_line::Bool = true,
                          rng::AbstractRNG = Xoshiro(0), weights = nothing,
                          regime_switching::Bool = _default_regime_switching(m), lognorm::Real = 0.0,
                          mapfun = map, n_boot::Integer = 500, boot_rng::AbstractRNG = Xoshiro(1),
                          kwargs...)
    _check_φ(φ)
    θ, loglh, logprior, w = _cloud_columns(cloud)
    weights === nothing || (w = Vector{Float64}(weights))
    free, bt = _free_slots(m, size(θ, 2), regime_switching)
    bd = SMC.is_bound_draws(θ, w; free_para_inds = free, bounds = bt, real_line = real_line, τ = τ,
                            M = M, rng = rng, logkernel = _kernel(φ, loglh, logprior))
    ev = log_mdd_evaluate(m, data, SMC.proposal_parameters(bd); in_support = bd.in_support,
                          mapfun = mapfun, regime_switching = regime_switching, kwargs...)
    out = SMC.is_bound_combine(bd, _kernel(φ, ev.loglh, ev.logprior); lognorm = lognorm,
                               n_boot = n_boot, rng = boot_rng)
    return merge(out, (φ = Float64(φ),))
end

"""
```
log_mdd_mhm(m, cloud; φ = 1.0, data = nothing, weights = nothing,
            regime_switching = <m's setting>, real_line = true, p = 0.1:0.1:0.9, lognorm = 0.0,
            support_correction = false, n_support_draws = 100_000, n_support_lik = 0,
            se = :bootstrap, n_boot = 100, clusters = :duplicates, rng = Xoshiro(0), kwargs...)
```
Geweke's modified harmonic mean (`SMC.modified_harmonic_mean`) from the cloud alone, a check
on the bridge. The weighting density f is a normal fitted to the weighted cloud, truncated to
its p-ellipsoid, on the real line by default. MHM is biased up by -log F when f puts mass
F < 1 where the kernel is 0; the support corrections add log F:

- model space (`real_line = false`) with `support_correction = true`: the in-bounds share of
  `n_support_draws` draws from f (`SMC.modified_harmonic_mean`'s correction; no likelihoods);
- `n_support_lik > 0` (needs `data`; either space): the share of f's in-bounds draws with a
  finite likelihood, from `n_support_lik` draws inside the largest ellipsoid (that many
  likelihood evaluations), per p. `kwargs` go to `log_mdd_kernel`.

Returns `SMC.modified_harmonic_mean`'s named tuple (`log_mdd` = mean over p, `by_p`,
`se_by_p`, `max_share`, `log_F`, …) plus `log_V` (the finite-likelihood share per p, 0 when not
estimated), `n_V` (the draws it is estimated from, per p) and `φ`. A `max_share` ≳ 0.1 means
the estimate is unreliable.
"""
function log_mdd_mhm(m::AbstractDSGEModel, cloud; φ::Real = 1.0,
                     data::Union{Nothing, AbstractMatrix} = nothing, weights = nothing,
                     regime_switching::Bool = _default_regime_switching(m), real_line::Bool = true,
                     p = 0.1:0.1:0.9, lognorm::Real = 0.0, support_correction::Bool = false,
                     n_support_draws::Integer = 100_000, n_support_lik::Integer = 0,
                     se::Symbol = :bootstrap, n_boot::Integer = 100, clusters = :duplicates,
                     rng::AbstractRNG = Xoshiro(0), kwargs...)
    _check_φ(φ)
    θ, loglh, logprior, w = _cloud_columns(cloud)
    weights === nothing || (w = Vector{Float64}(weights))
    return _log_mdd_mhm(m, θ, _kernel(φ, loglh, logprior), w; φ = φ, data = data,
                        regime_switching = regime_switching, real_line = real_line, p = p,
                        lognorm = lognorm, support_correction = support_correction,
                        n_support_draws = n_support_draws, n_support_lik = n_support_lik, se = se,
                        n_boot = n_boot, clusters = clusters, rng = rng, kwargs...)
end

function _log_mdd_mhm(m::AbstractDSGEModel, θ::AbstractMatrix, lk::AbstractVector, w::AbstractVector;
                      φ, data, regime_switching, real_line, p, lognorm, support_correction,
                      n_support_draws, n_support_lik, se, n_boot, clusters, rng, kwargs...)
    free, bt = _free_slots(m, size(θ, 2), regime_switching)
    θf = Matrix{Float64}(θ[:, free])
    res = SMC.modified_harmonic_mean(θf, lk, w; p = p, lognorm = lognorm, real_line = real_line,
                                     bounds = bt, support_correction = support_correction && !real_line,
                                     n_support_draws = n_support_draws, se = se, n_boot = n_boot,
                                     clusters = clusters, rng = rng)
    log_V = zeros(length(res.p)); n_V = zeros(Int, length(res.p))
    if n_support_lik > 0
        data === nothing && throw(ArgumentError("n_support_lik > 0 needs `data`"))
        # f as in modified_harmonic_mean: the weighted normal on the chosen space
        keep = findall(i -> isfinite(lk[i]) && w[i] > 0, eachindex(lk))
        Y = real_line ? SMC.bounds_to_real(bt, θf[keep, :]) : θf[keep, :]
        ok = findall(i -> all(isfinite, view(Y, i, :)), axes(Y, 1))
        Y = Y[ok, :]; W = w[keep][ok] ./ sum(w[keep][ok])
        d = size(Y, 2)
        μ, Σ = SMC.weighted_mean_cov(Y, W)
        L = cholesky(Symmetric(SMC.floored_cov(Σ))).L
        crit = [quantile(Chisq(d), q) for q in res.p]
        cmax = maximum(crit)
        Q = Float64[]; Θ = zeros(0, d)
        tries = 0
        while size(Θ, 1) < n_support_lik && tries < 1_000
            tries += 1
            B = randn(rng, d, 4 * n_support_lik); q = vec(sum(abs2, B, dims = 1))
            D = Matrix((μ .+ L * B[:, q .<= cmax])')
            D = real_line ? SMC.bounds_to_model(bt, D) : D
            inb = SMC.bounds_in_support(bt, D)
            Θ = vcat(Θ, D[inb, :]); append!(Q, q[q .<= cmax][inb])
        end
        Θ, Q = Θ[1:min(end, n_support_lik), :], Q[1:min(end, n_support_lik)]
        template = Vector{Float64}(θ[findfirst(i -> isfinite(lk[i]), eachindex(lk)), :])
        P = repeat(template', size(Θ, 1)); P[:, free] = Θ
        ev = log_mdd_evaluate(m, data, P; regime_switching = regime_switching, kwargs...)
        fin = isfinite.(ev.loglh)
        for (k, c) in enumerate(crit)
            inside = Q .<= c
            n_V[k] = count(inside)
            log_V[k] = n_V[k] > 0 ? log(count(fin .& inside) / n_V[k]) : 0.0
        end
    end
    by_p = res.by_p .+ log_V
    fp = Base.filter(isfinite, by_p)
    return merge(res, (log_mdd = isempty(fp) ? NaN : mean(fp), by_p = by_p, log_V = log_V, n_V = n_V,
                       φ = Float64(φ)))
end

"""
```
estimate_log_mdd(m, data, cloud; method = :bridge, φ = 1.0, lognorm = :compute,
                 n_lognorm_draws = 1_000, lognorm_seed = 0, mapfun = map,
                 weights = nothing, regime_switching = <m's setting>, real_line = true,
                 ν = 7.0, M = <number of particles>, split = :half, rng = Xoshiro(0),
                 clusters = :duplicates, se_method = :cluster, n_batches = 10,
                 τ = 0.9, p = 0.1:0.1:0.9, support_correction = false, n_support_lik = 0,
                 add_zlb_duration = (false, 1), use_chand_recursion = <m's setting>)
```
The log marginal data density log p(Y) of `m` from its SMC posterior `cloud` (an `SMC.Cloud` or
its particle matrix), relative to SMC's effective prior. With `φ < 1` and an intermediate SMC
stage's cloud it estimates that stage's log Z(φ) instead (kernel φ ⋅ loglh + logprior).

- `method`:
  - `:bridge` (default, recommended): bridge sampling on the real line with a multivariate t
    proposal (`log_mdd_draws` → `log_mdd_evaluate` → `log_mdd_combine`); `M` likelihood
    evaluations through `mapfun`. For large models use those three functions as an SGE array.
  - `:is_bound`: the IS lower bound (`log_mdd_is_bound`, `M` defaults to 1,000 there).
  - `:mhm`: the modified harmonic mean (`log_mdd_mhm`; no likelihood evaluations unless
    `n_support_lik > 0`).
- `lognorm`: `:compute` (default; `effective_prior_lognorm` with `n_lognorm_draws` prior draws,
  that many likelihood evaluations), `:bounds` (the in-bounds masses only, P(valid) = 1; no
  likelihoods), `:none`, or a number (e.g. computed once with `effective_prior_lognorm`).
- The other keywords are those of the function the method calls.

SMC's own incremental-weight estimate (`marginal_data_density(m, data)`, `SMC.smc_log_mdd`) is
biased low when the mutation does not keep up with the tempered posterior; this estimate uses
only the final cloud, so it does not inherit that bias as long as the cloud is a good posterior
sample.

Returns the method's named tuple (for `:bridge`: `log_mdd`, `nse`, `nse_batch`,
`is_log_mdd`, …; see `SMC.bridge_combine`) plus `method`, `lognorm`, `lognorm_se` and
`lognorm_detail`.
"""
function estimate_log_mdd(m::AbstractDSGEModel, data::AbstractMatrix, cloud; method::Symbol = :bridge,
                          φ::Real = 1.0, lognorm = :compute, n_lognorm_draws::Integer = 1_000,
                          lognorm_seed::Integer = 0, mapfun = map, weights = nothing,
                          regime_switching::Bool = _default_regime_switching(m), real_line::Bool = true,
                          ν::Real = 7.0, M::Union{Nothing, Integer} = nothing, split = :half,
                          rng::AbstractRNG = Xoshiro(0), clusters = :duplicates,
                          se_method::Symbol = :cluster, n_batches::Integer = 10, τ::Real = 0.9,
                          p = 0.1:0.1:0.9, support_correction::Bool = false,
                          n_support_lik::Integer = 0,
                          add_zlb_duration::Tuple{Bool, Int} = (false, 1),
                          use_chand_recursion::Bool = _default_chand(m))
    method in (:bridge, :is_bound, :mhm) || throw(ArgumentError("method must be :bridge, :is_bound or :mhm"))
    _check_φ(φ)
    kw = (add_zlb_duration = add_zlb_duration, use_chand_recursion = use_chand_recursion)
    ln = _resolve_lognorm(m, data, lognorm; regime_switching = regime_switching, n_draws = n_lognorm_draws,
                          seed = lognorm_seed, kw...)
    res = if method === :bridge
        θ, loglh, logprior, w = _cloud_columns(cloud)
        weights === nothing || (w = Vector{Float64}(weights))
        md = log_mdd_draws(m, θ, loglh, logprior, w; φ = φ, regime_switching = regime_switching,
                           real_line = real_line, ν = ν, M = M === nothing ? size(θ, 1) : M,
                           split = split, rng = rng, clusters = clusters)
        ev = log_mdd_evaluate(m, data, md; mapfun = mapfun, kw...)
        log_mdd_combine(md, ev.loglh, ev.logprior; lognorm = ln.lognorm, se_method = se_method,
                        n_batches = n_batches)
    elseif method === :is_bound
        log_mdd_is_bound(m, data, cloud; φ = φ, τ = τ, M = M === nothing ? 1_000 : M,
                         real_line = real_line, rng = rng, weights = weights,
                         regime_switching = regime_switching, lognorm = ln.lognorm, mapfun = mapfun, kw...)
    else
        log_mdd_mhm(m, cloud; φ = φ, data = data, weights = weights, regime_switching = regime_switching,
                    real_line = real_line, p = p, lognorm = ln.lognorm,
                    support_correction = support_correction, n_support_lik = n_support_lik,
                    clusters = clusters, rng = rng, kw...)
    end
    return merge(res, (method = method, lognorm = ln.lognorm, lognorm_se = ln.lognorm_se,
                       lognorm_detail = ln.detail))
end

"""
```
log_mdd_subset_correction(m, data, cloud, drop_obs; periods = :, n_particles = nothing,
                          rng = Xoshiro(0), weights = nothing, regime_switching = <m's setting>,
                          recompute_full = false, mapfun = map, n_boot = 1_000,
                          boot_rng = Xoshiro(1), use_chand_recursion = <m's setting>,
                          use_chand_recursion_subset = nothing, kwargs...)
log_mdd_subset_correction(Δ, weights; n_boot = 1_000, boot_rng = Xoshiro(1))
```
The correction from the log MDD of `data` to the log MDD of the same model on a subset of the
observations, from the posterior given `data` (no new estimation):

    log p(Y_sub) - log p(Y) = log E_post[exp(-Δ(θ))],   Δ = L_full(θ) - L_sub(θ),

where L_sub is the likelihood with the observables `drop_obs` (keys of `m.observables`, or row
indices) set to missing (NaN) in the columns `periods`. Use it to compare models estimated on
different observables on the same data. It is reliable only while sd(Δ) over the posterior is
small, since the importance weights are exp(-Δ): check the IS `ess`.

- `cloud`: the final posterior cloud given `data` (φ = 1). L_full is its stored loglh, or
  recomputed with `recompute_full = true`.
- `n_particles`: evaluate L_sub on a random subsample (without replacement, `rng`) of this
  size; `nothing` uses every particle with positive weight. One likelihood evaluation each
  (two with `recompute_full`), through `mapfun`.
- `use_chand_recursion_subset`: the filter for L_sub. By default the Chandrasekhar recursions
  are used only if the model uses them and the subset data have no missing values: with
  missing values they return a NaN likelihood, so L_sub then uses the standard Kalman filter
  (it differs from the Chandrasekhar likelihood only by rounding, about 1e-11 relative).
  `kwargs` go to `log_mdd_kernel` (`add_zlb_duration`).
- The second method takes Δ and the weights directly (e.g. from SGE chunks).

Returns `(correction, nse_boot, ess, n, Δ_mean, Δ_sd, Δ_min, Δ_max, Δ, rows)`: `nse_boot` is the
bootstrap SE over particles, `ess` the effective sample size of the weights ∝ wᵢ exp(-Δᵢ),
`rows` the cloud rows used.
"""
function log_mdd_subset_correction(Δ::AbstractVector{<:Real}, weights::AbstractVector{<:Real};
                                   n_boot::Integer = 1_000, boot_rng::AbstractRNG = Xoshiro(1))
    length(Δ) == length(weights) || throw(DimensionMismatch("Δ and weights differ in length"))
    all(isfinite, Δ) || throw(ArgumentError("Δ must be finite (the subset likelihood was -Inf for some particle)"))
    any(weights .< 0) && throw(ArgumentError("weights must be nonnegative"))
    n = length(Δ)
    corr(idx) = (lw = log.(weights[idx]) .- Δ[idx]; SMC.logsumexp(lw) - SMC.logsumexp(log.(weights[idx])))
    c = corr(1:n)
    boot = [corr(rand(boot_rng, 1:n, n)) for _ in 1:n_boot]
    lw = log.(weights) .- Δ; ω = exp.(lw .- SMC.logsumexp(lw))
    return (correction = c, nse_boot = n_boot >= 2 ? std(boot) : NaN, ess = 1 / sum(abs2, ω), n = n,
            Δ_mean = mean(Δ), Δ_sd = n > 1 ? std(Δ) : 0.0, Δ_min = minimum(Δ), Δ_max = maximum(Δ),
            Δ = Vector{Float64}(Δ))
end
function log_mdd_subset_correction(m::AbstractDSGEModel, data::AbstractMatrix, cloud, drop_obs;
                                   periods = Colon(), n_particles::Union{Nothing, Integer} = nothing,
                                   rng::AbstractRNG = Xoshiro(0), weights = nothing,
                                   regime_switching::Bool = _default_regime_switching(m),
                                   recompute_full::Bool = false, mapfun = map, n_boot::Integer = 1_000,
                                   boot_rng::AbstractRNG = Xoshiro(1),
                                   use_chand_recursion::Bool = _default_chand(m),
                                   use_chand_recursion_subset::Union{Nothing, Bool} = nothing, kwargs...)
    θ, loglh, _, w = _cloud_columns(cloud)
    weights === nothing || (w = Vector{Float64}(weights))
    _free_slots(m, size(θ, 2), regime_switching)          # checks the layout
    obs = drop_obs isa Union{Symbol, Integer} ? [drop_obs] : collect(drop_obs)
    rowsobs = Int[o isa Symbol ? m.observables[o] : Int(o) for o in obs]
    all(r -> 1 <= r <= size(data, 1), rowsobs) || throw(ArgumentError("observable rows $rowsobs outside the data"))
    data_sub = Matrix{Float64}(data); data_sub[rowsobs, periods] .= NaN
    cand = findall(i -> w[i] > 0 && isfinite(loglh[i]), eachindex(w))
    rows = n_particles === nothing ? cand :
           cand[randperm(rng, length(cand))[1:min(n_particles, length(cand))]]
    chand_sub = use_chand_recursion_subset === nothing ?
        (use_chand_recursion && !any(isnan, data_sub)) : use_chand_recursion_subset
    Lsub = log_mdd_evaluate(m, data_sub, θ; rows = rows, mapfun = mapfun, regime_switching = regime_switching,
                            use_chand_recursion = chand_sub, kwargs...).loglh
    Lfull = recompute_full ?
        log_mdd_evaluate(m, data, θ; rows = rows, mapfun = mapfun, regime_switching = regime_switching,
                         use_chand_recursion = use_chand_recursion, kwargs...).loglh : loglh[rows]
    out = log_mdd_subset_correction(Lfull .- Lsub, w[rows]; n_boot = n_boot, boot_rng = boot_rng)
    return merge(out, (rows = rows,))
end
