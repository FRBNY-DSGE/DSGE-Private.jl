"""
```
decompose_forecast(m_new, m_old, df_new, df_old, input_type, cond_new, cond_old,
    classes; verbose = :low, kwargs...)

decompose_forecast(m_new, m_old, df_new, df_old, params_new, params_old,
    cond_new, cond_old, classes; check = false)
```
explains the differences between an old forecast and a new forecast
by decomposing the differences into three sources:

(1) Data revisions,
(2) News (e.g. new data that has become available since the old forecast),
(3) Re-estimation (i.e. changes in model parameters).

This function **does not** compute which shocks explain a forecast.
For example, if you want to know whether TFP or financial shocks
drive a given forecast, then you want to compute the shock decomposition
output variable (see `?shock_decompositions`, `forecast_one`, and `compute_meansbands`).

### Inputs

- `m_new::M` and `m_old::M` where `M<:AbstractDSGEModel`
- `df_new::DataFrame` and `df_old::DataFrame`
- `cond_new::Symbol` and `cond_old::Symbol`
- `classes::Vector{Symbol}`: some subset of `[:states, :obs, :pseudo]`

**Method 1 only:**

- `input_type::Symbol`: estimation type to use. Parameters will be loaded using
  `load_draws(m_new, input_type)` and `load_draws(m_old, input_type)` in this
  method

**Method 2 only:**

- `params_new::Vector{Float64}` and `params_old::Vector{Float64}`: single
  parameter draws to use

### Keyword Arguments

- `check::Bool`: whether to check that the individual components add up to the
  correct total difference in forecasts. This roughly doubles the runtime

**Method 1 only:**

- `verbose::Symbol`

### Outputs

The first method returns nothing. The second method returns
`decomp::Dict{Symbol, Matrix{Float64}}`, which has keys of the form
`:decomp<component><class>` and values of size `Ny` x `Nh`, where

- `Ny` is the number of variables in the given class
- `Nh` is the number of common forecast periods, i.e. periods between
  `date_forecast_start(m_new)` and `date_forecast_end(m_old)`
"""
function decompose_forecast(m_new::M, m_old::M, df_new::DataFrame, df_old::DataFrame,
                            input_type::Symbol, cond_new::Symbol, cond_old::Symbol,
                            classes::Vector{Symbol}; verbose::Symbol = :low,
                            forecast_string_new::String = "",
                            forecast_string_old::String = "",
                            params_new::AbstractArray = Vector{Float64}(undef, 0),
                            params_old::AbstractArray = Vector{Float64}(undef, 0),
                            apply_altpolicy::Bool = false, catch_smoother_lapack::Bool = false,
                            model_decomp::Bool = false,
                            kwargs...) where M<:AbstractDSGEModel

    # Get output file names
    decomp_output_files = get_decomp_output_files(m_new, m_old, input_type, cond_new, cond_old, classes, forecast_string_old = forecast_string_old, forecast_string_new = forecast_string_new, model_decomp = model_decomp)

    info_print(verbose, :low, "Decomposing forecast...")
    println(verbose, :low, "Start time: $(now())")

    # Set up call to lower-level method
    f(params_new::Vector{Float64}, params_old::Vector{Float64}) =
      decompose_forecast(m_new, m_old, df_new, df_old, params_new, params_old,
                         cond_new, cond_old, classes; apply_altpolicy = apply_altpolicy,
                         catch_smoother_lapack = catch_smoother_lapack, model_decomp = model_decomp,
                         kwargs...)

    # Single-draw forecasts
    if input_type in [:mode, :mean, :init]

        if isempty(params_new)
            params_new = load_draws(m_new, input_type, verbose = verbose, use_highest_posterior_value = input_type == :mode)
        end
        if isempty(params_old)
            params_old = load_draws(m_old, input_type, verbose = verbose, use_highest_posterior_value = input_type == :mode)
        end
        decomps = f(params_new, params_old)
        write_forecast_decomposition(m_new, m_old, input_type, classes, decomp_output_files, decomps,
                                     forecast_string_new = forecast_string_new, forecast_string_old = forecast_string_old,
                                     verbose = verbose, model_decomp = model_decomp)

    # Multiple-draw forecasts
    elseif input_type == :full

        block_inds, block_inds_thin = forecast_block_inds(m_new, input_type)
        nblocks = length(block_inds)
        total_forecast_time = 0.0

        for block = 1:nblocks
            println(verbose, :low)
            info_print(verbose, :low, "Decomposing block $block of $nblocks...")
            begin_time = time_ns()

            # Get to work!
            params_new_block = isempty(params_new) ? load_draws(m_new, input_type, block_inds[block], verbose = verbose) :
                [params_new[block_inds[block][i],:] for i in 1:length(block_inds[block])]
            params_old_block = isempty(params_old) ? load_draws(m_old, input_type, block_inds[block], verbose = verbose) :
                [params_old[block_inds[block][i],:] for i in 1:length(block_inds[block])]
            mapfcn = use_parallel_workers(m_new) ? pmap : map
            decomps = mapfcn(f, params_new_block, params_old_block)

            # Assemble outputs from this block and write to file
            decomps = convert(Vector{Dict{Symbol, Array{Float64}}}, decomps)
            decomps = assemble_block_outputs(decomps)
            write_forecast_decomposition(m_new, m_old, input_type, classes, decomp_output_files, decomps,
                                         block_number = Nullable(block), block_inds = block_inds_thin[block],
                                         forecast_string_new = forecast_string_new, forecast_string_old = forecast_string_old,
                                         verbose = verbose, model_decomp = model_decomp)
            GC.gc()

            # Calculate time to complete this block, average block time, and
            # expected time to completion
            block_time = (time_ns() - begin_time)/1e9
            total_forecast_time += block_time
            total_forecast_time_min     = total_forecast_time/60
            expected_time_remaining     = (total_forecast_time/block)*(nblocks - block)
            expected_time_remaining_min = expected_time_remaining/60

            println(verbose, :low, "\nCompleted $block of $nblocks blocks.")
            println(verbose, :low, "Total time elapsed: $total_forecast_time_min minutes")
            println(verbose, :low, "Expected time remaining: $expected_time_remaining_min minutes")
        end # of loop through blocks

    else
        error("Invalid input_type: $input_type. Must be in [:mode, :mean, :init, :full]")
    end

    combine_raw_forecast_output_and_metadata(m_new, decomp_output_files, verbose = verbose)

    println(verbose, :low, "\nForecast decomposition complete: $(now())")
end

"""
```
align_by_date(new_dates, old_dates, old_values)
```

`old_values` (observed on `old_dates`) placed on `new_dates`, with `missing` where `old_dates` has no
observation. Unlike padding the end, this works whatever the two date ranges are.
"""
function align_by_date(new_dates::AbstractVector{Date}, old_dates::AbstractVector{Date}, old_values::AbstractVector)
    old_rows = Dict(zip(old_dates, old_values))
    return [get(old_rows, d, missing) for d in new_dates]
end

# Keys of a name => index dict (observables, shocks, ...) in index order.
function dict_names_by_index(d::AbstractDict{Symbol, Int})
    names = Vector{Symbol}(undef, length(d))
    for (k, i) in d
        names[i] = k
    end
    return names
end

# The variables (rows) of a decomposition class, in output order.
function decomp_var_names(class::Symbol, observables::AbstractDict, pseudo_observables::AbstractDict,
                          m::AbstractDSGEModel)
    class == :obs    && return dict_names_by_index(observables)
    class == :pseudo && return dict_names_by_index(pseudo_observables)
    # Augmented states are numbered after the endogenous states
    class == :states && return dict_names_by_index(merge(Dict{Symbol, Int}(m.endogenous_states),
                                                         Dict{Symbol, Int}(m.endogenous_states_augmented)))
    error("Unknown decomposition class $class")
end

"""
```
align_rows(x, from, to)
```
`x`, whose rows are the variables `from`, with its rows put on the variables `to` by name. Rows of
`to` that are not in `from` are NaN. Returns `x` itself when `from == to`.
"""
function align_rows(x::AbstractArray, from::AbstractVector{Symbol}, to::AbstractVector{Symbol})
    from == to && return x
    size(x, 1) == length(from) ||
        throw(DimensionMismatch("$(size(x, 1)) rows but $(length(from)) variable names"))
    out = fill(NaN, length(to), size(x)[2:end]...)
    for (j, name) in enumerate(to)
        i = findfirst(==(name), from)
        isnothing(i) || (selectdim(out, 1, j) .= selectdim(x, 1, i))
    end
    return out
end

# True when the two models have the same parameters in the same order.
same_parameter_names(m1::AbstractDSGEModel, m2::AbstractDSGEModel) =
    length(m1.parameters) == length(m2.parameters) &&
    all(p1.key == p2.key for (p1, p2) in zip(m1.parameters, m2.parameters))

"""
```
new_params_on_old_model(m_new, m_old, params_new, params_old)
```
Parameters for forecasting with `m_old` at the new estimates when the two models have different
parameters. Each parameter of `m_old` that `m_new` also has (by name) is `m_new`'s, at `params_new`;
every other parameter of `m_old` keeps its value at `params_old`. Returns the parameter vector, in
`m_old`'s order, and the matching flat values (regime-1 values, then the other regimes' values, as
`load_draws` returns them and `update!` reads them). Neither model is changed.
"""
function new_params_on_old_model(m_new::AbstractDSGEModel, m_old::AbstractDSGEModel,
                                 params_new::AbstractVector, params_old::AbstractVector)
    mn = deepcopy(m_new)
    mo = deepcopy(m_old)
    DSGE.update!(mn, params_new)
    DSGE.update!(mo, params_old)
    n_new = length(mn.parameters)
    pars  = deepcopy(mo.parameters)
    for (i, p) in enumerate(pars)
        j = get(mn.keys, p.key, 0)
        1 <= j <= n_new && (pars[i] = deepcopy(mn.parameters[j]))
    end
    # Solving leaves regime-switching parameters toggled to some regime; update! reads the flat values
    # as regime 1 first (e.g. ρ_meas_π is fixed at 0 in regime 1 but bounded away from 0 in regime 2)
    ModelConstructors.toggle_regime!(pars, 1)
    vals = ModelConstructors.get_values(pars; regime_switching = true)
    return pars, vals
end

"""
```
set_initial_gaps!(df, m)
```
AIT models (e.g. ss104) observe the initial output and price gaps in 2020Q2 (`obs_ygap`, `obs_pgap`), set to
`-get_setting(m, :ygap_value)` and `-get_setting(m, :pgap_value)`. Write `m`'s values into that row of `df`. Each gap is
written only when `df` has the column and `m` has the setting, so models without AIT (e.g. ss123) are left alone.
"""
function set_initial_gaps!(df::DataFrame, m::AbstractDSGEModel)
    ind = findfirst(df[!, :date] .== Date("2020-06-30"))
    isnothing(ind) && return df
    for (col, key) in ((:obs_ygap, :ygap_value), (:obs_pgap, :pgap_value))
        if hasproperty(df, col) && haskey(m.settings, key)
            df[ind, col] = -get_setting(m, key)
        end
    end
    return df
end

"""
```
map_on_regimes(d, regimes)
```
A model-regime => parameter-regime mapping like `d` (same type), on the model regimes `regimes`: each regime `d` has
keeps its value, regimes after `d`'s last take the value of `d`'s last regime, and regimes before `d`'s first take
the value of its first. `d` is not changed.
"""
function map_on_regimes(d::AbstractDict, regimes)
    isempty(d) && throw(ArgumentError("map_on_regimes: empty mapping"))
    rs = sort(collect(keys(d)))
    out = empty(d)
    for r in sort(collect(regimes))
        out[r] = haskey(d, r) ? d[r] : (r > rs[end] ? d[rs[end]] : d[rs[1]])
    end
    return out
end

"""
```
keep_forecast_mapping(m2p, m2p_old, pars, r_start)
```
A copy of the `model2para_regime` dict `m2p` in which, for each parameter of `pars` that both dicts map, the model
regimes `>= r_start` take `m2p_old`'s parameter regimes, provided the parameter has every parameter regime that
`m2p_old` uses there (otherwise that parameter keeps `m2p`'s mapping). Neither input is changed.
"""
function keep_forecast_mapping(m2p::AbstractDict, m2p_old::AbstractDict, pars, r_start::Int)
    out = deepcopy(m2p)
    for p in pars
        k = p.key
        (haskey(out, k) && haskey(m2p_old, k)) || continue
        regs = [r for r in keys(m2p_old[k]) if r >= r_start]
        have = (!isempty(p.regimes) && haskey(p.regimes, :value)) ? keys(p.regimes[:value]) : (1,)
        all(m2p_old[k][r] in have for r in regs) || continue
        d = copy(out[k])
        for r in regs
            d[r] = m2p_old[k][r]
        end
        out[k] = d
    end
    return out
end

function decompose_forecast(m_new::M, m_old::M, df_new::DataFrame, df_old::DataFrame,
                            params_new::Vector{Float64}, params_old::Vector{Float64},
                            cond_new::Symbol, cond_old::Symbol, classes::Vector{Symbol};
                            check::Bool = false, apply_altpolicy::Bool = false,
                            catch_smoother_lapack::Bool = false,
                            forecast_string_old::String = "",
                            forecast_string_new::String = "",
                            endogenous_zlb_new::Bool = false, endogenous_zlb_old::Bool = false,
                            enforce_zlb_new::Bool = false, enforce_zlb_old::Bool = false,
                            set_zlb_regime_vals_new::Function = identity, set_zlb_regime_vals_old::Function = identity,
                            model_decomp::Bool = false,
                            m_oldspd::Union{Nothing, M} = nothing,
                            df_oldspd::Union{Nothing, DataFrame} = nothing,
                            para_oldspd::Union{Nothing, Vector{Float64}} = nothing,
                            ) where M<:AbstractDSGEModel

    # Work on copies. The steps below change model settings and parameters and edit df_old; none of
    # that may leak back to the caller (or into the next draw's decomposition), and the two models
    # must not end up sharing parameter objects or dicts.
    m_new  = deepcopy(m_new)
    m_old  = deepcopy(m_old)
    df_old = deepcopy(df_old)

    # Check numbers of periods
    T, k, H = decomposition_periods(m_new, m_old, df_new, df_old, cond_new, cond_old)

    gap_exists = (k > 0)

    # Forecast
    f(m::AbstractDSGEModel, df::DataFrame, params::Vector{Float64}, cond_type::Symbol; kwargs...) =
        decomposition_forecast(m, df, params, cond_type, T, k, H; apply_altpolicy = apply_altpolicy,
                               catch_smoother_lapack = catch_smoother_lapack,
                               kwargs..., check = check)

    # Save some original settings
    m_new_shocks = copy(m_new.exogenous_shocks)
    m_new_obs = copy(m_new.observables)
    m_new_pseudoobs = copy(m_new.pseudo_observables)

    #= Change old parameters to forecast old model with new parameters
    m_old.parameters = copy(m_new.parameters)
    if haskey(m_new.settings, :model2para_regime)
        m_old <= Setting(:model2para_regime, get_setting(m_new, :model2para_regime))
    end=#

    #New forecast
    out1 = f(m_new, df_new, params_new, cond_new, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
             set_zlb_regime_vals = set_zlb_regime_vals_new) # new data, new params
    df_new_oldspd = deepcopy(df_new)
    for i in expected_ffr(m_new)
        var = "obs_exp_nominalrate$i"
        if in(var, names(df_old))
            #pad missings to the old df data (here, we replace the spd data in the new df with the old df's data, adding missings to
            #account for quarter differences)
            #if both forecasts have same conditional quarter, df_new_oldspd is just the old spd with no missings
            df_new_oldspd[!, var] = align_by_date(df_new[!, :date], df_old[!, :date], df_old[!, var])
        end
    end

    new_regime = get_setting(m_new, :n_hist_regimes) + 1
    old_regime = get_setting(m_old, :n_hist_regimes) + 1

    #the point of out1-out1_5 should be to see just the effect of updating the spd data (out1 contains the completely new dataframe
    #with all new SPD values, while out1_5 contains most of the new dataframe, but where the expected nominal rate 1-6 periods ahead
    #columns hold the old forecast's SPD values)

     out1_5 = f(m_new, df_new_oldspd, params_new, cond_new, outputs = [:forecast, :shockdec],
               enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
               set_zlb_regime_vals = set_zlb_regime_vals_new)


    #new code to remove cond meas err from current regime from new model - this keeps the effect of cond meas err being on for
    #current quarter within new conditional data category
    cond_meas_err_paras = haskey(m_new.settings, :model2para_regime) ?
        Base.filter(k -> haskey(get_setting(m_new, :model2para_regime), k), [:σ_condgdp, :σ_condcorepce]) : Symbol[]
    if gap_exists #do not do unless there is a gap in forecasts
        for k in cond_meas_err_paras
            get_setting(m_new, :model2para_regime)[k][new_regime] = 1
            # m_old's conditional quarter: as in the old forecast (on, regime 2, only if the old forecast used it, i.e.
            # cond_type = :full under the forecast conventions), so out3 - out4 is a pure data revision
            m2p_o = haskey(m_old.settings, :model2para_regime) ? get_setting(m_old, :model2para_regime) : nothing
            get_setting(m_new, :model2para_regime)[k][old_regime] =
                (!isnothing(m2p_o) && haskey(m2p_o, k) && haskey(m2p_o[k], old_regime)) ? m2p_o[k][old_regime] : 2
            #= Old: always on, also for :semi / :none old forecasts, which never had it
            get_setting(m_new, :model2para_regime)[k][old_regime] = 2 =#
        end
    end


#= New Model with Old Model AIT, New Data, New Data
    m_new <= Setting(:flexible_ait_φ_π, get_setting(m_old,:flexible_ait_φ_π))
    m_new <= Setting(:flexible_ait_φ_y, get_setting(m_old,:flexible_ait_φ_y))
    m_new <= Setting(:ait_Thalf, get_setting(m_old,:ait_Thalf))
    m_new <= Setting(:gdp_Thalf, get_setting(m_old,:gdp_Thalf))
    m_new <= Setting(:pgap_value, get_setting(m_old,:pgap_value))
    m_new <= Setting(:ygap_value, get_setting(m_old,:ygap_value))
    m_new <= Setting(:flexible_ait_ρ_smooth, get_setting(m_old,:flexible_ait_ρ_smooth))
    out2 = f(m_new, df_new, params_new, cond_new, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
             set_zlb_regime_vals = set_zlb_regime_vals_new)
    # Eqcond Changes
    m_new <= Setting(:regime_eqcond_info, deepcopy(get_setting(m_old, :regime_eqcond_info)))
    m_new <= Setting(:alternative_policies, deepcopy(get_setting(m_old, :alternative_policies)))
    m_new <= Setting(:temporary_altpolicy_length, get_setting(m_old, :temporary_altpolicy_length))
    m_new <= Setting(:tvis_information_set, deepcopy(get_setting(m_old, :tvis_information_set)))
    setup_regime_switching_inds!(m_new, cond_type = cond_new)
    out3 = f(m_new, df_new, params_new, cond_new, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
    set_zlb_regime_vals = set_zlb_regime_vals_new)=#


    # DATA
    # Remove just latest quarter of data

    # From df_new_oldspd (the new data with the old SPD), not df_new: out1 - out1_5 already holds every SPD change. Built
    # from df_new, out2/out3 had the new SPD again, so an SPD revision before the latest quarter showed up in :spd and,
    # with the opposite sign, in :release, and once more in :cond / :revise.
    df_new_lesscond = df_new_oldspd[df_new_oldspd[!, :date] .<= DSGE.iterate_quarters(get_setting(m_new, :date_conditional_end), -1), :]
    #= Old: df_new_lesscond = df_new[df_new[!, :date] .<= DSGE.iterate_quarters(get_setting(m_new, :date_conditional_end), -1), :] =#

    #this is a forecast with m_new, new params, and df without latest quarter of data
    out2 = f(m_new, df_new_lesscond, params_new, :none, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
             set_zlb_regime_vals = set_zlb_regime_vals_new)

    # Single out forecast quarter data revisions
    allowmissing!(df_new_lesscond)


    #the below lines find what was present in the old df's last row (its conditional data) and set the corresponding row in the
    #new df to hold this data from the old df

    #forecast with m_new, new params, and df without latest quarter of data, in which the last row is what the df_old's last row is
    #so out2-out3 or out1_5-out3 shows you what the effect of new data in that last quarter of old df is

    # Only the columns both data frames have: the old model may observe series the new one doesn't
    # (e.g. obs_avgshortinflation), and indexing df_new_lesscond with them threw an ArgumentError.
    # When the columns are the same this is names(df_old), as before.
    shared_cols = intersect(names(df_old), names(df_new_lesscond))
    if gap_exists
       df_new_lesscond[.&(df_new_lesscond[!, :date] .<= get_setting(m_old, :date_conditional_end), #quarter of conditional data
                                                                                                   #for m_old
                        df_new_lesscond[!, :date] .>= get_setting(m_old, :date_forecast_start)), #first forecast quarter of m_old
                        shared_cols] = df_old[.&(df_old[!, :date] .<= get_setting(m_old, :date_conditional_end),
                        df_old[!, :date] .>= get_setting(m_old, :date_forecast_start)), shared_cols]
    else
       df_new_lesscond = vcat(df_new_lesscond, df_old[.&(df_old[!, :date] .<= get_setting(m_old, :date_conditional_end),
                                                         df_old[!, :date] .>= get_setting(m_old, :date_forecast_start)), shared_cols];
                              cols = :union)
    end
    #= Old: used all of df_old's columns
    if gap_exists
       df_new_lesscond[.&(df_new_lesscond[!, :date] .<= get_setting(m_old, :date_conditional_end),
                        df_new_lesscond[!, :date] .>= get_setting(m_old, :date_forecast_start)),
                        names(df_old)] = df_old[.&(df_old[!, :date] .<= get_setting(m_old, :date_conditional_end),
                        df_old[!, :date] .>= get_setting(m_old, :date_forecast_start)), :]
    else
       df_new_lesscond = vcat(df_new_lesscond, df_old[.&(df_old[!, :date] .<= get_setting(m_old, :date_conditional_end),
                                                         df_old[!, :date] .>= get_setting(m_old, :date_forecast_start)), :])
    end
    =#

     #use when the old forecast's cond type is none
    # df_new_lesscond[.&(df_new_lesscond[!, :date] .<= DSGE.iterate_quarters(get_setting(m_old, :date_conditional_end), - 1),
    #                    df_new_lesscond[!, :date] .>= DSGE.iterate_quarters(get_setting(m_old, :date_forecast_start), - 1)),
    #                    names(df_old)] = df_old[.&(df_old[!, :date] .<=
    #                                      DSGE.iterate_quarters(get_setting(m_old, :date_conditional_end), - 1),
    #                    df_old[!, :date] .>= DSGE.iterate_quarters(get_setting(m_old, :date_forecast_start),-1)), :]


    #NOTE: in the case that there is no forecast quarter gap (old df's conditional data row is the same date as the new df's
    #conditional data row), we're just inserting the old df's conditional data row in as the new df's conditional data. Therefore,
    #we need to switch cond_type to full
    if gap_exists
        out3_cond_type = :none
    else
        out3_cond_type = :full
    end
    out3 = f(m_new, df_new_lesscond, params_new, out3_cond_type, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
             set_zlb_regime_vals = set_zlb_regime_vals_new)

#=df_new_lesscond = df_new[df_new[!,:date] .<= get_setting(m_old, :date_conditional_end), :]
    m_new <= Setting(:date_conditional_end, get_setting(m_old, :date_conditional_end))
    out4 = f(m_new, df_new_lesscond, params_new, cond_new, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
             set_zlb_regime_vals = set_zlb_regime_vals_new)
    # Single out forecast quarter data revisions
    df_new_lesscond[.&(df_new_lesscond[!, :date] .<= get_setting(m_old, :date_conditional_end),
                       df_new_lesscond[!, :date] .>= get_setting(m_old, :date_forecast_start)), :] = df_old[.&(df_old[!, :date] .<= get_setting(m_old, :date_conditional_end),
                df_old[!, :date] .>= get_setting(m_old, :date_forecast_start)), :]
    out5 = f(m_new, df_new_lesscond, params_new, cond_new, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
             set_zlb_regime_vals = set_zlb_regime_vals_new)=#
    # All other data revisions
    # Change m_new to allow forecasting with old data
    m_new_olddf = deepcopy(m_new)
    m_new_olddf <= Setting(:data_vintage, get_setting(m_old, :data_vintage))
    m_new_olddf <= Setting(:cond_vintage, get_setting(m_old, :cond_vintage))
    m_new_olddf <= Setting(:date_forecast_start, get_setting(m_old, :date_forecast_start))
    m_new_olddf <= Setting(:date_conditional_end, get_setting(m_old, :date_conditional_end))

    haskey(m_new_olddf.settings, :reg_forecast_start) && m_new_olddf <= Setting(:reg_forecast_start,
                                                                                collect(keys(get_setting(m_new_olddf, :regime_dates)))[findfirst(values(get_setting(m_new_olddf, :regime_dates)) .== get_setting(m_old, :date_forecast_start))])
    haskey(m_new_olddf.settings, :n_cond_regimes) && m_new_olddf <= Setting(:n_cond_regimes, get_setting(m_old, :n_cond_regimes))
    haskey(m_new_olddf.settings, :reg_post_conditional_end) && m_new_olddf <= Setting(:reg_post_conditional_end,
                                                                                      findlast(sort!(collect(values(get_setting(m_new_olddf, :regime_dates)))) .<= date_conditional_end(m_new_olddf))+1)
    haskey(m_new_olddf.settings, :n_hist_regimes) && m_new_olddf <= Setting(:n_hist_regimes, get_setting(m_new_olddf, :reg_forecast_start) - 1 + get_setting(m_new_olddf, :n_cond_regimes))
    haskey(m_new_olddf.settings, :n_fcast_regimes) && m_new_olddf <= Setting(:n_fcast_regimes, get_setting(m_new_olddf, :n_regimes) - get_setting(m_new_olddf, :reg_forecast_start) + 1)

    if length(names(df_new)) > length(names(df_old))
        n_new = length(names(df_new))
        n_old = length(names(df_old))
        offset = size(df_new,1)-size(df_old,1)
        for col_i in 1:(n_new-n_old)
            colname = names(df_new)[n_old + col_i]
            df_old[!, colname] = df_new[1+offset:end, colname]
        end
    end

    # Save settings for future resetting
    m_old_params = deepcopy(m_old.parameters)
    m_old_mod2par = haskey(m_old.settings, :model2para_regime) ? deepcopy(get_setting(m_old, :model2para_regime)) : nothing

    # σ_condgdp / σ_condcorepce as in the old forecast. m_new_olddf has m_new's regimes, which can be more than
    # m_old's (the forecast conventions add a regime per quarter: ss123 Dec 2026 has 30, Oct 2026 29), so the old
    # mapping is put on m_new_olddf's regimes (later regimes take its last regime's value, the old forecast horizon).
    # Copying m_old's mapping as is threw "Key error for parameter σ_condgdp in regime 30" when solving m_new_olddf.
    for k in cond_meas_err_paras
        haskey(get_setting(m_old, :model2para_regime), k) || continue
        m2p_olddf = get_setting(m_new_olddf, :model2para_regime)
        m2p_olddf[k] = map_on_regimes(get_setting(m_old, :model2para_regime)[k], keys(m2p_olddf[k]))
    end
    #= Old: get_setting(m_new_olddf, :model2para_regime)[k] = deepcopy(get_setting(m_old, :model2para_regime)[k]) =#

    # Use new model's initial pgap and ygap
    set_initial_gaps!(df_old, m_new)

    #m_new with changes made to allow for forecasting with old data, old_df, new params so out3 - out4 shows the effect of the
    #difference between df_new_lesscond with last row of df_old as last row of df_new_lesscond and df_old - so this is the
    #difference of ALL OTHER ROWS between df_new_lesscond and df_old

    out4 = f(m_new_olddf, df_old, params_new, cond_new, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
             set_zlb_regime_vals = set_zlb_regime_vals_new)

    #=m_old_params = copy(m_old.parameters)
    m_old_mod2par = haskey(m_old.settings, :model2para_regime) ? get_setting(m_old, :model2para_regime) : nothing
    #out6 = f(m_new_olddf, df_old, params_new, cond_new, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
             set_zlb_regime_vals = set_zlb_regime_vals_new)=#

    #comment below out for m1010 (including pgap and ygap changes)
    #removing the calculation of out4 and out5 to apply all AIT/eqcond changes to out7 directly
    # New Model with Old Model AIT, New Data, New Data
    #m_new_olddf <= Setting(:flexible_ait_φ_π, get_setting(m_old,:flexible_ait_φ_π))
    #m_new_olddf <= Setting(:flexible_ait_φ_y, get_setting(m_old,:flexible_ait_φ_y))
    #m_new_olddf <= Setting(:ait_Thalf, get_setting(m_old,:ait_Thalf))
    #m_new_olddf <= Setting(:gdp_Thalf, get_setting(m_old,:gdp_Thalf))
    #m_new_olddf <= Setting(:pgap_value, get_setting(m_old,:pgap_value))
    #m_new_olddf <= Setting(:ygap_value, get_setting(m_old,:ygap_value))
    #m_new_olddf <= Setting(:flexible_ait_ρ_smooth, get_setting(m_old,:flexible_ait_ρ_smooth))

    # Reset to old initial pgap and ygap
    set_initial_gaps!(df_old, m_old)

    #when out4 and out5 are subtracted, we are just seeing the effect of the changes made to the model for AIT
    #out5 = f(m_new_olddf, df_old, params_new, cond_old, outputs = [:forecast, :shockdec],
    #         enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
    #         set_zlb_regime_vals = set_zlb_regime_vals_new)

    #NOTE: moving out4-out5 and out5-out6 to be included in "other" category

    # Eqcond Changes
    #m_new_olddf <= Setting(:regime_eqcond_info, deepcopy(get_setting(m_old, :regime_eqcond_info)))
    #m_new_olddf <= Setting(:alternative_policies, deepcopy(get_setting(m_old, :alternative_policies)))
    #m_new_olddf <= Setting(:temporary_altpolicy_length, get_setting(m_old, :temporary_altpolicy_length))
    #m_new_olddf <= Setting(:tvis_information_set, deepcopy(get_setting(m_old, :tvis_information_set)))
    #setup_regime_switching_inds!(m_new_olddf, cond_type = cond_old)

    #out6 = f(m_new_olddf, df_old, params_new, cond_old, outputs = [:forecast, :shockdec],
    #        enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
    #         set_zlb_regime_vals = set_zlb_regime_vals_new)


    # Other Model Settings
    if same_parameter_names(m_new, m_old)
        m_old.parameters = deepcopy(m_new.parameters)
        if haskey(m_new.settings, :model2para_regime)
            m_old <= Setting(:model2para_regime, deepcopy(get_setting(m_new, :model2para_regime)))
        end
        params_new_on_old = params_new
    else
        # The models have different parameters (e.g. the old one has the anticipated mark-up σ's).
        # Copying m_new's parameters onto m_old left m_old's name -> index table stale, so 17 names
        # pointed at the wrong parameter and steadystate! threw a BoundsError. Map by name instead:
        # shared parameters take the new values, the old model's own keep their old values.
        m_old.parameters, params_new_on_old = new_params_on_old_model(m_new, m_old, params_new, params_old)
        if haskey(m_new.settings, :model2para_regime) && haskey(m_old.settings, :model2para_regime)
            m2p = deepcopy(get_setting(m_old, :model2para_regime))
            for (k, v) in get_setting(m_new, :model2para_regime)
                haskey(m_old.keys, k) && m_old.keys[k] <= length(m_old.parameters) && (m2p[k] = deepcopy(v))
            end
            m_old <= Setting(:model2para_regime, m2p)
        end
    end
    # The old forecast's own parameter regimes from its conditioning quarter on (model regimes >= m_old's
    # reg_forecast_start), wherever the new parameters have those parameter regimes. Under the forecast conventions they
    # depend on the forecast date (ss123: σ_exp_rm1-6 = 0, σ_cond on in the conditioning quarter; anticipated policy
    # shocks off after it); m_new's mapping placed them a quarter later, so with identical parameters out7 - out8 was not
    # 0 (8.6e-3 for ss123 Dec vs Oct 2026) and that setting change was booked as :param instead of :model (Other).
    if !isnothing(m_old_mod2par) && haskey(m_old.settings, :model2para_regime) && haskey(m_old.settings, :reg_forecast_start)
        m_old <= Setting(:model2para_regime, keep_forecast_mapping(get_setting(m_old, :model2para_regime), m_old_mod2par,
                                                                    m_old.parameters, get_setting(m_old, :reg_forecast_start)))
    end
    #= Old: assumed both models have the same parameters in the same order
    m_old.parameters = deepcopy(m_new.parameters)
    if haskey(m_new.settings, :model2para_regime)
        m_old <= Setting(:model2para_regime, deepcopy(get_setting(m_new, :model2para_regime)))
    end
    =#

    out7 = f(m_old, df_old, params_new_on_old, cond_old, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
             set_zlb_regime_vals = set_zlb_regime_vals_new)

#=m_old <= Setting(:model2para_regime, get_setting(m_new, :model2para_regime))

    out7 = f(m_old, df_old, params_new, cond_new, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_new, endogenous_zlb = endogenous_zlb_new,
             set_zlb_regime_vals = set_zlb_regime_vals_new)=#

    # Return to old parameters
    m_old.parameters = m_old_params
    if isnothing(m_old_mod2par)
        delete!(m_old.settings, :model2para_regime)
    else
        m_old <= Setting(:model2para_regime, m_old_mod2par)
    end

    # Old Forecast
    out8 = f(m_old, df_old, params_old, cond_old, outputs = [:forecast, :shockdec],
             enforce_zlb = enforce_zlb_old, endogenous_zlb = endogenous_zlb_old,
             set_zlb_regime_vals = set_zlb_regime_vals_old)

    # Initialize output dictionary
    decomp = Dict{Symbol, Array{Float64}}()
    # Decomposition
    for class in classes
        # out7 and out8 come from m_old. If the models have different variables in this class (e.g.
        # the old one also observes obs_avgshortinflation), put their rows on m_new's variables by
        # name (NaN where m_old lacks one) so they can be subtracted from the m_new outputs.
        vars_new = decomp_var_names(class, m_new_obs, m_new_pseudoobs, m_new)
        vars_old = decomp_var_names(class, m_old.observables, m_old.pseudo_observables, m_old)
        if vars_new != vars_old
            for out in (out7, out8), var in (:histforecast, :trend, :dettrend)
                key = Symbol(var, class)
                haskey(out, key) && (out[key] = align_rows(out[key], vars_old, vars_new))
            end
        end

        # All elements of out are of size Ny x Nh, where the second dimension
        # ranges from t = T+1:T+H
        forecastvar = Symbol(:histforecast, class) # Z s_{T+h} + D
        trendvar    = Symbol(:trend,        class) # Z D
        dettrendvar = Symbol(:dettrend,     class) # Z T^{T+h} s_0 + D
        shockdecvar = Symbol(:shockdec,     class) # Z \sum_{t=1}^{T+h} T^{T+h-t} R ϵ_t + D
        datavar     = Symbol(:data,         class) # Z \sum_{t=1}^{T-k} T^{T+h-t} R ϵ_t + D
        newsvar     = Symbol(:news,         class) # Z \sum_{t=T-k+1}^{T+h} T^{T+h-t} R ϵ_t + D

        # Minimum forecastvar indices
        min_ind = min(size(out2[forecastvar],1), size(out3[forecastvar],1))

        ## For shockdec, insert zeroes if shock in new model not in the old one
        #=if length(m_new.exogenous_shocks) > length(m_old.exogenous_shocks)
            old_shocks = zeros(size(out1[shockdecvar]))
            new_exog_keys = string.(keys(m_new.exogenous_shocks))
            old_exog_keys = string.(keys(m_old.exogenous_shocks))
            for i in 1:size(old_shocks, 3)
                indi = findfirst(x -> x == new_exog_keys[i], old_exog_keys)
                if !isnothing(indi)
                    old_shocks[:,:,i] = out4[shockdecvar][:,:,indi]
                end
            end
        else
            old_shocks = out4[shockdecvar]
        end


        # 1. AIT Changes
        policy_comp = out1[forecastvar] - out2[forecastvar]
        decomp[Symbol(:decomppolicyait, class)] = policy_comp

        # 2. Eqcond Changes
        eqcond_comp = out2[forecastvar] - out3[forecastvar]
        decomp[Symbol(:decomppolicyeqcond, class)] = eqcond_comp

        # 3. Latest quarter
        release_comp = out3[forecastvar] - out4[forecastvar]
        decomp[Symbol(:decomprelease, class)] = release_comp

        # 4. Conditional data revision
        cond_comp = out4[forecastvar] - out5[forecastvar]
        decomp[Symbol(:decompcond, class)] = cond_comp

        # 5. Historical data revision
        revise_comp = out5[forecastvar] - out6[forecastvar]
        decomp[Symbol(:decomprevise, class)] = revise_comp

        # 6. Other settings changes
        model_comp = out6[forecastvar] - out7[forecastvar]
        decomp[Symbol(:decompmodel, class)] = model_comp

        # 7. Parameter changes
        param_comp = out7[forecastvar] - out8[forecastvar]
        decomp[Symbol(:decompparam, class)] = param_comp

        shockdec_comp = out1[shockdecvar] - out8[shockdecvar] # Ny x Nh x Ne
        if shockdec_data_only
            decomp[Symbol(:decompshockdec, class)] = shockdec_comp
        else
            decomp[Symbol(:decompshockdec, class)] = out1[shockdecvar] - old_shocks ## Want full difference
        end

        dettrend_comp = out1[dettrendvar] - out8[dettrendvar]
        if shockdec_data_only
            decomp[Symbol(:decompdettrend, class)] = dettrend_comp
        else
            decomp[Symbol(:decompdettrend, class)] = out1[dettrendvar] - out4[dettrendvar]
        end
        # Get difference in trends
        if haskey(m_new.settings, :regime_dates) && haskey(m_new.settings, :n_regimes)
            # TODO adjust to handle forecasting the same regime (or more than 1 regime apart)
            trend_new = out1[trendvar][:, 1:end-1]
            trend_old = out8[trendvar]
            trend_comp = trend_new - trend_old
        else
            trend_new = get_trend_dates(Dict(1 => date_mainsample_start(m_new)), out1[trendvar],
                                        date_mainsample_start(m_new), size(out1[datavar],2),
                                        n_regs = 1)
            trend_old = get_trend_dates(Dict(1 => date_mainsample_start(m_new_olddf)), out4[trendvar],
                                        date_mainsample_start(m_new_olddf), size(out4[datavar],2),
                                        n_regs = 1)
            trend_comp = trend_new - trend_old
        end=#

        ## ~~ adjust some indices ~~
        if (length(m_new_shocks) != length(m_old.exogenous_shocks)) || (class == :pseudo ? length(m_old.pseudo_observables) != length(m_new_pseudoobs) : length(m_old.observables) != length(m_new_obs))

            old_shocks = zeros(size(out1[shockdecvar]))
            # Names in index order (the shockdec's third dimension and first dimension)
            new_exog_keys = string.(dict_names_by_index(m_new_shocks))
            old_exog_keys = string.(dict_names_by_index(m_old.exogenous_shocks))
            new_var_keys  = string.(vars_new)
            old_var_keys  = string.(vars_old)
            #= Old: assumed the dicts iterate in index order, and treated :states as :pseudo
            new_exog_keys = string.(keys(m_new_shocks))
            old_exog_keys = string.(keys(m_old.exogenous_shocks))
            new_var_keys  = class == :obs ? string.(keys(m_new_obs)) : string.(keys(m_new_pseudoobs))
            old_var_keys  = class == :obs ? string.(keys(m_old.observables)) : string.(keys(m_old.pseudo_observables))
            =#
            for i in 1:size(old_shocks, 3)
                indi = findfirst(x -> x == new_exog_keys[i], old_exog_keys)
                if !isnothing(indi)
                    # Size of one shock's slice of the new shockdec. Indexing out1 with the old model's
                    # shock index indi threw a BoundsError once indi exceeded the new shock count.
                    old_shock = zeros(size(out1[shockdecvar], 1), size(out1[shockdecvar], 2))
                    #= Old: old_shock = zeros(size(out1[shockdecvar][:,:,indi])) =#
                    for j in 1:length(new_var_keys)
                        indj = findfirst(x -> x == new_var_keys[j], old_var_keys)
                        if !isnothing(indj)
                           old_shock[j,:] = out8[shockdecvar][indj,:,indi]
                            #old_shock[j, :] = out8["out8"][shockdecvar][indj, :, indi]
                        end
                    end
                    old_shocks[:,:,i] = old_shock
                end
            end
        else
            old_shocks = out8[shockdecvar]
        end

        # 0.5 SPD Changes
        #bringing SPD back in as a category to see the impact on differences from using old vs new SPD values
        #if working with m1010 forecasts, you won't be able to compute this
        spd_comp = out1[forecastvar] - out1_5[forecastvar]
        decomp[Symbol(:decompspd, class)] = spd_comp

        # 1. Latest quarter
        #formerly, out1-out2 - use for m1010 decomps
        if gap_exists
            release_comp = out1_5[forecastvar] - out2[forecastvar]
            decomp[Symbol(:decomprelease, class)] = release_comp
        end #should not not compute release_comp for the no gap case

        # 3. Conditional data revision
        if gap_exists
            cond_comp = out2[forecastvar] - out3[forecastvar]
        else
            cond_comp = out1_5[forecastvar] - out3[forecastvar]
        end
        decomp[Symbol(:decompcond, class)] = cond_comp

        # 4. Historical data revision
        revise_comp = out3[forecastvar] - out4[forecastvar]
        decomp[Symbol(:decomprevise, class)] = revise_comp

        # 5. AIT Changes
        #commenting out, unless significant AIT model changes are made
        #policy_comp = out4[forecastvar] - out5[forecastvar]
        #decomp[Symbol(:decomppolicyait, class)] = policy_comp

        # 6. Eqcond Changes
        #commenting out, unless significant credibility / ZLB changes are made
       # eqcond_comp = out5[forecastvar] - out6[forecastvar]
       # decomp[Symbol(:decomppolicyeqcond, class)] = eqcond_comp

        # 7. Other settings changes (now includes AIT and eqcond changes)
        # model_comp = out6[forecastvar] - out7[forecastvar]
        model_comp = out4[forecastvar] - out7[forecastvar]
        decomp[Symbol(:decompmodel, class)] = model_comp

        # 8. Parameter changes
        param_comp = out7[forecastvar] - out8[forecastvar]
        decomp[Symbol(:decompparam, class)] = param_comp

        #9. Shock differences
        shockdec_comp = out1[shockdecvar] - old_shocks #out8[shockdecvar] # Ny x Nh x Ne
        decomp[Symbol(:decompshockdec, class)] = shockdec_comp


        #code used for decomps of m1010 ss18 vs new ss20
        #if class == :pseudo
        #     out8_temp = zeros(size(out1[dettrendvar],1), size(out1[dettrendvar],2))
        #     out8_temp[1:size(out1[dettrendvar],1), 1:size(out1[dettrendvar],2)] = out8[dettrendvar][1:size(out1[dettrendvar], 1),
        #                                                                                             1:size(out1[dettrendvar], 2)]
        #else
        #     out8_temp = zeros(size(out1[dettrendvar],1), size(out1[dettrendvar],2))
        #     out8_temp[1:size(out8[dettrendvar],1), 1:size(out8[dettrendvar],2)] = out8[dettrendvar]
        #end
        out8_temp = zeros(size(out1[dettrendvar],1), size(out1[dettrendvar],2))
        out8_temp[1:size(out8[dettrendvar],1), 1:size(out8[dettrendvar],2)] = out8[dettrendvar]

        dettrend_comp = out1[dettrendvar] - out8_temp#out8[dettrendvar]
        decomp[Symbol(:decompdettrend, class)] = dettrend_comp

        # Get difference in trends
        if haskey(m_new.settings, :regime_dates) && haskey(m_new.settings, :n_regimes)
           diff_size = DSGE.subtract_quarters(date_forecast_start(m_new), date_forecast_start(m_old))
           trend_new = out1[trendvar][:, 1:end-diff_size] #for when quarter changes between both months, subtract from end the
                                                          #number of quarters in between the new and old forecasts
           #trend_new = out1[trendvar][1:size(out8[trendvar])[1], 1:size(out8[trendvar])[2]]
            trend_old = out8[trendvar]

            #= debug output
            println(size(trend_new))
            println(size(trend_old))
            =#

            trend_comp = trend_new - trend_old
        else
            trend_new = get_trend_dates(Dict(1 => date_mainsample_start(m_new)), out1[trendvar],
                                        date_mainsample_start(m_new), size(out1[datavar],2),
                                        n_regs = 1)
            trend_old = get_trend_dates(Dict(1 => date_mainsample_start(m_new_olddf)), out4[trendvar],
                                        date_mainsample_start(m_new_olddf), size(out4[datavar],2),
                                        n_regs = 1)
            trend_comp = trend_new - trend_old
        end

        decomp[Symbol(:decomptrend, class)] = trend_comp

        total_decomp = out1[forecastvar] - out8[forecastvar] # typically what you want to use
        #was used for m1010
        #if class == :pseudo
        #     total_decomp = out1[forecastvar] - out8[forecastvar][1:size(out1[forecastvar])[1], 1:size(out1[forecastvar])[2]]
        #else
        #     total_decomp = out1[forecastvar] - out8[forecastvar]
        #end

        decomp[Symbol(:decomptotal, class)] = total_decomp
    end

        #=if shockdec_data_only
            decomp[Symbol(:decomptrend, class)] = trend_comp
        elseif haskey(m_old.settings, :regime_dates) && haskey(m_old.settings, :n_regimes)
            trend4 = get_trend_dates(get_setting(m_old, :regime_dates), out4[trendvar],
                                     date_mainsample_start(m_old), size(out4[datavar],2),
                                     n_regs = get_setting(m_old, :n_regimes))
            decomp[Symbol(:decomptrend, class)] = trend_new - trend4
        else
            trend4 = get_trend_dates(Dict(1 => date_mainsample_start(m_old)), out4[trendvar],
                                     date_mainsample_start(m_old), size(out4[datavar],2),
                                     n_regs = 1)
            decomp[Symbol(:decomptrend, class)] = trend_new - trend4
        end

        total_decomp = out1[forecastvar] - out8[forecastvar]
        decomp[Symbol(:decomptotal, class)] = total_decomp
        #check && @assert total_diff ≈ out1[forecastvar][1:min_ind,:] - out4[forecastvar][1:min_ind,:]
    end=#

    return decomp
end

"""
```
decomposition_periods(m_new, m_old, df_new, df_old, cond_new, cond_old)
```

Returns `T`, `k`, and `H`, where:

- New model has `T` periods of data
- Old model has `T-k` periods of data
- Old and new models both forecast up to `T+H`
"""
function decomposition_periods(m_new::M, m_old::M, df_new::DataFrame, df_old::DataFrame,
                               cond_new::Symbol, cond_old::Symbol) where M<:AbstractDSGEModel
    # Number of presample periods T0 must be the same
    T0 = n_presample_periods(m_new)
    @assert n_presample_periods(m_old) == T0

    # New model has T main-sample periods
    # Old model has T-k main-sample periods
    T = n_mainsample_periods(m_new)
    k = subtract_quarters(date_forecast_start(m_new), date_forecast_start(m_old))
    @assert k >= 0

    # Number of conditional periods T1 may differ
    T1_new = cond_new == :none ? 0 : n_conditional_periods(m_new)
    T1_old = cond_old == :none ? 0 : n_conditional_periods(m_old)

    # Check DataFrame sizes
    @assert size(df_new, 1) == T0 + T + T1_new
    @assert size(df_old, 1) == T0 + T - k + T1_old

    # Old model forecasts up to T+H
    H = subtract_quarters(date_forecast_end(m_old), date_mainsample_end(m_new))

    return T, k, H
end

"""
```
decomposition_forecast(m, df, params, cond_type, keep_startdate, keep_enddate, shockdec_splitdate;
    outputs = [:forecast, :shockdec], check = false)
```

Equivalent of `forecast_one_draw` for forecast decomposition. `keep_startdate =
date_forecast_start(m_new)` corresponds to time T+1, `keep_enddate =
date_forecast_end(m_old)` to time T+H, and `shockdec_splitdate =
date_mainsample_end(m_old)` to time T-k.

Returns `out::Dict{Symbol, Array{Float64}}`, which has keys determined as follows:

- If `:forecast in outputs` or `check = true`:
  - `:forecast<class>`

- If `:shockdec in outputs`:
  - `:trend<class>`
  - `:dettrend<class>`
  - `:data<class>`: like a shockdec, but only applying smoothed shocks up to `shockdec_splitdate`
  - `:news<class>`: like a shockdec, but only applying smoothed shocks after `shockdec_splitdate`
  """
  function decomposition_forecast(m::AbstractDSGEModel, df::DataFrame, params::Vector{Float64}, cond_type::Symbol,
                                  T::Int, k::Int, H::Int; apply_altpolicy::Bool = false,
                                  outputs::Vector{Symbol} = [:forecast, :shockdec], check::Bool = false,
                                  catch_smoother_lapack::Bool = false, enforce_zlb::Bool = false,
                                  endogenous_zlb::Bool = false, set_zlb_regime_vals::Function = identity)

      regime_switching = haskey(m.settings, :regime_switching) ? get_setting(m, :regime_switching) : false

      # Compute state space. :preprocessed_transitions is keyed without parameter values, so a memo
      # the caller's model filled at other parameters (e.g. in forecast_one) must not be reused
      DSGE.update!(m, params)
      if haskey(get_settings(m), :preprocessed_transitions)
          m <= Setting(:preprocessed_transitions, Dict())
      end
      system = compute_system(m; tvis = haskey(get_settings(m), :tvis_information_set))

      # Initialize output dictionary
      out = Dict{Symbol, Array{Float64}}()

      # Smooth and forecast
      histstates, histshocks, histpseudo, s_0 = smooth(m, df, system, cond_type = cond_type, draw_states = false,
                                                       catch_smoother_lapack = catch_smoother_lapack)

      if :forecast in outputs || check
          s_T = histstates[:, end]

          if endogenous_zlb
              forecaststates, forecastobs, forecastpseudo, forecastshocks =
              forecast(m, system, s_T, cond_type = cond_type, enforce_zlb = false, draw_shocks = false)

              _, forecastobs, forecastpseudo, histstates, histshocks, histpseudo, s_0 =
              forecast(m, s_T, forecaststates, forecastobs, forecastpseudo, forecastshocks;
                       cond_type = cond_type, rerun_smoother = true, draw_states = false, df = df,
                       histstates = histstates, histshocks = histshocks, histpseudo = histpseudo,
                       initial_states = s_0, set_zlb_regime_vals = set_zlb_regime_vals)

              system = compute_system(m, tvis = haskey(get_settings(m), :tvis_information_set))
          else
              _, forecastobs, forecastpseudo, _ =
              forecast(m, system, s_T, cond_type = cond_type, enforce_zlb = enforce_zlb, draw_shocks = false)
          end
      end

      if regime_switching
          # Get regime indices. Just want histobs, so no need to handle ZLB regime switch
          start_date = max(date_mainsample_start(m), df[1, :date])
          end_date   = cond_type == :none ? prev_quarter(date_forecast_start(m)) : date_conditional_end(m)
          regime_inds = regime_indices(m, start_date, end_date)
          if regime_inds[1][1] < 1
              regime_inds[1] = 1:regime_inds[1][end]
          end
          cutoff = findfirst([inds[end] > T + H for inds in regime_inds])
          if !isnothing(cutoff)
              regime_inds = regime_inds[1:cutoff]
              regime_inds[end] = regime_inds[end][1]:(T + H)
          end

          # Calculate history
          histobs = zeros(n_observables(m), size(histstates,2))
          for (reg_num, reg_ind) in enumerate(regime_inds)
              histobs[:, reg_ind] = system[reg_num, :ZZ] * histstates[:, reg_ind] .+ system[reg_num, :DD]
          end
      else
          histobs = system[:ZZ] * histstates .+ system[:DD]
      end

      if :forecast in outputs || check
          out[:histforecastobs]    = hcat(histobs,    forecastobs)[:, 1:T+H]
          out[:histforecastpseudo] = hcat(histpseudo, forecastpseudo)[:, 1:T+H]
      end

      # Compute trend, dettrend, and shockdecs
      if :shockdec in outputs
          nstates = n_states_augmented(m)
          nshocks = n_shocks_exogenous(m)

          data_shocks           = zeros(nshocks, T+H)
          data_shocks[:, 1:T-k] = histshocks[:, 1:T-k]
          Tstar                 = size(histshocks, 2) # either T or T+1
          news_shocks           = zeros(nshocks, T+H)
          system0               = zero_system_constants(system)

          if regime_switching
              start_index = 1
              # Calculate trends
              if haskey(get_settings(m), :time_varying_trends) ? get_setting(m, :time_varying_trends) : false
                  _, out[:trendobs], out[:trendpseudo] = trends(m, system, start_date, end_date, cond_type; start_index = start_index)
                  #_, out[:trendobs], out[:trendpseudo] = trends(m, system, start_date, end_date, cond_type)
              else
                  _, out[:trendobs], out[:trendpseudo] = trends(system)
              end

              # Calculate deterministic trends
              _, out[:dettrendobs], out[:dettrendpseudo] = deterministic_trends(m, system, s_0, T+H, 1, T+H,
                                                                                regime_inds, cond_type)

              # Applying all shocks
              _, out[:shockdecobs], out[:shockdecpseudo] =
              shock_decompositions(m, system, forecast_horizons(m; cond_type = cond_type),
                                   histshocks, 1, T + H, regime_inds, cond_type)

              # Applying ϵ_{1:T-k} and ϵ_{T-k+1:end}
              m2 = deepcopy(m)
              m2 <= Setting(:reg_forecast_start, 1)
              m2 <= Setting(:date_forecast_start, get_setting(m2, :date_mainsample_start))
              m2 <= Setting(:n_hist_regimes, 0)
              m2 <= Setting(:n_fcast_regimes, get_setting(m2, :n_regimes))
              m2 <= Setting(:reg_post_conditional_end, 1)

              _, out[:dataobs], out[:datapseudo], _ = forecast(m2, system0, zeros(nstates), data_shocks;
                                                               cond_type = :none)

              news_shocks[:, T-k+1:Tstar] = histshocks[:, T-k+1:Tstar]
              _, out[:newsobs], out[:newspseudo], _ = forecast(m2, system0, zeros(nstates), news_shocks;
                                                               cond_type = :none)
          else
              # Calculate trends
              _, out[:trendobs], out[:trendpseudo] = trends(system)

              # Calculate deterministic trends
              _, out[:dettrendobs], out[:dettrendpseudo] = deterministic_trends(system, s_0, T+H, 1, T+H)

              # Applying all shocks
              _, out[:shockdecobs], out[:shockdecpseudo] =
              shock_decompositions(system, forecast_horizons(m), histshocks, 1, T+H)

              # Applying ϵ_{1:T-k} and ϵ_{T-k+1:end}
              _, out[:dataobs], out[:datapseudo], _ = forecast(system0, zeros(nstates), data_shocks)

              news_shocks[:, T-k+1:Tstar] = histshocks[:, T-k+1:Tstar]
              _, out[:newsobs], out[:newspseudo], _ = forecast(system0, zeros(nstates), news_shocks)
          end
      end

      # Return
      return out
  end
