"""
```
flexible_ait_policy_change_regime(m::Model1002)
```

Index of the regime that starts on `:flexible_ait_policy_change_date` (2020:Q3). Throws an
`AssertionError` if no regime starts on that date.
"""
function flexible_ait_policy_change_regime(m::Model1002)
    regime_dates = get_setting(m, :regime_dates)
    change_date  = get_setting(m, :flexible_ait_policy_change_date)
    get(regime_dates, 4, nothing) == change_date && return 4
    for i in 1:get_setting(m, :n_regimes)
        regime_dates[i] == change_date && return i
    end
    @assert false "The setting :regime_dates does not contain the date 2020:Q3, which is required if the setting :flexible_ait_policy_change is true."
end

"""
```
regime_is_self_contained(m::Model1002, reg, information_set)
```

`eqcond` and `augment_states` read only the settings and the parameters (toggled to `reg`). With an
information set of regime `reg` alone, `measurement` replaces `TTTs`, `CCCs` and `memo` by empty
ones before any expectation is formed, so it uses regime `reg`'s matrices only.
See `?DSGE.insample_regime_count`.
"""
regime_is_self_contained(m::Model1002, reg::Int, information_set::UnitRange) =
    first(information_set) == last(information_set) == reg

"""
```
measurement(m::Model1002{T}, TTT::Matrix{T}, RRR::Matrix{T},
    CCC::Vector{T}; reg::Int = 1) where {T<:AbstractFloat}
```

Assign measurement equation

```
y_t = ZZ*s_t + DD + u_t
```

where

```
Var(ϵ_t) = QQ
Var(u_t) = EE
Cov(ϵ_t, u_t) = 0
```
"""
function measurement(m::Model1002{T},
                     TTT::Matrix{T},
                     RRR::Matrix{T},
                     CCC::Vector{T}; reg::Int = 1,
                     TTTs::Vector{<: AbstractMatrix{T}} = Matrix{T}[],
                     CCCs::Vector{<: AbstractVector{T}} = Vector{T}[],
                     information_set::UnitRange = reg:reg,
                     memo::Union{ForwardMultipleExpectationsMemo, Nothing} = nothing) where {T <: AbstractFloat}
    # For parsing model subspec to Int
    subspec_ind = isletter(subspec(m)[end]) ? length(subspec(m)) - 1 : length(subspec(m))

    endo     = m.endogenous_states
    endo_new = m.endogenous_states_augmented
    exo      = m.exogenous_shocks
    obs      = m.observables

    _n_observables = n_observables(m)
    _n_states = n_states_augmented(m)
    _n_shocks_exogenous = n_shocks_exogenous(m)

    ZZ = zeros(_n_observables, _n_states)
    DD = zeros(_n_observables)
    EE = zeros(_n_observables, _n_observables)
    QQ = zeros(_n_shocks_exogenous, _n_shocks_exogenous)

    for para in m.parameters
        if !isempty(para.regimes)
            #if length(para.regimes[:value]) > 1 #BP Change for old estimation model, change back
                if haskey(get_settings(m), :model2para_regime) && haskey(get_setting(m, :model2para_regime), para.key)
                    ModelConstructors.toggle_regime!(para, reg, get_setting(m, :model2para_regime)[para.key])
                else
                    ModelConstructors.toggle_regime!(para, reg)
                end
            #end
        end
    end

    # Set up for calculating k-periods ahead expectations and expected sums
    permanent_t = length(information_set[findfirst(x -> x == reg, information_set):end]) - 1 + reg
    if information_set[1] == information_set[end] # this condition is probably wrong
        # In this case, we do not need to pass the TTTs, CCCs in, so we redefine them as empty.
        # This step is also necessary to ensure the memo is properly used.
        TTTs = Matrix{T}[]
        CCCs = Vector{T}[]

        # for now, assume that in this case, we do not want to use the memo.
        # The complicating problem is that, in the historical regimes, we don't want to use the memo
        # (at least, not the one that is currently being automatically constructed).
        # But in the forecast regimes, we do want to use the memo if we ever reach a case where
        # the information set becomes myopic.
        memo = nothing
        # TODO: maybe instead of emptying TTTs, CCCs, we add
        # a step to recompute the memo since we will still likely be recalculating
        # products/powers of TTT multiple times that could be pre-computed.
    end
    use_fwd_exp_sum = haskey(get_settings(m), :use_forward_expected_sum_memo) && get_setting(m, :use_forward_expected_sum_memo)
    use_fwd_exp     = haskey(get_settings(m), :use_forward_expectations_memo) && get_setting(m, :use_forward_expectations_memo)

    flex_ait_2020Q3 = haskey(get_settings(m), :flexible_ait_policy_change) &&
        get_setting(m, :flexible_ait_policy_change)

    # With flexible_ait_policy_change: there is a regime-break in 2020:Q3, so before 2020:Q2,
    # the final regime should be considered to be the regime corresponding to 2020:Q2, namely for regimes
    # before 2020:Q3, the measurement equation should reflect the belief that the "permanent" regime is the
    # regime before 2020:Q3 starts.
    if flex_ait_2020Q3
        reg_2020Q3 = flexible_ait_policy_change_regime(m)
        permanent_t = reg < reg_2020Q3 ? reg_2020Q3 - 1 : permanent_t
    end

    # Remove integrated states (e.g. states w/unit roots)
    no_integ_inds = inds_states_no_integ_series(m)
    if ((haskey(get_settings(m), :add_altpolicy_pgap) && haskey(get_settings(m), :pgap_type)) ?
        (get_setting(m, :add_altpolicy_pgap) && get_setting(m, :pgap_type) == :ngdp) : false) ||
        (haskey(get_settings(m), :ait_Thalf) ? (exp(log(0.5) / get_setting(m, :ait_Thalf)) ≈ 0.) : false)
        no_integ_inds = setdiff(no_integ_inds, [m.endogenous_states[:pgap_t]])
    end
    if (haskey(get_settings(m), :gdp_Thalf) ? (exp(log(0.5) / get_setting(m, :gdp_Thalf)) ≈ 0.) : false)
        no_integ_inds = setdiff(no_integ_inds, [m.endogenous_states[:ygap_t]])
    end
    if haskey(get_settings(m), :ρ_rw) ? (get_setting(m, :ρ_rw) ≈ 1.) : false
        no_integ_inds = setdiff(no_integ_inds, [m.endogenous_states[:rw_t]])
    end
    if haskey(get_settings(m), :rw_ρ_smooth) ? (get_setting(m, :rw_ρ_smooth) ≈ 1.) : false
        no_integ_inds = setdiff(no_integ_inds, [m.endogenous_states[:Rref_t]])
    end
    integ_series = length(no_integ_inds) != n_states_augmented(m) # Are the series integrated?

    ## GDP growth - Quarterly!
    ZZ[obs[:obs_gdp], endo[:y_t]]          = 1.0
    ZZ[obs[:obs_gdp], endo_new[:y_t1]]     = -1.0
    ZZ[obs[:obs_gdp], endo[:z_t]]          = 1.0
    ZZ[obs[:obs_gdp], endo_new[:e_gdp_t]]  = 1.0
    ZZ[obs[:obs_gdp], endo_new[:e_gdp_t1]] = -m[:me_level]
    DD[obs[:obs_gdp]]                      = 100*(exp(m[:z_star])-1)

    if haskey(get_settings(m), :add_iid_cond_obs_gdp_meas_err) ?
        get_setting(m, :add_iid_cond_obs_gdp_meas_err) : false
        ZZ[obs[:obs_gdp], endo_new[:e_condgdp_t]] = 1.
    end

    ## GDI growth- Quarterly!
    ZZ[obs[:obs_gdi], endo[:y_t]]          = m[:γ_gdi]
    ZZ[obs[:obs_gdi], endo_new[:y_t1]]     = -m[:γ_gdi]
    ZZ[obs[:obs_gdi], endo[:z_t]]          = m[:γ_gdi]
    ZZ[obs[:obs_gdi], endo_new[:e_gdi_t]]  = 1.0
    ZZ[obs[:obs_gdi], endo_new[:e_gdi_t1]] = -m[:me_level]
    DD[obs[:obs_gdi]]                      = 100*(exp(m[:z_star])-1) + m[:δ_gdi]

    ## Hours growth
    ZZ[obs[:obs_hours], endo[:L_t]] = 1.0
    DD[obs[:obs_hours]]             = m[:Lmean]

    ## Labor Share/real wage growth
    if subspec(m) in ["ss16", "ss17"]
        # log(labor_share) = log(wage) + log(hours) - log(GDP)
        ZZ[obs[:obs_laborshare], endo[:w_t]] = 1.
        ZZ[obs[:obs_laborshare], endo[:L_t]] = 1.
        DD[obs[:obs_laborshare]] = 100. * log(m[:wstar] * m[:Lstar] / m[:ystar])
        ZZ[obs[:obs_laborshare], endo[:y_t]] = -1.
    else
        ZZ[obs[:obs_wages], endo[:w_t]]      = 1.0
        ZZ[obs[:obs_wages], endo_new[:w_t1]] = -1.0
        ZZ[obs[:obs_wages], endo[:z_t]]      = 1.0
        DD[obs[:obs_wages]]                  = 100*(exp(m[:z_star])-1)
    end

    ## Inflation (GDP Deflator)
    ZZ[obs[:obs_gdpdeflator], endo[:π_t]]            = m[:Γ_gdpdef]
    ZZ[obs[:obs_gdpdeflator], endo_new[:e_gdpdef_t]] = 1.0
    #= if parse(Int,SubString(subspec(m),3,subspec_ind)) >= 87 && subspec(m) ∉ ["ss205","ss206", "ss207"] =# # ss207 re-adds inflation meas error (e_meas_π)
    if parse(Int,SubString(subspec(m),3,subspec_ind)) >= 87 && subspec(m) ∉ ["ss205", "ss206"]
        ZZ[obs[:obs_gdpdeflator], endo_new[:e_meas_π_t]]  = 1.0
        ZZ[obs[:obs_gdpdeflator], endo_new[:e_meas_π_t1]] = subspec(m) == "ss99" ? -m[:meas_π1] : -1.0
    end
    DD[obs[:obs_gdpdeflator]]                        = 100*(m[:π_star]-1) + m[:δ_gdpdef]

    ## Inflation (Core PCE)
    ZZ[obs[:obs_corepce], endo[:π_t]]             = 1.0
    ZZ[obs[:obs_corepce], endo_new[:e_corepce_t]] = 1.0
    #= if parse(Int,SubString(subspec(m),3,subspec_ind)) >= 87 && subspec(m) ∉ ["ss205", "ss206", "ss207"] =# # ss207 re-adds inflation meas error (e_meas_π)
    if parse(Int,SubString(subspec(m),3,subspec_ind)) >= 87 && subspec(m) ∉ ["ss205", "ss206"]
        ZZ[obs[:obs_corepce], endo_new[:e_meas_π_t]]  = 1.0
        ZZ[obs[:obs_corepce], endo_new[:e_meas_π_t1]] = subspec(m) == "ss99" ? -m[:meas_π1] : -1.0
    end
    DD[obs[:obs_corepce]]                         = 100*(m[:π_star]-1)

    if haskey(get_settings(m), :add_iid_cond_obs_corepce_meas_err) ?
        get_setting(m, :add_iid_cond_obs_corepce_meas_err) : false
        ZZ[obs[:obs_corepce], endo_new[:e_condcorepce_t]] = 1.
    end

    ## Nominal interest rate
    ZZ[obs[:obs_nominalrate], endo[:R_t]] = 1.0
    DD[obs[:obs_nominalrate]]             = m[:Rstarn]

    ## Consumption Growth
    ZZ[obs[:obs_consumption], endo[:c_t]]      = 1.0
    ZZ[obs[:obs_consumption], endo_new[:c_t1]] = -1.0
    ZZ[obs[:obs_consumption], endo[:z_t]]      = 1.0
    DD[obs[:obs_consumption]]                  = 100*(exp(m[:z_star])-1)

    ## Investment Growth
    ZZ[obs[:obs_investment], endo[:i_t]]      = 1.0
    ZZ[obs[:obs_investment], endo_new[:i_t1]] = -1.0
    ZZ[obs[:obs_investment], endo[:z_t]]      = 1.0
    DD[obs[:obs_investment]]                  = 100*(exp(m[:z_star])-1)

    ## Spreads
    ZZ[obs[:obs_spread], endo[:ERktil_t]] = 1.0
    ZZ[obs[:obs_spread], endo[:R_t]]       = -1.0
DD[obs[:obs_spread]]                   = 100*log(m[:spr])


    ## 10 yrs infl exp
    TTT10, CCC10 = k_periods_ahead_expected_sums(TTT, CCC, TTTs, CCCs, reg, 40, permanent_t;
                                                 integ_series = integ_series,
                                                 memo = use_fwd_exp_sum ? memo : nothing)
    TTT10        = TTT10 ./ 40. # divide by 40 to average across 10 years
    CCC10        = CCC10 ./ 40.
    ZZ[obs[:obs_longinflation], :] = view(TTT10, endo[:π_t], :)
    # ZZ[obs[:obs_longinflation], :] = TTT10[endo[:π_t], :]
    DD[obs[:obs_longinflation]]    = 100*(m[:π_star]-1) + CCC10[endo[:π_t]]

    ## Long Rate
    # ZZ_long_rate = ZZ[obs[:obs_nominalrate], :]'
    # ZZ[obs[:obs_longrate], :]                 = ZZ_long_rate * TTT10 # TODO: this is slightly inefficient, do what we do with long inflation
    ZZ[obs[:obs_longrate], :]                 =  view(TTT10, endo[:R_t], :) # TODO: this is slightly inefficient, do what we do with long inflation
    ZZ[obs[:obs_longrate], endo_new[:e_lr_t]] = 1.0
    DD[obs[:obs_longrate]]                    = m[:Rstarn] + CCC10[endo[:R_t]]
# DD[obs[:obs_longrate]]                    = m[:Rstarn] + ZZ_long_rate * CCC10

if subspec(m) ∈ ["ss22", "ss23"]
    # Add one year yield
    TTT1, CCC1 = k_periods_ahead_expected_sums(TTT, CCC, TTTs, CCCs, reg, 4, permanent_t;
                                               integ_series = integ_series,
                                               memo = use_fwd_exp_sum ? memo : nothing)
    TTT1 = TTT1 ./ 4.
    CCC1 = CCC1 ./ 4.

    ZZ[obs[:obs_oneyear], :] = view(TTT1, endo[:R_t], :)
    DD[obs[:obs_oneyear]] = m[:Rstarn] + CCC1[endo[:R_t]]

    # Add two year yield
    TTT2, CCC2 = k_periods_ahead_expected_sums(TTT, CCC, TTTs, CCCs, reg, 8, permanent_t;
                                               integ_series = integ_series,
                                               memo = use_fwd_exp_sum ? memo : nothing)
    TTT2 = TTT2 ./ 8.
    CCC2 = CCC2 ./ 8.

    ZZ[obs[:obs_twoyear], :] = view(TTT2, endo[:R_t], :)
    DD[obs[:obs_twoyear]] = m[:Rstarn] + CCC2[endo[:R_t]]

    # Add three year yield
    TTT3, CCC3 = k_periods_ahead_expected_sums(TTT, CCC, TTTs, CCCs, reg, 12, permanent_t;
                                               integ_series = integ_series,
                                               memo = use_fwd_exp_sum ? memo : nothing)
    TTT3 = TTT3 ./ 12.
    CCC3 = CCC3 ./ 12.

    ZZ[obs[:obs_threeyear], :] = view(TTT3, endo[:R_t], :)
    DD[obs[:obs_threeyear]] = m[:Rstarn] + CCC3[endo[:R_t]]

end



###### Short run inflation expectations ################


#agent's views
#=
TTT1Econo_1, CCC1Econo_1 = k_periods_ahead_expected_sums(TTT, CCC, TTTs, CCCs, reg, 2, permanent_t;
                                                           integ_series = integ_series,
                                                         memo = use_fwd_exp_sum ? memo : nothing)
=#
#Econometrician's views

#= (2025Q2)
TTT1Econo, CCC1Econo = k_periods_ahead_expected_sums(TTT, CCC, TTTs, CCCs, reg, 2, length(TTTs);
                                                           integ_series = integ_series,
                                                         memo = use_fwd_exp_sum ? memo : nothing)

T_sum = TTT1Econo #TTT^2 + TTT
C_sum = CCC1Econo #(TTT * CCC) + 2 * CCC


TTT1_f = view(T_sum, endo[:π_t], :)
CCC1_f = C_sum[endo[:π_t]]
=#

#Implementation
#=
if haskey(get_settings(m), :add_shortinfl) && get_setting(m, :add_shortinfl)
    ZZ[obs[:obs_shortinflation], endo[:π_t1]] = 1
    ZZ[obs[:obs_shortinflation], endo[:π_t]] =  1
    ZZ[obs[:obs_shortinflation], :] .+= TTT1_f

    DD[obs[:obs_shortinflation]] =  CCC1_f + (4 * 100*(m[:π_star]-1))

end


# Implementation
# obs_avgshortinflation matches the SPF COREPCEAVG series, defined (see observables.jl) as
# the average over the rolling 4-quarter window {t-1, t, t+1, t+2}, i.e. "-1, 0, +1, +2
# periods ahead" anchored on the data quarter t = reg. π_t1 (t-1) and π_t (t) are the
# realized quarters; t+1 and t+2 come from the k=2 expected sum (TTT1Econo computed above
# with k=2). This window is rolling, NOT a calendar year -- do not re-anchor it to a fixed
# year (that is what broke the 2026Q1 attempt in 21f6b4a2d: it summed t+1..t+4 via k=4 and
# dropped the t-1, t realized quarters).
if haskey(get_settings(m), :add_avgshortinfl) && get_setting(m, :add_avgshortinfl)
    ZZ[obs[:obs_avgshortinflation], endo[:π_t1]] = 0.25
    ZZ[obs[:obs_avgshortinflation], endo[:π_t]] =  0.25
    ZZ[obs[:obs_avgshortinflation], :] .+= TTT1_f ./ 4
    DD[obs[:obs_avgshortinflation]] = (CCC1_f ./ 4) + 100*(m[:π_star]-1)
end
=#


# Implementation
# obs_avgshortinflation is SPF COREPCEAVG/4, with COREPCEAVG = mean(COREPCE1..COREPCE4), where
# COREPCE1 is the t-1 quarter (it equals the previous survey's COREPCE2). So the window is the
# rolling {t-1, t, t+1, t+2}: π_t1 and π_t realized, t+1 and t+2 from the k=2 expected sum.
# This replaces the "Implementation (2025Q3)" calendar-year window {t-2, t-1, t, t+1}, which
# was applied to every quarter of the series (2007Q1-2025Q3) and needed large corepce_sh /
# gdpdef_sh measurement errors to fit it.
# The series intentionally ends in 2025Q3 (no more AIT), so this only affects the history.
# Econometrician's view: the final regime (length(TTTs)) is the permanent one. This was hard-coded
# to 29, which is wrong once a forecast has more regimes than that. Without TTTs (one regime, or a
# single-regime information set) it isn't used.
TTT1Econo, CCC1Econo = k_periods_ahead_expected_sums(TTT, CCC, TTTs, CCCs, reg, 2, length(TTTs);
                                                           integ_series = integ_series,
                                                         memo = use_fwd_exp_sum ? memo : nothing)
T_sum = TTT1Econo
C_sum = CCC1Econo

TTT1_f = view(T_sum, endo[:π_t], :)
CCC1_f = C_sum[endo[:π_t]]

if haskey(get_settings(m), :add_avgshortinfl) && get_setting(m, :add_avgshortinfl)
    ZZ[obs[:obs_avgshortinflation], endo[:π_t1]] = 0.25
    ZZ[obs[:obs_avgshortinflation], endo[:π_t]] =  0.25
    ZZ[obs[:obs_avgshortinflation], :] .+= TTT1_f ./ 4
    DD[obs[:obs_avgshortinflation]] = (CCC1_f ./ 4) + 100*(m[:π_star]-1)
end



## TFP
if subspec(m) ∉ ["ss21", "ss23"]
    ZZ[obs[:obs_tfp], endo[:z_t]] = (1-m[:α])*m[:Iendoα] + 1*(1-m[:Iendoα])
    if subspec(m) in ["ss14", "ss15", "ss16", "ss18", "ss19"]
        ZZ[obs[:obs_tfp], endo_new[:e_tfp_t]]  = 1.0
        ZZ[obs[:obs_tfp], endo_new[:e_tfp_t1]] = -m[:me_level]
    else
        ZZ[obs[:obs_tfp], endo_new[:e_tfp_t]] = 1.0
    end
    if !(subspec(m) in ["ss15", "ss16"])
        ZZ[obs[:obs_tfp], endo[:u_t]]       = m[:α]/( (1-m[:α])*(1-m[:Iendoα]) + 1*m[:Iendoα] )
        ZZ[obs[:obs_tfp], endo_new[:u_t1]]  = -(m[:α]/( (1-m[:α])*(1-m[:Iendoα]) + 1*m[:Iendoα]) )
    end
end

    # ygap and pgap for Flexible AIT rule
    if (haskey(get_settings(m), :add_initialize_pgap_ygap_pseudoobs) ? get_setting(m, :add_initialize_pgap_ygap_pseudoobs) : false)
        ZZ[obs[:obs_pgap], endo[:pgap_t]] = 1.
        ZZ[obs[:obs_ygap], endo[:ygap_t]] = 1.
    end


######## First pass at short run inflation epectations: #########
#=
if false
    #Want to be in q4/q4: i.e. if I am in Q2, then I want inflation at period t-1, t, t+1, t+2.
    #If I am in Q3: [t-2, t-1, t, t+1]
    #If I am in Q4: [t-3, t-2, t-1, t]
    ZZ[obs[:obs_π1], :] =


end
=#

    ## Set up structural shocks covariance matrix
    QQ[exo[:g_sh], exo[:g_sh]]             = m[:σ_g]^2
    QQ[exo[:b_sh], exo[:b_sh]]             = m[:σ_b]^2
    QQ[exo[:μ_sh], exo[:μ_sh]]             = m[:σ_μ]^2
    QQ[exo[:ztil_sh], exo[:ztil_sh]]       = m[:σ_ztil]^2
    QQ[exo[:λ_f_sh], exo[:λ_f_sh]]         = m[:σ_λ_f]^2
QQ[exo[:λ_w_sh], exo[:λ_w_sh]]         = m[:σ_λ_w]^2
if (haskey(m.settings, :ait_shocks_equal_taylor) && get_setting(m, :ait_shocks_equal_taylor))
    reg_cutoff = (haskey(m.settings, :remove_rm_shocks) && reg <= get_setting(m, :remove_rm_shocks)) ? get_setting(m, :remove_rm_shocks) : get_setting(m, :ait_liftoff_regime)
    if reg < reg_cutoff
        QQ[exo[:rm_sh], exo[:rm_sh]]           = m[:σ_r_m]^2
    end
else
    QQ[exo[:rm_sh], exo[:rm_sh]]           = m[:σ_r_m]^2
end
# eqcond switches the policy shock off from :remove_rm_t_shocks on (Ψ[eq_rm, rm_sh] = 0); its variance
# has to be off from the same regime, or the shock stays live where the model has none
if haskey(m.settings, :remove_rm_t_shocks) && reg >= get_setting(m, :remove_rm_t_shocks)
    QQ[exo[:rm_sh], exo[:rm_sh]]           = 0.
end
    QQ[exo[:σ_ω_sh], exo[:σ_ω_sh]]         = m[:σ_σ_ω]^2
    QQ[exo[:μ_e_sh], exo[:μ_e_sh]]         = m[:σ_μ_e]^2
    QQ[exo[:γ_sh], exo[:γ_sh]]             = m[:σ_γ]^2
    QQ[exo[:π_star_sh], exo[:π_star_sh]]   = m[:σ_π_star]^2
    QQ[exo[:lr_sh], exo[:lr_sh]]           = m[:σ_lr]^2
    QQ[exo[:zp_sh], exo[:zp_sh]]           = m[:σ_z_p]^2
    QQ[exo[:tfp_sh], exo[:tfp_sh]]         = m[:σ_tfp]^2
    QQ[exo[:gdpdef_sh], exo[:gdpdef_sh]]   = m[:σ_gdpdef]^2
    QQ[exo[:corepce_sh], exo[:corepce_sh]] = m[:σ_corepce]^2
    QQ[exo[:gdp_sh], exo[:gdp_sh]]         = m[:σ_gdp]^2
    QQ[exo[:gdi_sh], exo[:gdi_sh]]         = m[:σ_gdi]^2

    if (parse(Int,SubString(subspec(m),3,subspec_ind)) >= 59 &&
        haskey(m.settings, :add_κ_covid) && get_setting(m, :add_κ_covid)) || subspec(m) ∈ ["ss206", "ss207"]
        QQ[exo[:ziid_sh], exo[:ziid_sh]]   = (m[:κ_covid] * m[:σ_ziid])^2
        QQ[exo[:biidc_sh], exo[:biidc_sh]] = (m[:κ_covid] * m[:σ_biidc])^2
        QQ[exo[:φ_sh], exo[:φ_sh]]         = (m[:κ_covid] * m[:σ_φ])^2
    elseif parse(Int,SubString(subspec(m),3,subspec_ind)) >= 59
        QQ[exo[:ziid_sh], exo[:ziid_sh]]   = m[:σ_ziid]^2
        QQ[exo[:biidc_sh], exo[:biidc_sh]] = m[:σ_biidc]^2
        QQ[exo[:φ_sh], exo[:φ_sh]]         = m[:σ_φ]^2
    end

#Messy, but not the end of the world. We overwrite the above entries in the QQ matrix where needed in these two subspecs.
if subspec(m) ∈ ["ss206", "ss207"]
    QQ[exo[:g_sh], exo[:g_sh]]             = (m[:κ_std_bcshocks] * m[:σ_g])^2
    QQ[exo[:b_sh], exo[:b_sh]]             = (m[:κ_std_bcshocks] * m[:σ_b])^2
    QQ[exo[:μ_sh], exo[:μ_sh]]             = (m[:κ_std_bcshocks] * m[:σ_μ])^2
    QQ[exo[:ztil_sh], exo[:ztil_sh]]       = (m[:κ_std_bcshocks] * m[:σ_ztil])^2
    QQ[exo[:λ_f_sh], exo[:λ_f_sh]]         = (m[:κ_std_bcshocks] * m[:σ_λ_f])^2
    QQ[exo[:λ_w_sh], exo[:λ_w_sh]]         = (m[:κ_std_bcshocks] * m[:σ_λ_w])^2
    QQ[exo[:σ_ω_sh], exo[:σ_ω_sh]]         = (m[:κ_std_bcshocks] * m[:σ_σ_ω])^2
    QQ[exo[:μ_e_sh], exo[:μ_e_sh]]         = (m[:κ_std_bcshocks] * m[:σ_μ_e])^2
    QQ[exo[:γ_sh], exo[:γ_sh]]             = (m[:κ_std_bcshocks] * m[:σ_γ])^2
    QQ[exo[:zp_sh], exo[:zp_sh]]           = (m[:κ_std_bcshocks] * m[:σ_z_p])^2
    if subspec(m) ∈ ["ss207"]
        QQ[exo[:π_star_sh], exo[:π_star_sh]]   = (m[:κ_std_bcshocks] * m[:σ_π_star])^2
        QQ[exo[:lr_sh], exo[:lr_sh]]           = (m[:κ_std_bcshocks] * m[:σ_lr])^2
        QQ[exo[:tfp_sh], exo[:tfp_sh]]         = (m[:κ_std_bcshocks] * m[:σ_tfp])^2
        QQ[exo[:gdpdef_sh], exo[:gdpdef_sh]]   = (m[:κ_std_bcshocks] * m[:σ_gdpdef])^2
        QQ[exo[:corepce_sh], exo[:corepce_sh]] = (m[:κ_std_bcshocks] * m[:σ_corepce])^2
        QQ[exo[:gdp_sh], exo[:gdp_sh]]         = (m[:κ_std_bcshocks] * m[:σ_gdp])^2
        QQ[exo[:gdi_sh], exo[:gdi_sh]]         = (m[:κ_std_bcshocks] * m[:σ_gdi])^2
        # σ_r_m was the only shock not scaled by κ_std_bcshocks. Only binds 2020Q1-Q3 (κ regime 2);
        # σ_r_m is 0 from 2022Q1 (expected_nominal_rates!) and anticipated σ_r_m1..6 are not scaled.
        QQ[exo[:rm_sh], exo[:rm_sh]]           = (m[:κ_std_bcshocks] * m[:σ_r_m])^2
    end


end

# ss115: one common κ for 8 standard shocks. ss115! maps their σ to parameter regime 1 in every model regime and
# κ_std_bcshocks to its regime 2 in 2020Q1-Q2 (model regimes 2-3; regime 1, fixed at 1.0, elsewhere), so
# QQ = (κ σ[1])^2 in 2020Q1-Q2 and σ[1]^2 (bitwise: 1.0 * σ) in every other regime. No Ψ scaling (eqcond).
if subspec(m) in ("ss115", "ss116", "ss117", "ss118", "ss118f")   # ss116 = ss115 + z_tr
    for (sh, σk) in ((:g_sh, :σ_g), (:b_sh, :σ_b), (:μ_sh, :σ_μ), (:λ_w_sh, :σ_λ_w), (:σ_ω_sh, :σ_σ_ω),
                     (:π_star_sh, :σ_π_star), (:tfp_sh, :σ_tfp), (:gdp_sh, :σ_gdp))
        QQ[exo[sh], exo[sh]] = (m[:κ_std_bcshocks] * m[σk])^2
    end
end
# ss116: the transitory TFP-growth shock; σ_ztr has a single regime, so the same (unscaled) value in every regime
if subspec(m) in ("ss116", "ss117", "ss118", "ss118f")   # ss117 = ss116 with σ_ztil = 0 (ss118(f): overwritten by 0 below)
    QQ[exo[:ztr_sh], exo[:ztr_sh]] = m[:σ_ztr]^2
end
# ss117: ss116 with the stationary-TFP (z_til) shock switched off, QQ[ztil_sh] = 0 in every model regime (this is
# the only place the ss117 likelihood can see σ_ztil: no κ / Ψ scaling of ztil_sh applies to ss115-ss117). σ_ztil
# and ρ_ztil stay free with their ss116 priors so the parameter vector is ss116's (dummy parameters in ss117:
# z_til_t ≡ 0, so they do not enter the likelihood; neither does η_gz, the ztil_sh loading in eq_g).
if subspec(m) in ("ss117", "ss118", "ss118f")
    QQ[exo[:ztil_sh], exo[:ztil_sh]] = 0.0
end
# ss118 / ss118f: ss117 with the transitory TFP-growth (z_tr) shock switched off too, QQ[ztr_sh] = 0 in every model
# regime (the only place σ_ztr enters: single regime, no κ / Ψ scaling). With ρ_ztil, η_gz and ρ_ztr replaced by
# fixed values in eqcond.jl, the ss118 likelihood is bitwise invariant to σ_ztil, ρ_ztil, η_gz and σ_ztr (dummy
# parameters in ss118, fixed at 0 in ss118f).
if subspec(m) in ("ss118", "ss118f")
    QQ[exo[:ztr_sh], exo[:ztr_sh]] = 0.0
end

    if subspec(m) in ["ss86", "ss88", "ss89", "ss90", "ss91", "ss92", "ss94", "ss95", "ss96"]
        QQ[exo[:λ_f_iid_sh], exo[:λ_f_iid_sh]] = m[:σ_λ_f_iid]^2
    end

    if (parse(Int,SubString(subspec(m),3,subspec_ind)) >= 87 &&
        haskey(m.settings, :add_κ_pce) && get_setting(m, :add_κ_pce)) || subspec(m) ∈ ["ss206"]
        if subspec(m) ∈ ["ss206"]
            QQ[exo[:corepce_sh], exo[:corepce_sh]] = (m[:κ_pce] * m[:σ_corepce])^2
        else
            QQ[exo[:meas_π_sh], exo[:meas_π_sh]]   = (m[:κ_pce] * m[:σ_meas_π])^2
        end

    #= elseif parse(Int,SubString(subspec(m),3,subspec_ind)) >= 87 && subspec(m) ∉ ["ss205", "ss206", "ss207"] =# # ss207 re-adds inflation meas error (e_meas_π)
    elseif parse(Int,SubString(subspec(m),3,subspec_ind)) >= 87 && subspec(m) ∉ ["ss205", "ss206"]
        QQ[exo[:meas_π_sh], exo[:meas_π_sh]]   = m[:σ_meas_π]^2
    end

if haskey(m.settings, :add_ait_rm) && get_setting(m, :add_ait_rm) && reg >= get_setting(m, :ait_liftoff_regime)
    if haskey(m.settings, :ait_shocks_equal_taylor) && get_setting(m, :ait_shocks_equal_taylor)
        QQ[exo[:rm_ait_sh], exo[:rm_ait_sh]] = m[:σ_r_m]^2
    else
        QQ[exo[:rm_ait_sh], exo[:rm_ait_sh]] = m[:σ_ait_rm]^2
    end
end

    if subspec(m) in ["ss67", "ss68", "ss69", "ss70", "ss71", "ss72", "ss73", "ss74", "ss75", "ss76", "ss77", "ss78", "ss80", "ss82", "ss83"]
        QQ[exo[:g_covid_sh], exo[:g_covid_sh]]   = m[:σ_g_covid]^2
        QQ[exo[:μ_covid_sh], exo[:μ_covid_sh]]   = m[:σ_μ_covid]^2
        QQ[exo[:λ_f_covid_sh], exo[:λ_f_covid_sh]]   = m[:σ_λ_f_covid]^2
        QQ[exo[:σ_ω_covid_sh], exo[:σ_ω_covid_sh]]   = m[:σ_σ_ω_covid]^2
        QQ[exo[:lr_covid_sh], exo[:lr_covid_sh]]   = m[:σ_lr_covid]^2
        QQ[exo[:tfp_covid_sh], exo[:tfp_covid_sh]]   = m[:σ_tfp_covid]^2
        QQ[exo[:gdp_covid_sh], exo[:gdp_covid_sh]]   = m[:σ_gdp_covid]^2
        QQ[exo[:gdi_covid_sh], exo[:gdi_covid_sh]]   = m[:σ_gdi_covid]^2
    end
    if subspec(m) in ["ss69", "ss70", "ss73", "ss74", "ss77", "ss78"]
        QQ[exo[:zp_covid_sh], exo[:zp_covid_sh]]   = m[:σ_z_p_covid]^2
    end

    if subspec(m) in ["ss62"] # TODO: add ss63
        ## Set up structural shocks covariance matrix
        QQ[exo[:g_sh], exo[:g_sh]]             *= m[:damp_standard_shocks]^2
        QQ[exo[:b_sh], exo[:b_sh]]             *= m[:damp_standard_shocks]^2
        QQ[exo[:μ_sh], exo[:μ_sh]]             *= m[:damp_standard_shocks]^2
        QQ[exo[:ztil_sh], exo[:ztil_sh]]       *= m[:damp_standard_shocks]^2
        QQ[exo[:λ_f_sh], exo[:λ_f_sh]]         *= m[:damp_standard_shocks]^2
        QQ[exo[:λ_w_sh], exo[:λ_w_sh]]         *= m[:damp_standard_shocks]^2
        QQ[exo[:rm_sh], exo[:rm_sh]]           *= m[:amplify_σ_r_m]^2
        QQ[exo[:σ_ω_sh], exo[:σ_ω_sh]]         *= m[:damp_standard_shocks]^2
        QQ[exo[:μ_e_sh], exo[:μ_e_sh]]         *= m[:damp_standard_shocks]^2
        QQ[exo[:γ_sh], exo[:γ_sh]]             *= m[:damp_standard_shocks]^2
        QQ[exo[:π_star_sh], exo[:π_star_sh]]   *= m[:damp_standard_shocks]^2
        QQ[exo[:lr_sh], exo[:lr_sh]]           *= m[:damp_standard_shocks]^2
        # QQ[exo[:zp_sh], exo[:zp_sh]]           = m[:σ_z_p]^2 # σ_z_p is handled on its own via regime-switching
        QQ[exo[:tfp_sh], exo[:tfp_sh]]         *= m[:damp_standard_shocks]^2
        QQ[exo[:gdpdef_sh], exo[:gdpdef_sh]]   *= m[:amplify_inflation_me]^2
        QQ[exo[:corepce_sh], exo[:corepce_sh]] *= m[:amplify_inflation_me]^2
        QQ[exo[:gdp_sh], exo[:gdp_sh]]         *= m[:damp_standard_shocks]^2
        QQ[exo[:gdi_sh], exo[:gdi_sh]]         *= m[:damp_standard_shocks]^2
    end

    # ygap and pgap shocks
    if (haskey(get_settings(m), :add_initialize_pgap_ygap_pseudoobs) ? get_setting(m, :add_initialize_pgap_ygap_pseudoobs) : false)
        QQ[exo[:pgap_sh], exo[:pgap_sh]] = m[:σ_pgap]^2
        QQ[exo[:ygap_sh], exo[:ygap_sh]] = m[:σ_ygap]^2
    end

    # measurement errors for "conditional" observations of GDP
    if haskey(get_settings(m), :add_iid_cond_obs_gdp_meas_err) ?
        get_setting(m, :add_iid_cond_obs_gdp_meas_err) : false
        QQ[exo[:condgdp_sh], exo[:condgdp_sh]] = m[:σ_condgdp] ^ 2
    end

    if haskey(get_settings(m), :add_iid_anticipated_obs_gdp_meas_err) ?
        get_setting(m, :add_iid_anticipated_obs_gdp_meas_err) : false
        QQ[exo[:gdpexp_sh], exo[:gdpexp_sh]] = m[:σ_gdpexp] ^ 2
    end

    # measurement errors for "conditional" observations of Core PCE
    if haskey(get_settings(m), :add_iid_cond_obs_corepce_meas_err) ?
        get_setting(m, :add_iid_cond_obs_corepce_meas_err) : false
        QQ[exo[:condcorepce_sh], exo[:condcorepce_sh]] = m[:σ_condcorepce] ^ 2
    end

# Automated addition of anticipated shocks to QQ

for (k, v) in get_setting(m, :antshocks)
    if subspec(m) ∈ ["ss207"] && haskey(DSGE.get_settings(m), :covid_ant_equal_contemp) &&  get_setting(m, :covid_ant_equal_contemp)
            #Note: If subspec is 207, set standard deviations of anticipated covid shocks to the contemporaneous.
            @assert k ∈ [:ziid, :biidc, :φ]
            for i = 1:v
                #= QQ[exo[Symbol(k, "_shl$i")], exo[Symbol(k, "_shl$i")]] = m[Symbol("σ_", k)]^2 =#
                # Match the contemporaneous std, which is κ_covid-scaled above
                QQ[exo[Symbol(k, "_shl$i")], exo[Symbol(k, "_shl$i")]] = (m[:κ_covid] * m[Symbol("σ_", k)])^2
            end
        else
            for i = 1:v
                QQ[exo[Symbol(k, "_shl$i")], exo[Symbol(k, "_shl$i")]] = m[Symbol("σ_", k, "$i")]^2
            end
        end
    end

if haskey(get_settings(m), :add_ant_markup_shocks_ind) && get_setting(m, :add_ant_markup_shocks_ind) > 0
    # With :ant_markup_σ_from_σ_λ_f (set by ss104), σ_λ_f$i only switches the shock on (> 0) or off (0)
    # in this regime, and the standard deviation is the estimated σ_λ_f of this regime
    σ_from_σ_λ_f = haskey(get_settings(m), :ant_markup_σ_from_σ_λ_f) && get_setting(m, :ant_markup_σ_from_σ_λ_f)
    for i in 1:get_setting(m, :add_ant_markup_shocks_ind)
        σ_ant = m[Symbol("σ_λ_f$(i)")].value
        if σ_from_σ_λ_f
            σ_ant = σ_ant > 0 ? m[:σ_λ_f].value : zero(σ_ant)
        end
        QQ[exo[Symbol("λ_f_ant_sh$(i)")], exo[Symbol("λ_f_ant_sh$(i)")]] = σ_ant^2
    end

end

    ## Anticipated observables
    use_current_regime = haskey(get_settings(m), :measurement_use_current_regime_matrices) ?
        get_setting(m, :measurement_use_current_regime_matrices) : true

# Anticipated monetary policy shocks
    finished_expffr = []
    if n_mon_anticipated_shocks(m) > 0
        TTT_accums, CCC_accums = one_to_k_periods_ahead_expectations(TTT, CCC, TTTs, CCCs, reg, n_mon_anticipated_shocks(m), permanent_t)
    end

    for i in 1:n_mon_anticipated_shocks(m)
        if subspec(m) ∉ ["ss22", "ss23"]
            ZZ[obs[Symbol("obs_nominalrate$i")], :] = view(TTT_accums[i], endo[:R_t], :)
            DD[obs[Symbol("obs_nominalrate$i")]]    = m[:Rstarn] + CCC_accums[i][endo[:R_t]]
        end
        if subspec(m) == "ss11"
            QQ[exo[Symbol("rm_shl$i")], exo[Symbol("rm_shl$i")]] = m[:σ_r_m]^2 / n_mon_anticipated_shocks(m)
        else
            if (haskey(m.settings, :ait_shocks_equal_taylor) && get_setting(m, :ait_shocks_equal_taylor))
                reg_cutoff = (haskey(m.settings, :remove_rm_shocks) && reg <= get_setting(m, :remove_rm_shocks)) ? get_setting(m, :remove_rm_shocks) : get_setting(m, :ait_liftoff_regime)
                if reg < reg_cutoff
                    QQ[exo[Symbol("rm_shl$i")], exo[Symbol("rm_shl$i")]] = m[Symbol("σ_r_m$i")]^2
                end
            else
                QQ[exo[Symbol("rm_shl$i")], exo[Symbol("rm_shl$i")]] = m[Symbol("σ_r_m$i")]^2
            end
        end


        # Expected FFR from SPD - here to minimize expectations computations
        if i in expected_ffr(m)
            append!(finished_expffr, i)

            ZZ[obs[Symbol("obs_exp_nominalrate$i")], :] = view(TTT_accums[i], endo[:R_t], :)
            ZZ[obs[Symbol("obs_exp_nominalrate$i")], endo_new[Symbol("e_exp_rm$i")]]  = 1.0
            DD[obs[Symbol("obs_exp_nominalrate$i")]]    = m[:Rstarn] + CCC_accums[i][endo[:R_t]]

            QQ[exo[Symbol("exp_rm_sh$i")], exo[Symbol("exp_rm_sh$i")]] = m[Symbol("σ_exp_rm$i")]^2
        end
    end

if haskey(m.settings, :add_ait_rm) && get_setting(m, :add_ait_rm)
    if haskey(m.settings, :ait_shocks_equal_taylor) && get_setting(m, :ait_shocks_equal_taylor)
        if reg >= get_setting(m, :ait_liftoff_regime)
            for i in mon_anticipated_ait_shocks(m)
                QQ[exo[Symbol("rm_ait_shl$i")], exo[Symbol("rm_ait_shl$i")]] = m[Symbol("σ_r_m$i")]^2
            end
        end
    else
        for i in mon_anticipated_ait_shocks(m)
            QQ[exo[Symbol("rm_ait_shl$i")], exo[Symbol("rm_ait_shl$i")]] = m[Symbol("σ_ait_r_m$i")]^2
        end
    end
end

    spd_left = sort(setdiff(expected_ffr(m), finished_expffr))
    for j in 1:length(spd_left)
        i = spd_left[j]
        if n_mon_anticipated_shocks(m) < 1 && j == 1
            expect_t = reg
            expect_k = i
        elseif j == 1
            T_last = TTT_accums[end]
            C_last = CCC_accums[end]
            expect_t = reg + n_mon_anticipated_shocks(m)
            expect_k = i - n_mon_anticipated_shocks(m)
        else
            T_last = TTT_accums[end]
            C_last = CCC_accums[end]
            expect_t = reg + spd_left[j-1]
            expect_k = i - spd_left[j-1]
        end

        TTT_accums[end], CCC_accums[end] = k_periods_ahead_expectations(TTT, CCC, TTTs, CCCs, expect_t, expect_k, permanent_t;
                                                            integ_series = integ_series,
                                                            memo = (isnothing(memo) || !use_fwd_exp) ? nothing :
                                                            ForwardExpectationsMemo(memo.time_varying_memo[min(reg + i, permanent_t, 17)],
                                                                                    memo.permanent_memo))


        if n_mon_anticipated_shocks(m) >= 1 || j > 1
            CCC_accums[end] = CCC_accums[end] .+ TTT_accums[end] * C_last
            TTT_accums[end] = TTT_accums[end] * T_last
        end

        ZZ[obs[Symbol("obs_exp_nominalrate$i")], :] = view(TTT_accums[end], endo[:R_t], :)
        ZZ[obs[Symbol("obs_exp_nominalrate$i")], endo_new[Symbol("e_exp_rm$i")]]  = 1.0
        DD[obs[Symbol("obs_exp_nominalrate$i")]]    = m[:Rstarn] + CCC_accums[end][endo[:R_t]]

        QQ[exo[Symbol("exp_rm_sh$i")], exo[Symbol("exp_rm_sh$i")]] = m[Symbol("σ_exp_rm$i")]^2
    end

    # Anticipated GDP growth
    if haskey(get_settings(m), :add_anticipated_obs_gdp)
        if get_setting(m, :add_anticipated_obs_gdp)
            ZZ_obs_gdp = ZZ[obs[:obs_gdp], :]'
            meas_err = haskey(get_settings(m), :meas_err_anticipated_obs_gdp) ?
                get_setting(m, :meas_err_anticipated_obs_gdp) : 0. # Ignore measurement error for anticipated GDP growth
            ZZ_obs_gdp[endo_new[:e_gdp_t]]  = meas_err
            ZZ_obs_gdp[endo_new[:e_gdp_t1]] = -meas_err * m[:me_level]

            for i = 1:get_setting(m, :n_anticipated_obs_gdp) ##TODO: Use earlier expectations results (not urgent b/c this is generally used with :n_anticipated_obs_gdp = 1)
                TTT_accum, CCC_accum = k_periods_ahead_expectations(TTT, CCC, TTTs, CCCs, reg, i, permanent_t;
                                                                    integ_series = integ_series,
                                                                    memo = (isnothing(memo) || !use_fwd_exp) ? nothing :
                                                                    ForwardExpectationsMemo(memo.time_varying_memo[min(reg + i, permanent_t, 17)],
                                                                                            memo.permanent_memo))
                ZZ[obs[Symbol("obs_gdp$i")], :] = ZZ_obs_gdp * TTT_accum
                DD[obs[Symbol("obs_gdp$i")]]    = 100. * (exp(m[:z_star]) - 1.) + ZZ_obs_gdp * CCC_accum
                if haskey(get_settings(m), :add_iid_anticipated_obs_gdp_meas_err) ?
                    get_setting(m, :add_iid_anticipated_obs_gdp_meas_err) : false
                    ZZ[obs[Symbol("obs_gdp$i")], endo_new[:e_gdpexp_t]] = 1.
                end
            end
        end
    end

    # Adjustment to DD because measurement equation assumes CCC is the zero vector
    if any(CCC .!= 0.)
        # Are we using the zero rate alternative policy or not?
        is_zero_rate_rule = (haskey(get_settings(m), :regime_eqcond_info) ?
                             (!isempty(get_setting(m, :regime_eqcond_info)) && get_setting(m, :replace_eqcond)) : false) ||
        alternative_policy(m).eqcond == zero_rate_eqcond

        # If we are using the zero rate rule, then we don't adjust DD. If we run the code block below,
        # then the zero rate rule will cause CCC to be nonzero in multiple places, leading to the
        # wrong steady state measurement vector DD.
        #
        # The current coding of is_zero_rate_rule assumes that, when using a zero_rate rule (perhaps with gensys2 and temp alt policies)
        # any regimes in which the zero rate rule does not apply also will not have to update DD to reflect nonzero CCC.
        # This is typically the case for m1002.
        #
        # Currently it looks like we modify CCC in augment_states to track expected inflation,
        # but it doesn't look like we use this variable anywhere anyway. So ignoring this code block is fine on that front.
        # However, all the observables and pseudo-observables were not thoroughly checked, so it is possible
        # that the measurement equation is flawed in some way given how this has been coded.
        if !is_zero_rate_rule
            DD += ZZ * ((UniformScaling(1) - TTT) \ CCC)
        end
    end

    for para in m.parameters
        if !isempty(para.regimes)
            ModelConstructors.toggle_regime!(para, 1)
        end
    end

    return Measurement(ZZ, DD, QQ, EE)
end
