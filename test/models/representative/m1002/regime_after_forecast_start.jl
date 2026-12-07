# A module, so globals of other test files run in the same session can't shadow names used here, and this file's can't leak out
module TestRegimeAfterForecastStart

using DSGE, ModelConstructors, Test, Dates, Random

# ss104!'s credibility block ends the regimes at 2026Q4, so before add_regime_after_forecast_start! a forecast starting in
# 2026Q4 or later had no regime after the forecast-start regime. Models as the production forecast builds them.
function build(ss, fcast_date; add = true)
    extra = add ? Setting[] : Setting[Setting(:add_regime_after_forecast_start, false)]
    Model1002(ss, custom_settings = vcat([Setting(:date_forecast_start, fcast_date),
                                          Setting(:date_conditional_end, fcast_date),
                                          Setting(:add_ant_markup_shocks_ind, 2),
                                          Setting(:fix_ant_markup_shocks_0, false)], extra))
end

const MATS = (:TTT, :RRR, :CCC, :ZZ, :DD, :QQ, :EE)
same_regime(s1, r1, s2, r2) = all(isequal(s1[r1, k], s2[r2, k]) for k in MATS)

eqentry(e) = (e.alternative_policy.key, copy(e.weights))

@testset "add_regime_after_forecast_start!: $ss, forecast start $fs" for ss in ("ss104", "ss114"),
    (fs, n_old) in ((Date(2026, 12, 31), 29), (Date(2027, 3, 31), 30))

    m_old = build(ss, fs; add = false)       # = the regimes of DSGE before the fix
    m     = build(ss, fs)
    n     = n_old + 1

    # Before: the forecast starts in the last regime
    @test get_setting(m_old, :n_regimes) == n_old
    @test get_setting(m_old, :reg_forecast_start) == n_old

    # A 2027Q1 start has a regime after the credibility path (2026Q4 = regime 29): it keeps the path's last policy
    # entry (it used to have none, i.e. the historical rule, and ss114! failed to build)
    ei_o = get_setting(m_old, :regime_eqcond_info)
    @test all(eqentry(ei_o[r]) == eqentry(ei_o[29]) for r in 30:n_old)

    # After: one more regime, the quarter after the forecast start
    @test get_setting(m, :n_regimes) == n
    @test get_setting(m, :reg_forecast_start) == n_old
    @test get_setting(m, :cur_model_regime) == n_old
    @test get_setting(m, :n_fcast_regimes) == 2
    rd, rd_old = get_setting(m, :regime_dates), get_setting(m_old, :regime_dates)
    @test all(rd[r] == rd_old[r] for r in 1:n_old)
    @test rd[n] == DSGE.iterate_quarters(fs, 1)

    # Regime n is an exact copy of regime n_old; regimes 1:n_old are unchanged
    m2p, m2p_old = get_setting(m, :model2para_regime), get_setting(m_old, :model2para_regime)
    @test keys(m2p) == keys(m2p_old)
    @test all(m2p[k][r] == m2p_old[k][r] for k in keys(m2p) for r in 1:n_old)
    @test all(m2p[k][n] == m2p[k][n_old] for k in keys(m2p))
    ei, ei_old = get_setting(m, :regime_eqcond_info), get_setting(m_old, :regime_eqcond_info)
    @test all(eqentry(ei[r]) == eqentry(ei_old[r]) for r in keys(ei_old))
    @test eqentry(ei[n]) == eqentry(ei[n_old])
    ti, ti_old = get_setting(m, :tvis_information_set), get_setting(m_old, :tvis_information_set)
    @test length(ti) == n
    @test all(ti[r] == (last(ti_old[r]) == n_old && first(ti_old[r]) < n_old ? (first(ti_old[r]):n) : ti_old[r]) for r in 1:n_old)
    @test ti[n] == n:n

    # The model2para_regime Dicts are no longer shared, so editing one parameter's map leaves the others alone
    @test allunique(objectid(d) for d in values(m2p))

    # Systems: regimes 1:n_old bitwise unchanged, regime n = regime n_old bitwise
    sys, sys_old = compute_system(m), compute_system(m_old)
    @test all(same_regime(sys, r, sys_old, r) for r in 1:n_old)
    @test same_regime(sys, n, sys, n_old)

    # Forecasts are bitwise unchanged (no shocks, and drawn shocks)
    Random.seed!(1130)
    z0 = randn(n_states_augmented(m))
    H  = forecast_horizons(m)
    for shocks in (zeros(n_shocks_exogenous(m), H), 0.1 .* randn(n_shocks_exogenous(m), H))
        out     = DSGE.forecast(m, sys, z0, shocks)
        out_old = DSGE.forecast(m_old, sys_old, z0, shocks)
        @test all(isequal(out[i], out_old[i]) for i in 1:3)   # states, obs, pseudo
    end

    # Idempotent: a second call adds nothing
    @test !add_regime_after_forecast_start!(m)
    @test get_setting(m, :n_regimes) == n
end

@testset "add_regime_after_forecast_start!: nothing to do when a regime follows the forecast start" begin
    for ss in ("ss104", "ss114")
        m, m_old = build(ss, Date(2026, 9, 30)), build(ss, Date(2026, 9, 30); add = false)
        @test get_setting(m, :n_regimes) == get_setting(m_old, :n_regimes) == 29
        @test get_setting(m, :reg_forecast_start) == 28
        @test get_setting(m, :model2para_regime) == get_setting(m_old, :model2para_regime)
    end
    # Models without regime switching are left alone
    m10 = Model1002("ss10")
    @test !add_regime_after_forecast_start!(m10)
end

end # module
