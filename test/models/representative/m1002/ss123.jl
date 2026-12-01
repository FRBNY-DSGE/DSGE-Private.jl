module TestSS123

using DSGE, ModelConstructors, Dates, Test

mk(ss) = Model1002(ss, custom_settings = [
    Setting(:date_forecast_start, Date(2026, 12, 31)),
    Setting(:date_conditional_end, Date(2026, 12, 31)),
])
const m121 = mk("ss121")
const m    = mk("ss123")
const mf   = mk("ss123f")

free_keys(x) = [p.key for p in x.parameters if !p.fixed]

@testset "ss123 is ss121 with the transitory TFP-growth shock switched off" begin
    @test m121[:σ_ztr].fixed == false
    @test m[:σ_ztr].fixed && m[:σ_ztr].value == 0.0
    @test m[:ρ_ztr].fixed && m[:ρ_ztr].value == 0.0
    # same parameters; σ_ztr is the only one that is free in ss121 and fixed in ss123
    @test [p.key for p in m.parameters] == [p.key for p in m121.parameters]
    @test setdiff(free_keys(m121), free_keys(m)) == [:σ_ztr]
    @test isempty(setdiff(free_keys(m), free_keys(m121)))
    # inherited from ss119 / ss121: TFP measurement error in levels with ρ fixed at 0.9 in the system
    @test get_setting(m, :tfp_me_level) == true
    @test get_setting(m, :tfp_me_rho_fixed) == 0.9
    @test haskey(m.keys, :κ_std_bcshocks)
end

@testset "ss123f fixes ρ_tfp at the system value" begin
    @test m[:ρ_tfp].fixed == false
    @test mf[:ρ_tfp].fixed && mf[:ρ_tfp].value == get_setting(mf, :tfp_me_rho_fixed) == 0.9
    @test setdiff(free_keys(m), free_keys(mf)) == [:ρ_tfp]
end

@testset "ss123f solves, and the z_tr shock has zero variance in every regime" begin
    sys = compute_system(mf)
    @test n_regimes(sys) == get_setting(mf, :n_regimes)
    i = mf.exogenous_shocks[:ztr_sh]
    @test all(sys[r, :QQ][i, i] == 0.0 for r in 1:n_regimes(sys))
end

end # module
