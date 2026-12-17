using Nullables, JLD2, FileIO, DataFrames, Dates, Statistics, Plots
path = dirname(@__FILE__)

# Linear annualization of shock decompositions (linear_annualized_shockdec_mbs,
# plot_shock_decomposition(...; linear_annualize = true), reverse_transform(...; linear_annualize = true)).
# AnSchorfheide: obs_gdp is per-capita log growth (loggrowthtopct_annualized_percapita), obs_cpi log growth
# (loggrowthtopct_annualized), obs_nominalrate identity, pseudo π_t quartertoannual.

@testset "Linear annualization transforms" begin
    y   = [0.5 -0.25 1.0; 0.1 0.2 -0.3]
    pop = [0.002, 0.003, 0.0025]
    @test DSGE.loggrowthtopct_annualized_linear(y) == 4 .* y
    @test DSGE.loggrowthtopct_annualized_percapita_linear(y, pop) ≈ 4 .* (y .+ 100 .* pop')
    @test DSGE.loggrowthtopct_annualized_percapita_linear(vec(y[1, :]), pop) ≈ 4 .* (vec(y[1, :]) .+ 100 .* pop)
    @test DSGE.get_linear_transform(DSGE.loggrowthtopct_annualized_percapita) == DSGE.loggrowthtopct_annualized_percapita_linear
    @test DSGE.get_linear_transform(DSGE.loggrowthtopct_annualized) == DSGE.loggrowthtopct_annualized_linear
    for t in (DSGE.quartertoannual, identity, DSGE.logleveltopct_annualized_percapita, DSGE.loggrowthtopct_4q)
        @test DSGE.get_linear_transform(t) == t
    end
    @test DSGE.get_nopop_transform(DSGE.loggrowthtopct_annualized_percapita_linear) == DSGE.loggrowthtopct_annualized_linear
    # the dispatcher accepts them
    @test reverse_transform(y, DSGE.loggrowthtopct_annualized_percapita_linear; pop_growth = pop) ≈ 4 .* (y .+ 100 .* pop')
    @test reverse_transform(y, DSGE.loggrowthtopct_annualized_linear) == 4 .* y
    # additive, unlike the compounding version
    @test DSGE.loggrowthtopct_annualized_linear(y[1:1, :] .+ y[2:2, :]) ≈
        DSGE.loggrowthtopct_annualized_linear(y[1:1, :]) .+ DSGE.loggrowthtopct_annualized_linear(y[2:2, :])
    @test maximum(abs.(DSGE.loggrowthtopct_annualized(y[1:1, :] .+ y[2:2, :]) .-
        (DSGE.loggrowthtopct_annualized(y[1:1, :]) .+ DSGE.loggrowthtopct_annualized(y[2:2, :])))) > 1e-3
end

m = DSGE.AnSchorfheide(testing = true)
m <= DSGE.Setting(:saveroot, mktempdir())
m <= DSGE.Setting(:date_forecast_start, quartertodate("2015-Q4"))
m <= DSGE.Setting(:date_conditional_end, quartertodate("2015-Q4"))
m <= DSGE.Setting(:forecast_uncertainty_override, Nullables.Nullable(false))
m <= DSGE.Setting(:use_population_forecast, true)
m <= DSGE.Setting(:forecast_block_size, 5)

estroot = normpath(joinpath(path, "..", "reference"))
overrides = forecast_input_file_overrides(m)
overrides[:mode] = joinpath(estroot, "optimize.h5")
overrides[:full] = joinpath(estroot, "metropolis_hastings.h5")

lin_output_vars = add_requisite_output_vars([:histpseudo, :histobs, :forecastpseudo, :forecastobs,
                                             :shockdecpseudo, :shockdecobs])

for input_type in (:mode, :full)
    forecast_one(m, input_type, :none, lin_output_vars, verbose = :none)
    compute_meansbands(m, input_type, :none, lin_output_vars; verbose = :none)
end

popd, popf = DSGE.load_population_growth(m, verbose = :none)

@testset "linear_annualized_shockdec_mbs ($input_type, $class)" for input_type in (:mode, :full), class in (:obs, :pseudo)
    vars  = collect(keys(class == :obs ? m.observables : m.pseudo_observables))
    mbs   = DSGE.linear_annualized_shockdec_mbs(m, input_type, :none, class, vars)
    saved = map(p -> read_mb(m, input_type, :none, Symbol(p, class)), [:shockdec, :trend, :dettrend, :hist, :forecast])
    @test length(mbs) == 5
    @test [get_product(mb) for mb in mbs] == [:shockdec, :trend, :dettrend, :hist, :forecast]
    shocks = collect(keys(m.exogenous_shocks))
    mbh = cat(mbs[4], mbs[5])
    mbh_saved = cat(saved[4], saved[5])
    for var in vars
        transform = class == :obs ? m.observable_mappings[var].rev_transform : m.pseudo_observable_mappings[var].rev_transform
        lin = DSGE.get_linear_transform(transform) != transform
        if !lin
            # already-linear / non-growth series: the saved means, unchanged
            for (mb, mbsv) in zip(mbs, saved), col in setdiff(propertynames(mb.means), [:date])
                (col == var || startswith(string(col), string(var, DSGE.DSGE_SHOCKDEC_DELIM))) || continue
                @test isequal(mb.means[!, col], mbsv.means[!, col])
            end
        else
            # the history mean = linear transform of the raw mean
            raw, _ = read_forecast_output(m, input_type, :none, Symbol(:hist, class), var)
            dates  = mbs[4].means[!, :date]
            pop    = DSGE.get_mb_population_series(:hist, popd, popf, dates)
            expect = transform == DSGE.loggrowthtopct_annualized_percapita ?
                4 .* (vec(mean(raw, dims = 1)) .+ 100 .* pop) : 4 .* vec(mean(raw, dims = 1))
            @test mbs[4].means[!, var] ≈ expect
            @test maximum(abs.(mbs[4].means[!, var] .- saved[4].means[!, var])) > 1e-6 # differs from compounding
        end

        # Additivity: Σ shockdec + dettrend + trend (linear means) = linear annualization of the draw-by-draw raw
        # sum, every shockdec date. (AnSchorfheide's observables have measurement error, which is in no shock,
        # so the raw sum is not the smoothed history; the check below against the line uses the forecast.)
        md    = DSGE.get_mb_metadata(m, input_type, :none, Symbol(:shockdec, class))
        sdts  = collect(keys(md[:date_inds]))
        rawS  = sum(read_forecast_output(m, input_type, :none, Symbol(:shockdec, class), var, Nullable(s))[1] for s in shocks)
        rawS  = rawS .+ read_forecast_output(m, input_type, :none, Symbol(:dettrend, class), var)[1]
        rawT, _ = read_forecast_output(m, input_type, :none, Symbol(:trend, class), var)
        tdts  = collect(keys(DSGE.get_mb_metadata(m, input_type, :none, Symbol(:trend, class))[:date_inds]))
        tcol  = Dict(d => j for (j, d) in enumerate(tdts))
        rawS  = rawS .+ rawT[:, [tcol[d] for d in sdts]]
        lt    = DSGE.get_linear_transform(transform)
        expect_total = vec(mean(reverse_transform(rawS, lt; pop_growth = DSGE.get_mb_population_series(:trend, popd, popf, sdts)), dims = 1))
        rowof(mb) = Dict(d => i for (i, d) in enumerate(mb.means[!, :date]))
        r1, r2, r3 = rowof(mbs[1]), rowof(mbs[2]), rowof(mbs[3])
        total = [sum(mbs[1].means[r1[d], Symbol(var, DSGE.DSGE_SHOCKDEC_DELIM, s)] for s in shocks) +
                 mbs[3].means[r3[d], var] + mbs[2].means[r2[d], var] for d in sdts]
        @test maximum(abs.(total .- expect_total)) < 1e-8

        # Bars add up to the line (forecast: no measurement error, no shocks drawn)
        grp = [ShockGroup("All", vcat(shocks, :dettrend), :black)]
        tbl = DSGE.prepare_means_table_shockdec(mbs[1], mbs[2], mbs[3], var; mb_hist = mbs[4], mb_forecast = mbs[5],
                                                detexify_shocks = false, groups = grp)
        fc  = tbl[!, :date] .>= date_forecast_start(m)
        @test any(fc)
        @test maximum(abs.(tbl[fc, :All] .- tbl[fc, :detrendedMean])) < 1e-8
        if lin && var == :obs_gdp
            # with the compounding (saved) means they do not
            tbl0 = DSGE.prepare_means_table_shockdec(saved[1], saved[2], saved[3], var; mb_hist = saved[4],
                                                     mb_forecast = saved[5], detexify_shocks = false, groups = grp)
            @test maximum(abs.(tbl0[fc, :All] .- tbl0[fc, :detrendedMean])) > 1e-4
        end
    end
    @test get(mbs[4].metadata, :linear_annualize, Symbol[]) ==
        [v for v in vars if DSGE.get_linear_transform(class == :obs ? m.observable_mappings[v].rev_transform :
                                                       m.pseudo_observable_mappings[v].rev_transform) !=
                                    (class == :obs ? m.observable_mappings[v].rev_transform :
                                     m.pseudo_observable_mappings[v].rev_transform)]
end

@testset "reverse_transform(m, df, class; linear_annualize = true)" begin
    dates = DSGE.quarter_range(quartertodate("2010-Q1"), quartertodate("2015-Q4"))
    df = DataFrame(date = dates, obs_gdp = fill(0.5, length(dates)), obs_cpi = fill(0.6, length(dates)),
                   obs_nominalrate = fill(1.0, length(dates)))
    pop = Float64.(DSGE.get_population_series(:population_growth, popd, popf, dates[1], dates[end]))
    lin = reverse_transform(m, df, :obs; linear_annualize = true, verbose = :none)
    cmp = reverse_transform(m, df, :obs; verbose = :none)
    @test lin[!, :obs_gdp] ≈ 4 .* (0.5 .+ 100 .* pop)
    @test lin[!, :obs_cpi] ≈ fill(2.4, length(dates))
    @test lin[!, :obs_nominalrate] == cmp[!, :obs_nominalrate]
    @test cmp[!, :obs_gdp] ≈ 100 .* (exp.(0.005 .+ pop) .^ 4 .- 1)
end

@testset "plot_shock_decomposition(...; linear_annualize = true)" begin
    for input_type in (:mode, :full)
        p = plot_shock_decomposition(m, :obs_gdp, :obs, input_type, :none; linear_annualize = true, plotroot = "")
        @test p isa Plots.Plot
        p0 = plot_shock_decomposition(m, :obs_gdp, :obs, input_type, :none; plotroot = "")
        @test p0 isa Plots.Plot
    end
    @test_throws ErrorException plot_shock_decomposition(m, :obs_gdp, :obs, :mode, :none; linear_annualize = true,
                                                         four_quarter_avg = true, plotroot = "")
end
