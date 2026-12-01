"""
`init_subspec!(m::Model1002)`

Initializes a model subspecification by overwriting parameters from
the original model object with new parameter objects. This function is
called from within the model constructor.
"""
function init_subspec!(m::Model1002)
    if subspec(m) == "ss2"
        return
    elseif subspec(m) == "ss8"
        return ss8!(m)
    elseif subspec(m) == "ss9"
        return ss9!(m)
    elseif subspec(m) == "ss10"
        return ss10!(m)
    elseif subspec(m) == "ss11"
        # Normalize s.t. sum of variances of anticipated shocks equals the
        # variance of the contemporaneous shock
        # See measurement equation
        return ss10!(m)
    elseif subspec(m) == "ss12"
        return ss12!(m)
    elseif subspec(m) == "ss13"
        return ss13!(m)
    elseif subspec(m) == "ss14"
        return ss14!(m)
    elseif subspec(m) == "ss15"
        return ss15!(m)
    elseif subspec(m) == "ss16"
        return ss16!(m)
    elseif subspec(m) == "ss17"
        return ss17!(m)
    elseif subspec(m) == "ss18"
        return ss18!(m)
    elseif subspec(m) == "ss19"
        return ss19!(m)
    elseif subspec(m) == "ss20"
        return ss20!(m)
    elseif subspec(m) == "ss21"
        return ss21!(m)
    elseif subspec(m) == "ss22"
        return ss22!(m)
    elseif subspec(m) == "ss23"
        return ss23!(m)
    elseif subspec(m) == "ss30"
        return ss30!(m)
    elseif subspec(m) == "ss51"
        return ss51!(m)
    elseif subspec(m) == "ss59"
        return ss59!(m)
    elseif subspec(m) == "ss60"
        return ss60!(m)
    elseif subspec(m) == "ss61"
        return ss61!(m)
    elseif subspec(m) == "ss62"
        return ss62!(m)
    elseif subspec(m) == "ss63"
        return ss63!(m)
    elseif subspec(m) == "ss64"
        return ss64!(m)
    elseif subspec(m) == "ss65"
        return ss65!(m)
    elseif subspec(m) == "ss66"
        return ss66!(m)
    elseif subspec(m) == "ss67"
        return ss67!(m)
    elseif subspec(m) == "ss68"
        return ss68!(m)
    elseif subspec(m) == "ss69"
        return ss69!(m)
    elseif subspec(m) == "ss70"
        return ss70!(m)
    elseif subspec(m) == "ss71"
        return ss71!(m)
    elseif subspec(m) == "ss72"
        return ss72!(m)
    elseif subspec(m) == "ss73"
        return ss73!(m)
    elseif subspec(m) == "ss74"
        return ss74!(m)
    elseif subspec(m) == "ss75"
        return ss75!(m)
    elseif subspec(m) == "ss76"
        return ss76!(m)
    elseif subspec(m) == "ss77"
        return ss77!(m)
    elseif subspec(m) == "ss78"
        return ss78!(m)
    elseif subspec(m) == "ss79"
        return ss79!(m)
    elseif subspec(m) == "ss80"
        return ss80!(m)
    elseif subspec(m) == "ss81"
        return ss81!(m)
    elseif subspec(m) == "ss82"
        return ss82!(m)
    elseif subspec(m) == "ss83"
        return ss83!(m)
    elseif subspec(m) == "ss84"
        return ss84!(m)
    elseif subspec(m) == "ss85"
        return ss85!(m)
    elseif subspec(m) == "ss86"
        return ss86!(m)
    elseif subspec(m) == "ss87"
        return ss87!(m)
    elseif subspec(m) == "ss88"
        return ss88!(m)
    elseif subspec(m) == "ss89"
        return ss89!(m)
    elseif subspec(m) == "ss90"
        return ss90!(m)
    elseif subspec(m) == "ss91"
        return ss91!(m)
    elseif subspec(m) == "ss92"
        return ss92!(m)
    elseif subspec(m) == "ss93"
        return ss93!(m)
    elseif subspec(m) == "ss94"
        return ss94!(m)
    elseif subspec(m) == "ss95"
        return ss95!(m)
    elseif subspec(m) == "ss96"
        return ss96!(m)
    elseif subspec(m) == "ss97"
        return ss97!(m)
    elseif subspec(m) == "ss98"
        return ss98!(m)
    elseif subspec(m) == "ss99"
        return ss99!(m)
    elseif subspec(m) == "ss100"
        return ss100!(m)
    elseif subspec(m) == "ss101"
        return ss101!(m)
    elseif subspec(m) == "ss102"
        return ss102!(m)
    elseif subspec(m) == "ss103"
        return ss103!(m)
    elseif subspec(m) == "ss104"
        return ss104!(m)
    elseif subspec(m) == "ss114"
        return ss114!(m)
    elseif subspec(m) == "ss115"
        return ss115!(m)
    elseif subspec(m) == "ss116"
        return ss116!(m)
    elseif subspec(m) == "ss123f"
        return ss123f!(m)
    elseif subspec(m) == "ss123"
        return ss123!(m)
    elseif subspec(m) == "ss121f"
        return ss121f!(m)
    elseif subspec(m) == "ss121"
        return ss121!(m)
    elseif subspec(m) == "ss119f"
        return ss119f!(m)
    elseif subspec(m) == "ss119"
        return ss119!(m)
    elseif subspec(m) == "ss110"
        return ss110!(m)
    elseif subspec(m) == "ss205"
        return ss205!(m)
    elseif subspec(m) == "ss206"
        return ss206!(m)
    elseif subspec(m) == "ss207"
        return ss207!(m)
    elseif subspec(m) == "ss305"
        return ss305!(m)
    elseif subspec(m) == "ss306"
        return ss306!(m)
    else
        error("This subspec is not defined.")
    end
end

"""
```
ss3!(m::Model1002)
```

"""
function ss3!(m::Model1002)
    ss10!(m)
       m <= parameter(:α, 0.1596, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Normal(0.30, 0.15), fixed=false,
                   description="α: Capital elasticity in the intermediate goods sector's production function (also known as the capital share).",
                   tex_label="\\alpha")

    m <= parameter(:ζ_p, 0.8940, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), BetaAlt(0.5, 0.3), fixed=false,
                   description="ζ_p: The Calvo parameter. In every period, intermediate goods producers optimize prices with probability (1-ζ_p). With probability ζ_p, prices are adjusted according to a weighted average of the previous period's inflation (π_t1) and steady-state inflation (π_star).",
                   tex_label="\\zeta_p")

    m <= parameter(:ι_p, 0.1865, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), BetaAlt(0.5, 0.45), fixed=false,
                   description="ι_p: The weight attributed to last period's inflation in price indexation. (1-ι_p) is the weight attributed to steady-state inflation.",
                   tex_label="\\iota_p")

    m <= parameter(:δ, 0.025, fixed=true,
                   description="δ: The capital depreciation rate.",
                   tex_label="\\delta" )

    m <= parameter(:Upsilon, 1.000, (0., 10.), (1e-5, 0.), ModelConstructors.Exponential(), GammaAlt(1., 1.5), fixed=true,
                   description="Υ: The trend evolution of the price of investment goods relative to consumption goods. Set equal to 1.",
                   tex_label="\\Upsilon")

    m <= parameter(:Φ, 1.1066, (1., 10.), (1.00, 10.00), ModelConstructors.Exponential(), Normal(1.25, 0.36), fixed=false,
                   description="Φ: Fixed costs.",
                   tex_label="\\Phi_p")

    m <= parameter(:S′′, 2.7314, (-15., 15.), (-15., 15.), ModelConstructors.Untransformed(), Normal(4., 4.5), fixed=false,
                   description="S'': The second derivative of households' cost of adjusting investment.",
                   tex_label="S''")

    m <= parameter(:h, 0.5347, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   description="h: Consumption habit persistence.",
                   tex_label="h")

    m <= parameter(:ppsi, 0.6862, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   description="ppsi: Utilization costs.",
                   tex_label="\\psi")

    m <= parameter(:ν_l, 2.5975, (1e-5, 10.), (1e-5, 10.), ModelConstructors.Exponential(), Normal(2, 2.25), fixed=false,
                   description="ν_l: The coefficient of relative risk aversion on the labor term of households' utility function.",
                   tex_label="\\nu_l")

    m <= parameter(:ζ_w, 0.9291, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0.,1.), fixed=false,
                   description="ζ_w: (1-ζ_w) is the probability with which households can freely choose wages in each period. With probability ζ_w, wages increase at a geometrically weighted average of the steady state rate of wage increases and last period's productivity times last period's inflation.",
                   tex_label="\\zeta_w")

    m <= parameter(:ι_w, 0.2992, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0.,1.), fixed=false,
                   description="ι_w: The weight attributed to last period's wage in wage indexation. (1-ι_w) is the weight attributed to steady-state wages.",
                   tex_label="\\iota_w")

    m <= parameter(:λ_w, 1.5000, fixed=true,
                   description="λ_w: The wage markup, which affects the elasticity of substitution between differentiated labor services.",
                   tex_label="\\lambda_w")


    m <= parameter(:β, 0.1402, (1e-5, 10.), (1e-5, 10.), ModelConstructors.Exponential(), GammaAlt(0.25, 0.3), fixed=false,
                   scaling = x -> 1/(1 + x/100),
                   description="β: Discount rate.",
                   tex_label="100(\\beta^{-1} - 1)")

    m <= parameter(:ψ1, 1.3679, (1e-5, 10.), (1e-5, 10.00), ModelConstructors.Exponential(), Normal(1.5, 0.75), fixed=false,
                   description="ψ₁: Weight on inflation gap in monetary policy rule.",
                   tex_label="\\psi_1")

    m <= parameter(:ψ2, 0.0388, (-0.5, 0.5), (-0.5, 0.5), ModelConstructors.Untransformed(), Normal(0.12, 0.15), fixed=false,
                   description="ψ₂: Weight on output gap in monetary policy rule.",
                   tex_label="\\psi_2")

    m <= parameter(:ψ3, 0.2464, (-0.5, 0.5), (-0.5, 0.5), ModelConstructors.Untransformed(), Normal(0.12, 0.15), fixed=false,
                   description="ψ₃: Weight on rate of change of output gap in the monetary policy rule.",
                   tex_label="\\psi_3")

    m <= parameter(:π_star, 0.5000, (1e-5, 10.), (1e-5, 10.), ModelConstructors.Exponential(), GammaAlt(0.75, 0.4), fixed=true,
                   scaling = x -> 1 + x/100,
                   description="π_star: The steady-state rate of inflation.",
                   tex_label="\\pi_*")

    m <= parameter(:σ_c, 0.8719, (1e-5, 10.), (1e-5, 10.), ModelConstructors.Exponential(), Normal(1.5, 1.11), fixed=false,
                   description="σ_c: Coefficient of relative risk aversion.",
                   tex_label="\\sigma_{c}")

    m <= parameter(:ρ, 0.7126, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1,), fixed=false,
                   description="ρ: The degree of inertia in the monetary policy rule.",
                   tex_label="\\rho_R")

    m <= parameter(:ϵ_p, 10.000, fixed=true,
                   description="ϵ_p: Curvature parameter in the Kimball aggregator for prices.",
                   tex_label="\\epsilon_{p}")

    m <= parameter(:ϵ_w, 10.000, fixed=true,
                   description="ϵ_w: Curvature parameter in the Kimball aggregator for wages.",
                   tex_label="\\epsilon_{w}")

    # financial frictions parameters
    m <= parameter(:Fω, 0.0300, (1e-5, 0.99999), (1e-5, 0.99), ModelConstructors.SquareRoot(), BetaAlt(0.03, 0.01), fixed=true,
                   scaling = x -> 1 - (1-x)^0.25,
                   description="F(ω): The cumulative distribution function of ω (idiosyncratic iid shock that increases or decreases entrepreneurs' capital).",
                   tex_label="F(\\bar{\\omega})")

    m <= parameter(:spr, 1.7444, (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(), GammaAlt(2., 0.1), fixed=false,
                   scaling = x -> (1 + x/100)^0.25,
                   description="spr_*: Steady-state level of spread.",
                   tex_label="SP_*")

    m <= parameter(:ζ_spb, 0.0559, (1e-5, 0.99999), (1e-5, 0.99), ModelConstructors.SquareRoot(), BetaAlt(0.05, 0.005), fixed=false,
                   description="ζ_spb: The elasticity of the expected exess return on capital (or 'spread') with respect to leverage.",
                   tex_label="\\zeta_{sp,b}")

    m <= parameter(:γ_star, 0.9900, (1e-5, 0.99999), (1e-5, 0.99), ModelConstructors.SquareRoot(), BetaAlt(0.99, 0.002), fixed=true,
                   description="γ_star: Fraction of entrepreneurs who survive and continue operating for another period.",
                   tex_label="\\gamma_*")

    # exogenous processes - level
    m <= parameter(:γ, 0.3673, (-5.0, 5.0), (-5., 5.), ModelConstructors.Untransformed(), Normal(0.4, 0.1), fixed=false,
                   scaling = x -> x/100,
                   description="γ: The log of the steady-state growth rate of technology.",
                   tex_label="100\\gamma")

    m <= parameter(:Lmean, -45.9364, (-1000., 1000.), (-1e3, 1e3), ModelConstructors.Untransformed(), Normal(-45., 5.), fixed=false,
                   description="Lmean: Mean level of hours.",
                   tex_label="\\bar{L}")

    m <= parameter(:g_star, 0.1800, fixed=true,
                   description="g_star: 1 - (c_star + i_star)/y_star.",
                   tex_label="g_*")

    # exogenous processes - autocorrelation
    m <= parameter(:ρ_g, 0.9863, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   description="ρ_g: AR(1) coefficient in the government spending process.",
                   tex_label="\\rho_g")

    m <= parameter(:ρ_b, 0.9410, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   description="ρ_b: AR(1) coefficient in the intertemporal preference shifter process.",
                   tex_label="\\rho_b")

    m <= parameter(:ρ_μ, 0.8735, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   description="ρ_μ: AR(1) coefficient in capital adjustment cost process.",
                   tex_label="\\rho_{\\mu}")

    m <= parameter(:ρ_ztil, 0.9446, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   description="ρ_ztil: AR(1) coefficient in the technology process.",
                   tex_label="\\rho_{\\tilde{z}}")

    m <= parameter(:ρ_λ_f, 0.8827, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   description="ρ_λ_f: AR(1) coefficient in the price mark-up shock process.",
                   tex_label="\\rho_{\\lambda_f}")

    m <= parameter(:ρ_λ_w, 0.3884, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   description="ρ_λ_w: AR(1) coefficient in the wage mark-up shock process.",
                   tex_label="\\rho_{\\lambda_w}")

    # monetary policy shock - see eqcond
    m <= parameter(:ρ_rm, 0.2135, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   description="ρ_rm: AR(1) coefficient in the monetary policy shock process.",
                   tex_label="\\rho_{r^m}")

    m <= parameter(:ρ_σ_w, 0.9898, (1e-5, 0.99999), (1e-5, 0.99), ModelConstructors.SquareRoot(), Uniform(0., 1.0), fixed=false,
                   description="ρ_σ_w: The standard deviation of entrepreneurs' capital productivity follows an exogenous process with mean ρ_σ_w. Innovations to the process are called _spread shocks_.",
                   tex_label="\\rho_{\\sigma_\\omega}")

    m <= parameter(:ρ_μ_e, 0.7500, (1e-5, 0.99999), (1e-5, 0.99), ModelConstructors.SquareRoot(), Uniform(0., 1.0), fixed=true,
                   description="ρ_μ_e: AR(1) coefficient in the exogenous bankruptcy cost process.",
                   tex_label="\\rho_{\\mu_e}")

    m <= parameter(:ρ_γ, 0.7500, (1e-5, 0.99999), (1e-5, 0.99), ModelConstructors.SquareRoot(), Uniform(0., 1.0), fixed=true,
                   description="ρ_γ: AR(1) coefficient in the process describing the fraction of entrepreneurs surviving period t.",
                   tex_label="\\rho_{\\gamma}")

    m <= parameter(:ρ_π_star, 0.9900, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=true,
                   description="ρ_π_star: AR(1) coefficient in the time-varying inflation target process.",
                   tex_label="\\rho_{\\pi_*}")

    m <= parameter(:ρ_lr, 0.6936, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   tex_label="\\rho_{10y}")

    m <= parameter(:ρ_z_p, 0.8910, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   description="ρ_z_p: AR(1) coefficient in the process describing the permanent component of productivity.",
                   tex_label="\\rho_{z^p}")

    m <= parameter(:ρ_tfp, 0.1953, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   tex_label="\\rho_{tfp}")


    m <= parameter(:ρ_gdpdef, 0.5379, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   tex_label="\\rho_{gdpdef}")

    m <= parameter(:ρ_corepce, 0.2320, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), Uniform(0., 1.), fixed=false,
                   tex_label="\\rho_{pce}")

    m <= parameter(:ρ_gdp, 0., (-0.999, 0.999), (-0.999, 0.999), ModelConstructors.SquareRoot(), Normal(0.0, 0.2), fixed=false,
                   tex_label="\\rho_{gdp}")

    m <= parameter(:ρ_gdi, 0., (-0.999, 0.999), (-0.999, 0.999), ModelConstructors.SquareRoot(), Normal(0.0, 0.2), fixed=false,
                   tex_label="\\rho_{gdi}")

    m <= parameter(:ρ_gdpvar, 0., (-0.999, 0.999), (-0.999, 0.999), ModelConstructors.SquareRoot(), Normal(0.0, 0.4), fixed=false,
                   tex_label="\\varrho_{gdp}")

    m <= parameter(:me_level, 1., (-0.999, 0.999), (-0.999, 0.999), ModelConstructors.Untransformed(), Normal(0.0, 0.4), fixed=true,
                   description="me_level: Indicator of cointegration of GDP and GDI.",
                   tex_label="\\mathcal{C}_{me}")

    # exogenous processes - standard deviation
    m <= parameter(:σ_g, 2.5230, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_g: The standard deviation of the government spending process.",
                   tex_label="\\sigma_{g}")

    m <= parameter(:σ_b, 0.0292, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_b: The standard deviation of the intertemporal preference shifter process.",
                   tex_label="\\sigma_{b}")

    m <= parameter(:σ_μ, 0.4559, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_μ: The standard deviation of the exogenous marginal efficiency of investment shock process.",
                   tex_label="\\sigma_{\\mu}")

    m <= parameter(:σ_ztil, 0.6742, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_ztil: The standard deviation of the process describing the stationary component of productivity.",
                   tex_label="\\sigma_{\\tilde{z}}")

    m <= parameter(:σ_λ_f, 0.1314, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_λ_f: The mean of the process that generates the price elasticity of the composite good. Specifically, the elasticity is (1+λ_{f,t})/(λ_{f_t}).",
                   tex_label="\\sigma_{\\lambda_f}")

    m <= parameter(:σ_λ_w, 0.3864, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{\\lambda_w}")

    m <= parameter(:σ_r_m, 0.2380, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_r_m: The standard deviation of the monetary policy shock.",
                   tex_label="\\sigma_{r^m}")

    m <= parameter(:σ_σ_ω, 0.0428, (1e-7,100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.05), fixed=false,
                   description="σ_σ_ω: The standard deviation of entrepreneurs' capital productivity follows an exogenous process with standard deviation σ_σ_ω.",
                   tex_label="\\sigma_{\\sigma_\\omega}")

    m <= parameter(:σ_μ_e, 0.0000, (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.05), fixed=true,
                   description="σ_μ_e: Exogenous bankrupcy costs follow an exogenous process with standard deviation σ_μ_e.",
                   tex_label="\\sigma_{\\mu_e}")

    m <= parameter(:σ_γ, 0.0000, (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.01), fixed=true,
                   description="σ_γ: The fraction of entrepreneurs surviving period t follows an exogenous process with standard deviation σ_γ.",
                   tex_label="\\sigma_{\\gamma}")

    m <= parameter(:σ_π_star, 0.0269, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(6, 0.03), fixed=false,
                   description="σ_π_star: The standard deviation of the inflation target.",
                   tex_label="\\sigma_{\\pi_*}")

    m <= parameter(:σ_lr, 0.1766, (1e-8,10.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.75), fixed=false,
                   tex_label="\\sigma_{10y}")

    m <= parameter(:σ_z_p, 0.1662, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_z_p: The standard deviation of the shock to the permanent component of productivity.",
                   tex_label="\\sigma_{z^p}")

    m <= parameter(:σ_tfp, 0.9391, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{tfp}")


    m <= parameter(:σ_gdpdef, 0.1575, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdpdef}")

    m <= parameter(:σ_corepce, 0.0999, (1e-8, 5.),(1e-8, 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{pce}")

    m <= parameter(:σ_gdp, 0.1, (1e-8, 5.),(1e-8, 5.),ModelConstructors.Exponential(),RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdp}")

    m <= parameter(:σ_gdi, 0.1, (1e-8, 5.),(1e-8, 5.),ModelConstructors.Exponential(),RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdi}")

  # standard deviations of the anticipated policy shocks
    for i = 1:n_mon_anticipated_shocks_padding(m)
        if i <= n_mon_anticipated_shocks(m)
            m <= parameter(Symbol("σ_r_m$i"), .2, (1e-7, 100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, .2), fixed=false,
                           description="σ_r_m$i: Standard deviation of the $i-period-ahead anticipated policy shock.",
                           tex_label=@sprintf("\\sigma_{ant%d}",i))
        else
            m <= parameter(Symbol("σ_r_m$i"), .0, (1e-7, 100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, .2), fixed=true,
                           description="σ_r_m$i: Standard deviation of the $i-period-ahead anticipated policy shock.",
                           tex_label=@sprintf("\\sigma_{ant%d}",i))
        end
    end

    m <= parameter(:η_gz, 0.8400, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), BetaAlt(0.50, 0.20), fixed=false,
                   description="η_gz: Correlate g and z shocks.",
                   tex_label="\\eta_{gz}")

    m <= parameter(:η_λ_f, 0.7892, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), BetaAlt(0.50, 0.20), fixed=false,
                   description="η_λ_f: Moving average component in the price markup shock.",
                   tex_label="\\eta_{\\lambda_f}")

    m <= parameter(:η_λ_w, 0.4226, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), BetaAlt(0.50, 0.20), fixed=false,
                   description="η_λ_w: Moving average component in the wage markup shock.",
                   tex_label="\\eta_{\\lambda_w}")

    m <= parameter(:Iendoα, 0.0000, (0.000, 1.000), (0., 0.), ModelConstructors.Untransformed(), BetaAlt(0.50, 0.20), fixed=true,
                   description="Iendoα: Indicates whether to use the model's endogenous α in the capacity utilization adjustment of total factor productivity.",
                   tex_label="I\\{\\alpha^{model}\\}")

    m <= parameter(:Γ_gdpdef, 1.0354, (-10., 10.), (-10., -10.), ModelConstructors.Untransformed(), Normal(1.00, 2.), fixed=false,
                   tex_label="\\gamma_{gdpdef}")

    m <= parameter(:δ_gdpdef, 0.0181, (-10., 10.), (-10., -10.), ModelConstructors.Untransformed(), Normal(0.00, 2.), fixed=false,
                   tex_label="\\delta_{gdpdef}")

    m <= parameter(:γ_gdi, 1., (-10., 10.), (-10., -10.), ModelConstructors.Untransformed(), Normal(1., 2.), fixed=false,
                   tex_label="\\gamma_{gdi}")

    m <= parameter(:δ_gdi, 0., (-10., 10.), (-10., -10.), ModelConstructors.Untransformed(), Normal(0.00, 2.), fixed=false,
                   tex_label="\\delta_{gdi}")


end

"""
```
ss5!(m::Model1002)
```
The loose prior subspec we ACTUALLY WANT since it's only loose on the parameters we allow to switch
"""
function ss5!(m::Model1002)
    ss10!(m)
    m <= parameter(:ψ1, 1.3679, (1e-5, 10.), (1e-5, 10.00), ModelConstructors.Exponential(), Normal(1.5, 0.75), fixed=false,
                   description="ψ₁: Weight on inflation gap in monetary policy rule.",
                   tex_label="\\psi_1")

    m <= parameter(:ψ2, 0.0388, (-0.5, 0.5), (-0.5, 0.5), ModelConstructors.Untransformed(), Normal(0.12, 0.15), fixed=false,
                   description="ψ₂: Weight on output gap in monetary policy rule.",
                   tex_label="\\psi_2")

    m <= parameter(:ψ3, 0.2464, (-0.5, 0.5), (-0.5, 0.5), ModelConstructors.Untransformed(), Normal(0.12, 0.15), fixed=false,
                   description="ψ₃: Weight on rate of change of output gap in the monetary policy rule.",
                   tex_label="\\psi_3")

    m <= parameter(:ρ, 0.7126, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), BetaAlt(0.75, 0.30), fixed=false,
                   description="ρ: The degree of inertia in the monetary policy rule.",
                   tex_label="\\rho_R")

    m <= parameter(:ζ_p, 0.8940, (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(), BetaAlt(0.5, 0.3), fixed=false,
                   description="ζ_p: The Calvo parameter (Regime 1). In every period, intermediate goods producers optimize prices with probability (1-ζ_p). With probability ζ_p, prices are adjusted according to a weighted average of the previous period's inflation (π_t1) and steady-state inflation (π_star).",
                   tex_label="\\zeta_p")
end


"""
```
ss8!(m::Model1002)
```

Initializes subspec 8 of `Model1002`. In this subspecification, γ_gdi
and δ_gdi are fixed at 1 and 0 respectively.
"""
function ss8!(m::Model1002)
    m <= parameter(:γ_gdi, 1., (-10., 10.), (-10., -10.), Untransformed(), Normal(1., 2.), fixed = true,
                   tex_label = "\\gamma_{gdi}")

    m <= parameter(:δ_gdi, 0., (-10., 10.), (-10., -10.), Untransformed(), Normal(0.00, 2.), fixed = true,
                   tex_label = "\\delta_{gdi}")
end

"""
```
ss9!(m::Model1002)
```

Initializes subspec 9 of `Model1002`. This subspecification is ss8 + Iskander's
changes + the bounds for beta-distributed parameters have been changed from
(1e-5, 0.99) to (0.0, 1.0).
"""
function ss9!(m::Model1002)

    ss8!(m)

    m <= parameter(:ζ_p, 0.8940, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.1), fixed = false,
                   description = "ζ_p: The Calvo parameter. In every period, intermediate goods producers optimize prices with probability (1-ζ_p). With probability ζ_p, prices are adjusted according to a weighted average of the previous period's inflation (π_t1) and steady-state inflation (π_star).",
                   tex_label = "\\zeta_p")

    m <= parameter(:ι_p, 0.1865, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.15), fixed = false,
                   description = "ι_p: The weight attributed to last period's inflation in price indexation. (1-ι_p) is the weight attributed to steady-state inflation.",
                   tex_label = "\\iota_p")

    m <= parameter(:h, 0.5347, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.7, 0.1), fixed = false,
                   description = "h: Consumption habit persistence.",
                   tex_label = "h")

    m <= parameter(:ppsi, 0.6862, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.15), fixed = false,
                   description = "ppsi: Utilization costs.",
                   tex_label = "\\psi")

    m <= parameter(:ζ_w, 0.9291, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.1), fixed = false,
                   description = "ζ_w: (1-ζ_w) is the probability with which households can freely choose wages in each period. With probability ζ_w, wages increase at a geometrically weighted average of the steady state rate of wage increases and last period's productivity times last period's inflation.",
                   tex_label = "\\zeta_w")

    m <= parameter(:ι_w, 0.2992, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.15), fixed = false,
                   description = "ι_w: The weight attributed to last period's wage in wage indexation. (1-ι_w) is the weight attributed to steady-state wages.",
                   tex_label = "\\iota_w")

    m <= parameter(:ρ, 0.7126, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.75, 0.10), fixed = false,
                   description = "ρ: The degree of inertia in the monetary policy rule.",
                   tex_label = "\\rho_R")

    # Financial frictions parameters
    m <= parameter(:Fω, 0.0300, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.03, 0.01), fixed = true,
                   scaling = x -> 1 - (1-x)^0.25,
                   description = "F(ω): The cumulative distribution function of ω (idiosyncratic iid shock that increases or decreases entrepreneurs' capital).",
                   tex_label = "F(\\bar{\\omega})")

    m <= parameter(:ζ_spb, 0.0559, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.05, 0.005), fixed = false,
                   description = "ζ_spb: The elasticity of the expected exess return on capital (or 'spread') with respect to leverage.",
                   tex_label = "\\zeta_{sp,b}")

    m <= parameter(:γ_star, 0.9900, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.99, 0.002),
                   fixed = true,
                   description = "γ_star: Fraction of entrepreneurs who survive and continue operating for another period.",
                   tex_label = "\\gamma_*")

    m <= parameter(:ρ_g, 0.9863, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   description = "ρ_g: AR(1) coefficient in the government spending process.",
                   tex_label = "\\rho_g")

    m <= parameter(:ρ_b, 0.9410, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   description = "ρ_b: AR(1) coefficient in the intertemporal preference shifter process.",
                   tex_label = "\\rho_b")

    m <= parameter(:ρ_μ, 0.8735, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   description = "ρ_μ: AR(1) coefficient in capital adjustment cost process.",
                   tex_label = "\\rho_{\\mu}")

    m <= parameter(:ρ_ztil, 0.9446, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   description = "ρ_ztil: AR(1) coefficient in the technology process.",
                   tex_label = "\\rho_ztil")

    m <= parameter(:ρ_λ_f, 0.8827, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   description = "ρ_λ_f: AR(1) coefficient in the price mark-up shock process.",
                   tex_label = "\\rho_{\\lambda_f}")

    m <= parameter(:ρ_λ_w, 0.3884, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   description = "ρ_λ_w: AR(1) coefficient in the wage mark-up shock process.",
                   tex_label = "\\rho_{\\lambda_w}")

    m <= parameter(:ρ_rm, 0.2135, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   description = "ρ_rm: AR(1) coefficient in the monetary policy shock process.",
                   tex_label = "\\rho_{r^m}")

    m <= parameter(:ρ_σ_w, 0.9898, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.75, 0.15), fixed = false,
                   description = "ρ_σ_w: The standard deviation of entrepreneurs' capital productivity follows an exogenous process with mean ρ_σ_w. Innovations to the process are called _spread shocks_.",
                   tex_label = "\\rho_{\\sigma_\\omega}")

    m <= parameter(:ρ_μ_e, 0.7500, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.75, 0.15), fixed = true,
                   description = "ρ_μ_e: AR(1) coefficient in the exogenous bankruptcy cost process.",
                   tex_label = "\\rho_{\\mu_e}")

    m <= parameter(:ρ_γ, 0.7500, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.75, 0.15), fixed = true,
                   description = "ρ_γ: AR(1) coefficient in the process describing the fraction of entrepreneurs surviving period t.",
                   tex_label = "\\rho_{\\gamma}")

    m <= parameter(:ρ_π_star, 0.9900, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = true,
                   description = "ρ_π_star: AR(1) coefficient in the time-varying inflation target process.",
                   tex_label = "\\rho_{\\pi_*}")

    m <= parameter(:ρ_lr, 0.6936, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   tex_label = "\\rho_{10y}")

    m <= parameter(:ρ_z_p, 0.8910, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   description = "ρ_z_p: AR(1) coefficient in the process describing the permanent component of productivity.",
                   tex_label = "\\rho_{z^p}")

    m <= parameter(:ρ_tfp, 0.1953, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   tex_label = "\\rho_{tfp}")

    m <= parameter(:ρ_gdpdef, 0.5379, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   tex_label = "\\rho_{gdpdef}")

    m <= parameter(:ρ_corepce, 0.2320, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.5, 0.2), fixed = false,
                   tex_label = "\\rho_{pce}")

    m <= parameter(:η_gz, 0.8400, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.50, 0.20), fixed = false,
                   description = "η_gz: Correlate g and z shocks.",
                   tex_label = "\\eta_{gz}")

    m <= parameter(:η_λ_f, 0.7892, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.50, 0.20), fixed = false,
                   tex_label = "\\eta_{\\lambda_f}")

    m <= parameter(:η_λ_w, 0.4226, (0.0, 1.0), (0.0, 1.0), SquareRoot(), BetaAlt(0.50, 0.20), fixed = false,
                   description = "η_λ_w: AR(2) coefficient on wage markup shock process.",
                   tex_label = "\\eta_{\\lambda_w}")

    m <= parameter(:Iendoα, 0.0000, (0.0, 1.0), (0.0, 0.0), Untransformed(), BetaAlt(0.50, 0.20), fixed = true,
                   description = "Iendoα: Indicates whether to use the model's endogenous α in the capacity utilization adjustment of total factor productivity.",
                   tex_label = "I\\{\\alpha^{model}\\}")
end

"""
```
ss10!(m::Model1002)
```

Initializes subspec 10 of `Model1002`. This subspecification is the same as ss9,
except `betabar` is defined with `m[:σ_c]` instead of `σ_ω_star`.
"""
function ss10!(m::Model1002)
    ss9!(m)
end

"""
```
ss12!(m::Model1002)
```

Initializes subspec 12 of `Model1002`. This subspecification is the same as ss10,
but exogenous processes are added as pseudo-observables.
"""
function ss12!(m::Model1002)
    ss10!(m)
end

"""
```
ss13!(m::Model1002)
```

Initializes subspec 13 of `Model1002`. This subspecification is the same as ss10,
but tracks Sinf_t, the contribution of expected future marginal cost, as a pseudo-obs.
"""
function ss13!(m::Model1002)
    ss10!(m)
end

"""
```
ss14!(m::Model1002)
```

Initializes subspec 14 of `Model1002`. This subspecification is the same as ss13,
but with stationarity in the levels (rather than growth) of the measurement
error in the TFP process.
"""
function ss14!(m::Model1002)
    ss13!(m)
end

"""
```
ss15!(m::Model1002)
```

Initializes subspec 15 of `Model1002`. This subspecification is the same as ss14,
but with the TFP observables series now being Fernald's TFP adjusted to utilization.
"""
function ss15!(m::Model1002)
    ss14!(m)
end

"""
```
ss16!(m::Model1002)
```

Initializes subspec 16 of `Model1002`. This subspecification is the same as ss15,
but with the measurement equation using log labor share instead of wage growth.
"""
function ss16!(m::Model1002)
    ss15!(m)
end

"""
```
ss17!(m::Model1002)
```

Initializes subspec 17 of `Model1002`. This subspecification is the same as ss13,
but with the measurement equation using log labor share instead of wage growth.
"""
function ss17!(m::Model1002)
    ss13!(m)
end

"""
```
ss18!(m::Model1002)
```

Initializes subspec 18 of `Model1002`. This subspecification is the same as ss14,
but with ρ_tfp = 0 (fixed) and a near-zero prior on σ_tfp
"""
function ss18!(m::Model1002)
    ss14!(m)
    m <= parameter(:ρ_tfp, 0., (1e-5, 0.999), (1e-5, 0.999), ModelConstructors.SquareRoot(),
                   BetaAlt(0.5, 0.2), fixed = true, tex_label = "\\rho_{tfp}")
    m <= parameter(:σ_tfp, 0.01, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(),
                   RootInverseGamma(2, sqrt(0.0001)), fixed=false,
                   tex_label="\\sigma_{tfp}")
end

"""
```
ss19!(m::Model1002)
```

Initializes subspec 19 of `Model1002`. This subspecification is the same as ss14,
but with a near zero prior on ρ_tfp and σ_tfp
"""
function ss19!(m::Model1002)
    ss14!(m)
    m <= parameter(:ρ_tfp, 0.01, (1e-5, 0.999999), (1e-5, 0.999999), ModelConstructors.SquareRoot(),
                   BetaAlt(0.01, 0.02), fixed = false, tex_label = "\\rho_{tfp}")
    m <= parameter(:σ_tfp, 0.01, (1e-8, 5.), (1e-8, 5.), ModelConstructors.Exponential(),
                   RootInverseGamma(2, sqrt(0.0001)), fixed=false,
                   tex_label="\\sigma_{tfp}")
end

"""
```
ss20!(m::Model1002)
```

Initializes subspec 20 of `Model1002`. This subspecification is the same as ss10,
but the coefficient on markup shocks in the price Phillips curve is re-scaled.
"""
function ss20!(m::Model1002)
    ss10!(m)
end

"""
```
ss21!(m::Model1002)
```

Initializes subspec 21 of `Model1002`. This subspecification is the same as ss10,
but we remove observed TFP from the model.
"""
function ss21!(m::Model1002)
    ss10!(m)
end

"""
```
ss22!(m::Model1002)
```

Initializes subspec 22 of `Model1002`. This subspecification is the same as ss10,
but we add one/two/three-year yield instead of using expected ffr for short rate expectations"""

function ss22!(m::Model1002)
    ss10!(m)
end


"""
```
ss23!(m::Model1002)
```

Initializes subspec 23 of `Model1002`. This subspecification is the same as ss10,
but we remove TFP and add one/two/three-year yield instead of using expected ffr for short-rate expectations
"""
function ss23!(m::Model1002)
    ss10!(m)
end



"""
```
ss30!(m::Model1002)
```

Initializes subspec 30 of `Model1002`. This subspecification is the same as ss10,
except the monetary policy rule incorporates the Federal Reserve's policy change
to flexible average inflation targeting in 2020-Q3.
"""
function ss30!(m::Model1002)
    ss10!(m)

    # Default regime dates
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 9, 30)))
    setup_regime_switching_inds!(m)

    # Default settings for flexible AIT rule
    if get_setting(m, :flexible_ait_policy_change)
        m <= Setting(:pgap_type, :flexible_ait)
        m <= Setting(:pgap_value, 0.)
        m <= Setting(:ygap_type, :flexible_ait)
        m <= Setting(:ygap_value, 12.)

        m <= Setting(:ait_Thalf, 10.)
        m <= Setting(:gdp_Thalf, 10.)
        m <= Setting(:flexible_ait_ρ_smooth, 0.)
        m <= Setting(:flexible_ait_φ_π, 6.)
        m <= Setting(:flexible_ait_φ_y, 6.)

        # Set up imperfect credibility of flexible AIT rule
        if !haskey(get_settings(m), :imperfect_credibility_weights)
            m <= Setting(:imperfect_credibility_weights, [1., 0.]) # default to perfect credibility
        end
        if !haskey(get_settings(m), :imperfect_credibility_historical_policy)
            m <= Setting(:imperfect_credibility_historical_policy, taylor_rule())
        end
    end
end

"""
```
ss51!(m::Model1002)
```

Second regime where b, mp, and anticipated shocks are ctive.
"""
function ss51!(m::Model1002)
    ModelConstructors.set_regime_val!(m[:σ_g], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_b], 2, 0.0292)
    ModelConstructors.set_regime_val!(m[:σ_μ], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_ztil], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_λ_f], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_λ_w], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_r_m], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_σ_ω], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_μ_e], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_γ], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_π_star], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_lr], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_z_p], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_tfp], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_gdpdef], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_corepce], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_gdp], 2, 0., override_bounds = true)
    ModelConstructors.set_regime_val!(m[:σ_gdi], 2, 0., override_bounds = true)

    # standard deviations of the anticipated policy shocks
    for i = 1:n_mon_anticipated_shocks(m)
        ModelConstructors.set_regime_val!(m[Symbol("σ_r_m$(i)")], 2, 0., override_bounds = true)
    end

    # Add regime switching settings
    m <= Setting(:regime_switching, true)
    m <= Setting(:n_regimes, 1)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m))) # By default, 1 regime starting at the presample start date.
end

"""
```
ss59!(m::Model1002)
```

models a "temporary shutdown" scenario of the COVID-19 pandemic by using the following features:

1. biidc, φ, and ziid shocks alive in 2020Q1-Q2
2. One-period ahead anticipated shocks for the iid shocks alive in 2020Q1 and expected to hit in 2020Q2.
     These shocks are assumed to be twice the size of the unanticipated shocks which are realized in 2020Q1.
3. The standard deviation of the zp (permanent technology shock) is zero.
4. The standard deviation of the other shocks are set to 0.25 times their value in the time periods before 2020Q1.
5. The standard deviation of monetary policy shocks are set to 10 times their value in the time periods before 2020Q1.

Confer with the official documentation about the COVID-19 shocks on the GitHub page.
"""
function ss59!(m::Model1002)
    # Set up regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30)))
    # if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
    #     m <= Setting(:model2para_regime, Dict{Symbol, Dict{Int, Int}}()) # initialize
    # end
    setup_regime_switching_inds!(m)

    # Default settings for flexible AIT rule
    if get_setting(m, :flexible_ait_policy_change)
        m <= Setting(:pgap_type, :flexible_ait)
        m <= Setting(:pgap_value, 0.)
        m <= Setting(:ygap_type, :flexible_ait)
        m <= Setting(:ygap_value, 12.)

        m <= Setting(:ait_Thalf, 10.)
        m <= Setting(:gdp_Thalf, 10.)
        m <= Setting(:flexible_ait_ρ_smooth, 0.)
        m <= Setting(:flexible_ait_φ_π, 6.)
        m <= Setting(:flexible_ait_φ_y, 6.)

        # Set up imperfect credibility of flexible AIT rule
        if !haskey(get_settings(m), :imperfect_credibility_weights)
            m <= Setting(:imperfect_credibility_weights, [1., 0.]) # default to perfect credibility
        end
        if !haskey(get_settings(m), :imperfect_credibility_historical_policy)
            m <= Setting(:imperfect_credibility_historical_policy, taylor_rule())
        end
    end

    # Allow the lower bound of non-COVID-19 parameters to equal zero
    m <= parameter(:σ_g, 2.5230, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,                   description="σ_g: The standard deviation of the government spending process.",
                   tex_label="\\sigma_{g}")

    m <= parameter(:σ_b, 0.0292, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_b: The standard deviation of the intertemporal preference shifter process.",
                   tex_label="\\sigma_{b}")

    m <= parameter(:σ_μ, 0.4559, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_μ: The standard deviation of the exogenous marginal efficiency of investment shock process.",
                   tex_label="\\sigma_{\\mu}")

    m <= parameter(:σ_ztil, 0.6742, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_ztil: The standard deviation of the process describing the stationary component of productivity.",
                   tex_label="\\sigma_{\\tilde{z}}")

    m <= parameter(:σ_λ_f, 0.1314, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_λ_f: The mean of the process that generates the price elasticity of the composite good. Specifically, the elasticity is (1+λ_{f,t})/(λ_{f_t}).",
                   tex_label="\\sigma_{\\lambda_f}")

    m <= parameter(:σ_λ_w, 0.3864, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{\\lambda_w}")

    m <= parameter(:σ_r_m, 0.2380, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_r_m: The standard deviation of the monetary policy shock.",
                   tex_label="\\sigma_{r^m}")

    m <= parameter(:σ_σ_ω, 0.0428, (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.05), fixed=false,
                   description="σ_σ_ω: The standard deviation of entrepreneurs' capital productivity follows an exogenous process with standard deviation σ_σ_ω.",
                   tex_label="\\sigma_{\\sigma_\\omega}")

    m <= parameter(:σ_μ_e, 0.0000, (0. ,100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.05), fixed=false,
                   description="σ_μ_e: Exogenous bankrupcy costs follow an exogenous process with standard deviation σ_μ_e.",
                   tex_label="\\sigma_{\\mu_e}")

    m <= parameter(:σ_γ, 0.0000, (0.,100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.01), fixed=false,
                   description="σ_γ: The fraction of entrepreneurs surviving period t follows an exogenous process with standard deviation σ_γ.",
                   tex_label="\\sigma_{\\gamma}")

    m <= parameter(:σ_π_star, 0.0269, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(6, 0.03), fixed=false,
                   description="σ_π_star: The standard deviation of the inflation target.",
                   tex_label="\\sigma_{\\pi_*}")

    m <= parameter(:σ_lr, 0.1766, (0.,10.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.75), fixed=false,
                   tex_label="\\sigma_{10y}")

    m <= parameter(:σ_z_p, 0.1662, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_z_p: The standard deviation of the shock to the permanent component of productivity.",
                   tex_label="\\sigma_{z^p}")

    m <= parameter(:σ_tfp, 0.9391, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{tfp}")

    m <= parameter(:σ_gdpdef, 0.1575, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdpdef}")

    m <= parameter(:σ_corepce, 0.0999, (0., 5.),(0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{pce}")

    m <= parameter(:σ_gdp, 0.1, (0., 5.),(0., 5.),ModelConstructors.Exponential(),RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdp}")

    m <= parameter(:σ_gdi, 0.1, (0., 5.),(0., 5.),ModelConstructors.Exponential(),RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdi}")

    # standard deviations of the anticipated policy shocks
    for i = 1:n_mon_anticipated_shocks(m)
        m <= parameter(Symbol("σ_r_m$(i)"), .2, (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(),
                       RootInverseGamma(4, .2), fixed=false,
                       description="σ_r_m$(i): Standard deviation of the $i-period-ahead anticipated policy shock.",
                       tex_label=@sprintf("\\sigma_{ant%d}",i))
    end
    for i = n_mon_anticipated_shocks(m) + 1:n_mon_anticipated_shocks_padding(m)
        m <= parameter(Symbol("σ_r_m$(i)"), 0., (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(),
                       RootInverseGamma(4, .2), fixed=false,
                       description="σ_r_m$(i): Standard deviation of the $i-period-ahead anticipated policy shock.",
                       tex_label=@sprintf("\\sigma_{ant%d}",i))
    end

    # TODO: add functionality for different model regimes from parameter regimes by
    #       creating the Setting model2para_regime.
    # Define regimes for standard shocks
    for i in 1:4
        adj = (i == 2 || i == 3) ? .25 : 1.
        ModelConstructors.set_regime_val!(m[:σ_g], i, adj * m[:σ_g].value)
        ModelConstructors.set_regime_val!(m[:σ_b], i, adj * m[:σ_b].value)
        ModelConstructors.set_regime_val!(m[:σ_μ], i, adj * m[:σ_μ].value)
        ModelConstructors.set_regime_val!(m[:σ_ztil], i, adj * m[:σ_ztil].value)
        ModelConstructors.set_regime_val!(m[:σ_λ_f], i, adj * m[:σ_λ_f].value)
        ModelConstructors.set_regime_val!(m[:σ_λ_w], i, adj * m[:σ_λ_w].value)
        ModelConstructors.set_regime_val!(m[:σ_r_m], i, adj * m[:σ_r_m].value)
        ModelConstructors.set_regime_val!(m[:σ_σ_ω], i, adj * m[:σ_σ_ω].value)
        ModelConstructors.set_regime_val!(m[:σ_μ_e], i, adj * m[:σ_μ_e].value)
        ModelConstructors.set_regime_val!(m[:σ_γ], i, adj * m[:σ_γ].value)
        ModelConstructors.set_regime_val!(m[:σ_π_star], i, adj * m[:σ_π_star].value)
        ModelConstructors.set_regime_val!(m[:σ_lr], i, adj * m[:σ_lr].value)
        ModelConstructors.set_regime_val!(m[:σ_z_p], i, adj * m[:σ_z_p].value)
        ModelConstructors.set_regime_val!(m[:σ_tfp], i, adj * m[:σ_tfp].value)
        err_adj = (i == 3) ? 10. : adj
        ModelConstructors.set_regime_val!(m[:σ_gdpdef], i, err_adj * m[:σ_gdpdef].value)
        ModelConstructors.set_regime_val!(m[:σ_corepce], i, err_adj * m[:σ_corepce].value)
        ModelConstructors.set_regime_val!(m[:σ_gdp], i, adj * m[:σ_gdp].value)
        ModelConstructors.set_regime_val!(m[:σ_gdi], i, adj * m[:σ_gdi].value)

        for j = 1:DSGE.n_mon_anticipated_shocks(m)
            ModelConstructors.set_regime_val!(m[Symbol("σ_r_m$(j)")], i, adj * m[Symbol("σ_r_m$(j)")].value)
        end
    end

    ModelConstructors.set_regime_val!(m[:σ_r_m], 2, 10. * m[:σ_r_m].value) # By default, we set these to 10 times their
    ModelConstructors.set_regime_val!(m[:σ_r_m], 3, 10. * m[:σ_r_m].value) # value in the pre-COVID and post-COVID regimes
    for i = 2:3
        for j = 1:n_mon_anticipated_shocks(m)
            ModelConstructors.set_regime_val!(m[Symbol("σ_r_m$(j)")], i, m[Symbol("σ_r_m$(j)")].value)
        end
    end
    ModelConstructors.set_regime_val!(m[:σ_z_p], 2, 0.)
    ModelConstructors.set_regime_val!(m[:σ_z_p], 3, 0.)

    # Set up the COVID-19 shocks. We do not add anticipation by default
    ModelConstructors.set_regime_val!(m[:σ_φ], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ], 2, 400.) # initial value from literature, blown up by 100
    ModelConstructors.set_regime_val!(m[:σ_φ], 3, 400.)
    ModelConstructors.set_regime_val!(m[:σ_φ], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 2, 2.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 3, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 2, 4.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 3, 4.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 2, 2.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 3, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 2, 5.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 3, 5.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 2, 2.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 3, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 4, 0.)
end

"""
```
ss60!(m::Model1002)
```
models a "temporary shutdown with business cycle dynamics" scenario of the COVID-19 pandemic by using the following features:

1. biidc, φ, and ziid shocks alive in 2020Q1-Q2
2. One-period ahead anticipated shocks for the iid shocks alive in 2020Q1 and expected to hit in 2020Q2.
     These shocks are assumed to be twice the size of the unanticipated shocks which are realized in 2020Q1.
3. The standard deviation of monetary policy shocks are set to 10 times their value in the time periods before 2020Q1.

Confer with the official documentation about the COVID-19 shocks on the GitHub page.
"""
function ss60!(m::Model1002)
    # Set up regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30)))
    # if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
    #     m <= Setting(:model2para_regime, Dict{Symbol, Dict{Int, Int}}()) # initialize
    # end
    setup_regime_switching_inds!(m)

    # Default settings for flexible AIT rule
    if get_setting(m, :flexible_ait_policy_change)
        m <= Setting(:pgap_type, :flexible_ait)
        m <= Setting(:pgap_value, 0.)
        m <= Setting(:ygap_type, :flexible_ait)
        m <= Setting(:ygap_value, 12.)

        m <= Setting(:ait_Thalf, 10.)
        m <= Setting(:gdp_Thalf, 10.)
        m <= Setting(:flexible_ait_ρ_smooth, 0.)
        m <= Setting(:flexible_ait_φ_π, 6.)
        m <= Setting(:flexible_ait_φ_y, 6.)

        # Set up imperfect credibility of flexible AIT rule
        if !haskey(get_settings(m), :imperfect_credibility_weights)
            m <= Setting(:imperfect_credibility_weights, [1., 0.]) # default to perfect credibility
        end
        if !haskey(get_settings(m), :imperfect_credibility_historical_policy)
            m <= Setting(:imperfect_credibility_historical_policy, taylor_rule())
        end
    end

    # Allow the lower bound of non-COVID-19 parameters to equal zero
    m <= parameter(:σ_g, 2.5230, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_g: The standard deviation of the government spending process.",
                   tex_label="\\sigma_{g}")

    m <= parameter(:σ_b, 0.0292, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_b: The standard deviation of the intertemporal preference shifter process.",
                   tex_label="\\sigma_{b}")

    m <= parameter(:σ_μ, 0.4559, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_μ: The standard deviation of the exogenous marginal efficiency of investment shock process.",
                   tex_label="\\sigma_{\\mu}")

    m <= parameter(:σ_ztil, 0.6742, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_ztil: The standard deviation of the process describing the stationary component of productivity.",
                   tex_label="\\sigma_{\\tilde{z}}")

    m <= parameter(:σ_λ_f, 0.1314, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_λ_f: The mean of the process that generates the price elasticity of the composite good. Specifically, the elasticity is (1+λ_{f,t})/(λ_{f_t}).",
                   tex_label="\\sigma_{\\lambda_f}")

    m <= parameter(:σ_λ_w, 0.3864, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{\\lambda_w}")

    m <= parameter(:σ_r_m, 0.2380, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_r_m: The standard deviation of the monetary policy shock.",
                   tex_label="\\sigma_{r^m}")

    m <= parameter(:σ_σ_ω, 0.0428, (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.05), fixed=false,
                   description="σ_σ_ω: The standard deviation of entrepreneurs' capital productivity follows an exogenous process with standard deviation σ_σ_ω.",
                   tex_label="\\sigma_{\\sigma_\\omega}")

    m <= parameter(:σ_μ_e, 0.0000, (0. ,100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.05), fixed=false,
                   description="σ_μ_e: Exogenous bankrupcy costs follow an exogenous process with standard deviation σ_μ_e.",
                   tex_label="\\sigma_{\\mu_e}")

    m <= parameter(:σ_γ, 0.0000, (0.,100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.01), fixed=false,
                   description="σ_γ: The fraction of entrepreneurs surviving period t follows an exogenous process with standard deviation σ_γ.",
                   tex_label="\\sigma_{\\gamma}")

    m <= parameter(:σ_π_star, 0.0269, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(6, 0.03), fixed=false,
                   description="σ_π_star: The standard deviation of the inflation target.",
                   tex_label="\\sigma_{\\pi_*}")

    m <= parameter(:σ_lr, 0.1766, (0.,10.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.75), fixed=false,
                   tex_label="\\sigma_{10y}")

    m <= parameter(:σ_z_p, 0.1662, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_z_p: The standard deviation of the shock to the permanent component of productivity.",
                   tex_label="\\sigma_{z^p}")

    m <= parameter(:σ_tfp, 0.9391, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{tfp}")

    m <= parameter(:σ_gdpdef, 0.1575, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdpdef}")

    m <= parameter(:σ_corepce, 0.0999, (0., 5.),(0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{pce}")

    m <= parameter(:σ_gdp, 0.1, (0., 5.),(0., 5.),ModelConstructors.Exponential(),RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdp}")

    m <= parameter(:σ_gdi, 0.1, (0., 5.),(0., 5.),ModelConstructors.Exponential(),RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdi}")

    # standard deviations of the anticipated policy shocks
    for i = 1:n_mon_anticipated_shocks(m)
        m <= parameter(Symbol("σ_r_m$(i)"), .2, (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(),
                       RootInverseGamma(4, .2), fixed=false,
                       description="σ_r_m$(i): Standard deviation of the $i-period-ahead anticipated policy shock.",
                       tex_label=@sprintf("\\sigma_{ant%d}",i))
    end
    for i = n_mon_anticipated_shocks(m) + 1:n_mon_anticipated_shocks_padding(m)
        m <= parameter(Symbol("σ_r_m$(i)"), 0., (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(),
                       RootInverseGamma(4, .2), fixed=false,
                       description="σ_r_m$(i): Standard deviation of the $i-period-ahead anticipated policy shock.",
                       tex_label=@sprintf("\\sigma_{ant%d}",i))
    end

    # Define regimes for standard shocks
    for i in 1:4
        ModelConstructors.set_regime_val!(m[:σ_g], i, m[:σ_g].value)
        ModelConstructors.set_regime_val!(m[:σ_b], i, m[:σ_b].value)
        ModelConstructors.set_regime_val!(m[:σ_μ], i, m[:σ_μ].value)
        ModelConstructors.set_regime_val!(m[:σ_ztil], i, m[:σ_ztil].value)
        ModelConstructors.set_regime_val!(m[:σ_λ_f], i, m[:σ_λ_f].value)
        ModelConstructors.set_regime_val!(m[:σ_λ_w], i, m[:σ_λ_w].value)
        ModelConstructors.set_regime_val!(m[:σ_r_m], i, m[:σ_r_m].value)
        ModelConstructors.set_regime_val!(m[:σ_σ_ω], i, m[:σ_σ_ω].value)
        ModelConstructors.set_regime_val!(m[:σ_μ_e], i, m[:σ_μ_e].value)
        ModelConstructors.set_regime_val!(m[:σ_γ], i, m[:σ_γ].value)
        ModelConstructors.set_regime_val!(m[:σ_π_star], i, m[:σ_π_star].value)
        ModelConstructors.set_regime_val!(m[:σ_lr], i, m[:σ_lr].value)
        ModelConstructors.set_regime_val!(m[:σ_z_p], i, m[:σ_z_p].value)
        ModelConstructors.set_regime_val!(m[:σ_tfp], i, m[:σ_tfp].value)
        err_adj = (i == 3) ? 10. : 1.
        ModelConstructors.set_regime_val!(m[:σ_gdpdef], i, err_adj * m[:σ_gdpdef].value)
        ModelConstructors.set_regime_val!(m[:σ_corepce], i, err_adj * m[:σ_corepce].value)
        ModelConstructors.set_regime_val!(m[:σ_gdp], i, m[:σ_gdp].value)
        ModelConstructors.set_regime_val!(m[:σ_gdi], i, m[:σ_gdi].value)

        for j = 1:DSGE.n_mon_anticipated_shocks(m)
            ModelConstructors.set_regime_val!(m[Symbol("σ_r_m$(j)")], i, m[Symbol("σ_r_m$(j)")].value)
        end
    end

    ModelConstructors.set_regime_val!(m[:σ_r_m], 2, 10. * m[:σ_r_m].value) # By default, we set these to 10 times their
    ModelConstructors.set_regime_val!(m[:σ_r_m], 3, 10. * m[:σ_r_m].value) # value in the pre-COVID and post-COVID regimes

    # Set up the COVID-19 shocks. We do not add anticipation by default
    ModelConstructors.set_regime_val!(m[:σ_φ], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ], 2, 400.) # initial value from literature, blown up by 100
    ModelConstructors.set_regime_val!(m[:σ_φ], 3, 400.)
    ModelConstructors.set_regime_val!(m[:σ_φ], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 2, 2.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 3, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 2, 4.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 3, 4.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 2, 2.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 3, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 2, 5.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 3, 5.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 2, 2.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 3, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 4, 0.)
end

"""
```
ss61!(m::Model1002)
```

models a "persistent demand shortfall" scenario of the COVID-19 pandemic by using the following features:

1. biidc, φ, and ziid shocks alive in 2020Q1-Q2
2. One-period ahead anticipated shock for all the iid shocks alive in 2020Q1 (expected to hit in 2020Q2). Only the
    one-period ahead anticipated shock for the biidc shock is alive in 2020Q2 (expected to hit in 2020Q3).
    The anticipated shocks in 2020Q1 are assumed to be twice the size of
    the unanticipated shocks realized in 2020Q1. The anticipated biidc shock in 2020Q2 is assumed to be the same size of
    the unanticipated biidc shock realized in 2020Q2.
3. The standard deviation of monetary policy shocks are set to 10 times their value in the time periods before 2020Q1.

Confer with the official documentation about the COVID-19 shocks on the GitHub page.
"""
function ss61!(m::Model1002)
    # Set up regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30)))
    # if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
    #     m <= Setting(:model2para_regime, Dict{Symbol, Dict{Int, Int}}()) # initialize
    # end
    setup_regime_switching_inds!(m)

    # Default settings for flexible AIT rule
    if get_setting(m, :flexible_ait_policy_change)
        m <= Setting(:pgap_type, :flexible_ait)
        m <= Setting(:pgap_value, 0.)
        m <= Setting(:ygap_type, :flexible_ait)
        m <= Setting(:ygap_value, 12.)

        m <= Setting(:ait_Thalf, 10.)
        m <= Setting(:gdp_Thalf, 10.)
        m <= Setting(:flexible_ait_ρ_smooth, 0.)
        m <= Setting(:flexible_ait_φ_π, 6.)
        m <= Setting(:flexible_ait_φ_y, 6.)

        # Set up imperfect credibility of flexible AIT rule
        if !haskey(get_settings(m), :imperfect_credibility_weights)
            m <= Setting(:imperfect_credibility_weights, [1., 0.]) # default to perfect credibility
        end
        if !haskey(get_settings(m), :imperfect_credibility_historical_policy)
            m <= Setting(:imperfect_credibility_historical_policy, taylor_rule())
        end
    end

    # Allow the lower bound of non-COVID-19 parameters to equal zero
    m <= parameter(:σ_g, 2.5230, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_g: The standard deviation of the government spending process.",
                   tex_label="\\sigma_{g}")

    m <= parameter(:σ_b, 0.0292, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_b: The standard deviation of the intertemporal preference shifter process.",
                   tex_label="\\sigma_{b}")

    m <= parameter(:σ_μ, 0.4559, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_μ: The standard deviation of the exogenous marginal efficiency of investment shock process.",
                   tex_label="\\sigma_{\\mu}")

    m <= parameter(:σ_ztil, 0.6742, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_ztil: The standard deviation of the process describing the stationary component of productivity.",
                   tex_label="\\sigma_{\\tilde{z}}")

    m <= parameter(:σ_λ_f, 0.1314, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_λ_f: The mean of the process that generates the price elasticity of the composite good. Specifically, the elasticity is (1+λ_{f,t})/(λ_{f_t}).",
                   tex_label="\\sigma_{\\lambda_f}")

    m <= parameter(:σ_λ_w, 0.3864, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{\\lambda_w}")

    m <= parameter(:σ_r_m, 0.2380, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_r_m: The standard deviation of the monetary policy shock.",
                   tex_label="\\sigma_{r^m}")

    m <= parameter(:σ_σ_ω, 0.0428, (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.05), fixed=false,
                   description="σ_σ_ω: The standard deviation of entrepreneurs' capital productivity follows an exogenous process with standard deviation σ_σ_ω.",
                   tex_label="\\sigma_{\\sigma_\\omega}")

    m <= parameter(:σ_μ_e, 0.0000, (0. ,100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.05), fixed=false,
                   description="σ_μ_e: Exogenous bankrupcy costs follow an exogenous process with standard deviation σ_μ_e.",
                   tex_label="\\sigma_{\\mu_e}")

    m <= parameter(:σ_γ, 0.0000, (0.,100.), (1e-5, 0.), ModelConstructors.Exponential(), RootInverseGamma(4, 0.01), fixed=false,
                   description="σ_γ: The fraction of entrepreneurs surviving period t follows an exogenous process with standard deviation σ_γ.",
                   tex_label="\\sigma_{\\gamma}")

    m <= parameter(:σ_π_star, 0.0269, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(6, 0.03), fixed=false,
                   description="σ_π_star: The standard deviation of the inflation target.",
                   tex_label="\\sigma_{\\pi_*}")

    m <= parameter(:σ_lr, 0.1766, (0.,10.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.75), fixed=false,
                   tex_label="\\sigma_{10y}")

    m <= parameter(:σ_z_p, 0.1662, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_z_p: The standard deviation of the shock to the permanent component of productivity.",
                   tex_label="\\sigma_{z^p}")

    m <= parameter(:σ_tfp, 0.9391, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{tfp}")

    m <= parameter(:σ_gdpdef, 0.1575, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdpdef}")

    m <= parameter(:σ_corepce, 0.0999, (0., 5.),(0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{pce}")

    m <= parameter(:σ_gdp, 0.1, (0., 5.),(0., 5.),ModelConstructors.Exponential(),RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdp}")

    m <= parameter(:σ_gdi, 0.1, (0., 5.),(0., 5.),ModelConstructors.Exponential(),RootInverseGamma(2, 0.10), fixed=false,
                   tex_label="\\sigma_{gdi}")

    # standard deviations of the anticipated policy shocks
    for i = 1:n_mon_anticipated_shocks(m)
        m <= parameter(Symbol("σ_r_m$(i)"), .2, (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(),
                       RootInverseGamma(4, .2), fixed=false,
                       description="σ_r_m$(i): Standard deviation of the $i-period-ahead anticipated policy shock.",
                       tex_label=@sprintf("\\sigma_{ant%d}",i))
    end
    for i = n_mon_anticipated_shocks(m) + 1:n_mon_anticipated_shocks_padding(m)
        m <= parameter(Symbol("σ_r_m$(i)"), 0., (0., 100.), (1e-5, 0.), ModelConstructors.Exponential(),
                       RootInverseGamma(4, .2), fixed=false,
                       description="σ_r_m$(i): Standard deviation of the $i-period-ahead anticipated policy shock.",
                       tex_label=@sprintf("\\sigma_{ant%d}",i))
    end

    # Define regimes for standard shocks
    for i in 1:4
        ModelConstructors.set_regime_val!(m[:σ_g], i, m[:σ_g].value)
        ModelConstructors.set_regime_val!(m[:σ_b], i, m[:σ_b].value)
        ModelConstructors.set_regime_val!(m[:σ_μ], i, m[:σ_μ].value)
        ModelConstructors.set_regime_val!(m[:σ_ztil], i, m[:σ_ztil].value)
        ModelConstructors.set_regime_val!(m[:σ_λ_f], i, m[:σ_λ_f].value)
        ModelConstructors.set_regime_val!(m[:σ_λ_w], i, m[:σ_λ_w].value)
        ModelConstructors.set_regime_val!(m[:σ_r_m], i, m[:σ_r_m].value)
        ModelConstructors.set_regime_val!(m[:σ_σ_ω], i, m[:σ_σ_ω].value)
        ModelConstructors.set_regime_val!(m[:σ_μ_e], i, m[:σ_μ_e].value)
        ModelConstructors.set_regime_val!(m[:σ_γ], i, m[:σ_γ].value)
        ModelConstructors.set_regime_val!(m[:σ_π_star], i, m[:σ_π_star].value)
        ModelConstructors.set_regime_val!(m[:σ_lr], i, m[:σ_lr].value)
        ModelConstructors.set_regime_val!(m[:σ_z_p], i, m[:σ_z_p].value)
        ModelConstructors.set_regime_val!(m[:σ_tfp], i, m[:σ_tfp].value)
        err_adj = (i == 3) ? 10. : 1.
        ModelConstructors.set_regime_val!(m[:σ_gdpdef], i, err_adj * m[:σ_gdpdef].value)
        ModelConstructors.set_regime_val!(m[:σ_corepce], i, err_adj * m[:σ_corepce].value)
        ModelConstructors.set_regime_val!(m[:σ_gdp], i, m[:σ_gdp].value)
        ModelConstructors.set_regime_val!(m[:σ_gdi], i, m[:σ_gdi].value)

        for j = 1:DSGE.n_mon_anticipated_shocks(m)
            ModelConstructors.set_regime_val!(m[Symbol("σ_r_m$(j)")], i, m[Symbol("σ_r_m$(j)")].value)
        end
    end

    ModelConstructors.set_regime_val!(m[:σ_r_m], 2, 10. * m[:σ_r_m].value) # By default, we set these to 10 times their
    ModelConstructors.set_regime_val!(m[:σ_r_m], 3, 10. * m[:σ_r_m].value) # value in the pre-COVID and post-COVID regimes

    # Set up the COVID-19 shocks. We do not add anticipation by default
    ModelConstructors.set_regime_val!(m[:σ_φ], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ], 2, 400.) # initial value from literature, blown up by 100
    ModelConstructors.set_regime_val!(m[:σ_φ], 3, 400.)
    ModelConstructors.set_regime_val!(m[:σ_φ], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 2, 2.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 3, 0.)
    ModelConstructors.set_regime_val!(m[:σ_φ_prop], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 2, 4.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 3, 4.)
    ModelConstructors.set_regime_val!(m[:σ_biidc], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 2, 2.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 3, 1.)
    ModelConstructors.set_regime_val!(m[:σ_biidc_prop], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 2, 5.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 3, 5.)
    ModelConstructors.set_regime_val!(m[:σ_ziid], 4, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 1, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 2, 2.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 3, 0.)
    ModelConstructors.set_regime_val!(m[:σ_ziid_prop], 4, 0.)
end

"""
```
ss62!(m::Model1002)
```

models the COVID-19 pandemic by using the following features:

1. biidc, φ, and ziid shocks alive in 2020:Q1-Q4.
2. One-period ahead anticipated shocks for the iid shocks alive in 2020:Q1 and expected to hit in 2020:Q2.
     These shocks are assumed to be twice the size of the unanticipated shocks which are realized in 2020:Q1.
3. The standard deviation of the zp (permanent technology shock) is zero in 2020:Q1-Q2.
4. The prior on the standard deviation of other "business cycle" shocks in 2020:Q1-Q2 are centered around values which are
    0.25 times the prior in the time period before and after 2020:Q1-Q2.
5. The standard deviation of monetary policy shocks in 2020:Q1-Q2 are centered around values which are
    10 times the prior in the time period before and after 2020:Q1-Q2. However, the prior on the standard deviation
    for anticipated monetary policy shocks is the same before, during, and after 2020:Q1-Q2.
6. There are, in 2020:Q3-Q4, one-period ahead anticipated biidc shocks (drawn from their own distribution rather than
    specified as proportional to contemporaneous unanticipated shocks).
7. The standard deviation of Core PCE and GDP Deflator measurement error shocks in 2020:Q1-Q3
    are centered around values which are 10 times the prior in the time period
    before and after in 2020:Q1-Q3.
8. The Federal Reserve's commitment to a ZLB followed by a policy switch to
    Flexible Average Inflation Targeting is modeled as a temporary switch to a ZLB policy
    followed by a permanent switch to a monetary policy rule that targets average price
    and output gaps over time (but still includes monetary policy shocks).
9. The "parameter regimes" for the COVID shocks are treated separately from "model regimes".

Confer with the official documentation about the COVID-19 shocks on the GitHub page.
"""
function ss62!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)

    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Need to allow a zero value for sigma_z_p
    m <= parameter(:σ_z_p, 0.1662, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_z_p: The standard deviation of the shock to the permanent component of productivity.",
                   tex_label="\\sigma_{z^p}")

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Damp standard business cycle shocks
        m2p[:damp_standard_shocks] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
        for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
            m2p[:damp_standard_shocks][i] = 1
        end
        set_regime_val!(m[:damp_standard_shocks], 1, 1.)
        set_regime_val!(m[:damp_standard_shocks], 2, .25)

        set_regime_fixed!(m[:damp_standard_shocks], 1, true) # calibrated
        set_regime_fixed!(m[:damp_standard_shocks], 2, true)

        # Set σ_z_p
        m2p[:σ_z_p] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
        for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
            m2p[:σ_z_p][i] = 1
        end
        set_regime_val!(m[:σ_z_p], 1, m[:σ_z_p].value)
        set_regime_val!(m[:σ_z_p], 2, 0.)

        set_regime_fixed!(m[:σ_z_p], 1, false)
        set_regime_fixed!(m[:σ_z_p], 2, true) # Fix σ_z_p = 0 in para regime 2

        # Amplify inflation measurement error and monetary policy shocks during COVID
        m2p[:amplify_σ_r_m] = Dict(1 => 1, 2 => 2, 3 => 2)
        for i in 4:get_setting(m, :n_regimes)
            m2p[:amplify_σ_r_m][i] = 1
        end
        set_regime_val!(m[:amplify_σ_r_m], 1, 1.)
        set_regime_val!(m[:amplify_σ_r_m], 2, 10.)

        set_regime_fixed!(m[:amplify_σ_r_m], 1, true)
        set_regime_fixed!(m[:amplify_σ_r_m], 2, true)

        m2p[:amplify_inflation_me] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2)
        for i in 5:get_setting(m, :n_regimes)
            m2p[:amplify_inflation_me][i] = 1
        end
        set_regime_val!(m[:amplify_inflation_me], 1, 1.)
        set_regime_val!(m[:amplify_inflation_me], 2, 10.)

        set_regime_fixed!(m[:amplify_inflation_me], 1, true)
        set_regime_fixed!(m[:amplify_inflation_me], 2, true)

        # The block of code below is kept as an example of how to
        # re-center priors if we want to estimate these damping/amplification factors
        #= # Re-center priors for parameter regime 2
        set_regime_prior!(m[pk], 1, get(m[pk].prior))
        newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
        newprior.τ = amplify_adj * newprior.τ         # To recenter w/roughly same mean and proportionally smaller SD, we can just adjust τ
        set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))=#

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)

            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end

        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1

    if haskey(get_settings(m), :estimation_fixed_covid_shocks) && get_setting(m, :estimation_fixed_covid_shocks)
        if !get_settings(m)[:estimation_fixed_covid_shocks].print
            # Make sure a print statement will occur
            @warn "Setting :estimation_fixed_covid_shocks did not have print statements set to true. This will be automatically added"
            m <= Setting(:estimation_fixed_covid_shocks, true, true, "est_fixed_covid", "")
        end

        for pk in [:σ_φ, :σ_ziid, :σ_biidc, :σ_biidc1, :σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            para_regs = unique(values(m2p[pk]))
            for reg in para_regs # Fix all regimes to initial calibration
                set_regime_fixed!(m[pk], reg, true)
            end
        end
    end
end

"""
```
ss63!(m::Model1002)
```

models the COVID-19 pandemic by using the following features:

1. biidc, φ, and ziid shocks alive in 2020:Q1-Q4.
2. One-period ahead anticipated shocks for the iid shocks alive in 2020:Q1 and expected to hit in 2020:Q2.
     These shocks are assumed to be twice the size of the unanticipated shocks which are realized in 2020:Q1.
3. The standard deviation of monetary policy shocks in 2020:Q1-Q2 are centered around values which are
    10 times the prior in the time period before and after 2020:Q1-Q2. However, the prior on the standard deviation
    for anticipated monetary policy shocks is the same before, during, and after 2020:Q1-Q2.
4. There are, in 2020:Q3-Q4, one-period ahead anticipated biidc shocks (drawn from their own distribution rather than
    specified as proportional to contemporaneous unanticipated shocks).
5. The standard deviation of Core PCE and GDP Deflator measurement error shocks in 2020:Q1-Q3
    are centered around values which are 10 times the prior in the time period
    before and after in 2020:Q1-Q3.
6. The Federal Reserve's commitment to a ZLB followed by a policy switch to
    Flexible Average Inflation Targeting is modeled as a temporary switch to a ZLB policy
    followed by a permanent switch to a monetary policy rule that targets average price
    and output gaps over time (but still includes monetary policy shocks).
7. The "parameter regimes" for the COVID shocks are treated separately from "model regimes".

Confer with the official documentation about the COVID-19 shocks on the GitHub page.
"""
function ss63!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31),
                                                7 => Date(2021, 6, 30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)

    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # TODO: uncomment block below and remove the implementation where σ_r_m, σ_gdpdef, and σ_corepce
        # are regime-switching in 2nd regime rather than multiplied by an amplification/damping factor
#=        # Amplify inflation measurement error and monetary policy shocks during COVID
        m2p[:amplify_σ_r_m] = Dict(1 => 1, 2 => 2, 3 => 2)
        for i in 4:get_setting(m, :n_regimes)
            m2p[:amplify_σ_r_m][i] = 1
        end
        set_regime_val!(m[:amplify_σ_r_m], 1, 1.)
        set_regime_val!(m[:amplify_σ_r_m], 2, 10.)

        set_regime_fixed!(m[:amplify_σ_r_m], 1, true)
        set_regime_fixed!(m[:amplify_σ_r_m], 2, true)

        m2p[:amplify_inflation_me] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2)
        for i in 5:get_setting(m, :n_regimes)
            m2p[:amplify_inflation_me][i] = 1
        end
        set_regime_val!(m[:amplify_inflation_me], 1, 1.)
        set_regime_val!(m[:amplify_inflation_me], 2, 10.)

        set_regime_fixed!(m[:amplify_inflation_me], 1, true)
        set_regime_fixed!(m[:amplify_inflation_me], 2, true)=#

        # Inflation measurement errors and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = amplify_adj * newprior.τ         # To recenter w/roughly same mean and proportionally smaller SD, we can just adjust τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)

            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end

        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1

    if haskey(get_settings(m), :estimation_fixed_covid_shocks) && get_setting(m, :estimation_fixed_covid_shocks)
        if !get_settings(m)[:estimation_fixed_covid_shocks].print
            # Make sure a print statement will occur
            @warn "Setting :estimation_fixed_covid_shocks did not have print statements set to true. This will be automatically added"
            m <= Setting(:estimation_fixed_covid_shocks, true, true, "est_fixed_covid", "")
        end

        # COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc, :σ_biidc1, :σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            para_regs = unique(values(m2p[pk]))
            for reg in para_regs # Fix all regimes to initial calibration
                set_regime_fixed!(m[pk], reg, true)
            end
        end
    end
end

function ss64!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    regime_dates = Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31))
    n_hist_regimes = DSGE.subtract_quarters(get_setting(m,:date_forecast_start), Date(2019,12,31))
    for i in 2:n_hist_regimes
        regime_dates[i+1] = DSGE.iterate_quarters(Date(2019,12,31), i)
    end
    m <= Setting(:regime_dates, regime_dates)
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Need to allow a zero value for sigma_z_p
    m <= parameter(:σ_z_p, 0.1662, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_z_p: The standard deviation of the shock to the permanent component of productivity.",
                   tex_label="\\sigma_{z^p}")

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Standard business cycle shocks
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.
        for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w,
                   :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_π_star, :σ_lr, :σ_tfp,
                   :σ_gdp, :σ_gdi, :σ_z_p]

            # Allow zero for value bounds
            m[pk].valuebounds                = (0., m[pk].valuebounds[2])
            m[pk].transform_parameterization = (0., m[pk].transform_parameterization[2])

            # Set up m2p
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (m[pk].valuebounds[1], max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))
            m[pk].transform_parameterization = (m[pk].transform_parameterization[1],
                                                max(m[pk].transform_parameterization[2],
                                                    m[pk].transform_parameterization[2] * mode_adj * spread_adj))


            if pk == :σ_z_p
                # Set value, fixed, and prior
                set_regime_val!(m[:σ_z_p], 1, m[:σ_z_p].value)
                set_regime_val!(m[:σ_z_p], 2, 0.)

                # Fix σ_z_p = 0 in para regime 2
                set_regime_fixed!(m[:σ_z_p], 1, false)
                set_regime_fixed!(m[:σ_z_p], 2, true)
            else
                set_regime_val!(m[pk], 1, m[pk].value)
                set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)

                # Re-center priors for parameter regime 2
                set_regime_prior!(m[pk], 1, get(m[pk].prior))
                newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
                newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
                newprior.τ = mode_adj * newprior.τ # τ is the mode
                set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
            end
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss65!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31),
                                                7 => Date(2021, 6, 30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Standard business cycle shocks
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.
        for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w,
                   :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_π_star, :σ_lr, :σ_tfp,
                   :σ_gdp, :σ_gdi, :σ_z_p]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (m[pk].valuebounds[1], max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss66!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Standard business cycle shocks
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.
        for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w,
                   :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_π_star, :σ_lr, :σ_tfp,
                   :σ_gdp, :σ_gdi, :σ_z_p]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (m[pk].valuebounds[1], max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g, :ρ_b, :ρ_μ, :ρ_ztil, :ρ_λ_f, :ρ_λ_w,
                   :ρ_σ_w, :ρ_μ_e, :ρ_γ, :ρ_π_star, :ρ_lr, :ρ_tfp,
                   :ρ_gdp, :ρ_gdi, :ρ_z_p, :ρ_rm, :ρ_gdpdef, :ρ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, m[pk].value)

            # Re-center priors for parameter regime 2, which are all BetaAlt, hence the parameters are μ, σ
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior))
            if isa(newprior, Beta)
                newprior_μ = 1. / (newprior.β / newprior.α + 1.)
                newprior_σ = sqrt((1. - newprior_μ) * newprior_μ^2 / (newprior.α + newprior_μ))
                newprior_σ *= spread_adj
                set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(ModelConstructors.BetaAlt(newprior_μ, newprior_σ)))
            else
                newprior = Normal(newprior.μ, newprior.σ * spread_adj)
                set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
            end
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss67!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31), 7 => Date(2021,6,30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # Standard business cycle shocks that have a COVID-specific counterpart
        for pk in [:σ_g, :σ_μ, :σ_λ_f, :σ_σ_ω, :σ_lr, :σ_tfp, :σ_gdp, :σ_gdi]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Allow zero in the valuebounds
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, false)
            set_regime_fixed!(m[pk], 2, true)
        end

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid, :ρ_gdpvar_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, true)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss68!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos


    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31), 7 => Date(2021, 6, 30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid, :ρ_gdpvar_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, true)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss69!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31), 7 => Date(2021, 6, 30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # Standard business cycle shocks that have a COVID-specific counterpart
        for pk in [:σ_g, :σ_μ, :σ_λ_f, :σ_σ_ω, :σ_lr, :σ_tfp, :σ_gdp, :σ_gdi, :σ_z_p]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Allow zero in the valuebounds
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, false)
            set_regime_fixed!(m[pk], 2, true)
        end

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid,
                   :σ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid,
                   :ρ_gdpvar_covid, :ρ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, true)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss70!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid,
                   :σ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid,
                   :ρ_gdpvar_covid, :ρ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, true)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss71!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31), 7 => Date(2021, 6, 30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # Standard business cycle shocks that have a COVID-specific counterpart
        for pk in [:σ_g, :σ_μ, :σ_λ_f, :σ_σ_ω, :σ_lr, :σ_tfp, :σ_gdp, :σ_gdi]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Allow zero in the valuebounds
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, false)
            set_regime_fixed!(m[pk], 2, true)
        end

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid, :ρ_gdpvar_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss72!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31), 7 => Date(2021,6,30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid, :ρ_gdpvar_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss73!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # Standard business cycle shocks that have a COVID-specific counterpart
        for pk in [:σ_g, :σ_μ, :σ_λ_f, :σ_σ_ω, :σ_lr, :σ_tfp, :σ_gdp, :σ_gdi, :σ_z_p]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Allow zero in the valuebounds
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, false)
            set_regime_fixed!(m[pk], 2, true)
        end

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid,
                   :σ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid,
                   :ρ_gdpvar_covid, :ρ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss74!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid,
                   :σ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid,
                   :ρ_gdpvar_covid, :ρ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss75!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # Standard business cycle shocks that have a COVID-specific counterpart
        for pk in [:σ_g, :σ_μ, :σ_λ_f, :σ_σ_ω, :σ_lr, :σ_tfp, :σ_gdp, :σ_gdi]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Allow zero in the valuebounds
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, false)
            set_regime_fixed!(m[pk], 2, true)
        end

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid, :ρ_gdpvar_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Allow persistence in COVID-19 shocks
        for pk in [:ρ_φ, :ρ_ziid, :ρ_biidc]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Unfix persistence
            m[pk].fixed = false

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., 0.999)
            m[pk].transform_parameterization = (0., 0.999)

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, .1) # center at 0.1
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            m[pk].prior = ModelConstructors.NullablePriorUnivariate(BetaAlt(0.1, 0.2))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end

        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss76!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31), 7 => Date(2021,6,30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid, :ρ_gdpvar_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Allow persistence in COVID-19 shocks
        for pk in [:ρ_φ, :ρ_ziid, :ρ_biidc]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Unfix persistence
            m[pk].fixed = false

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., 0.999)
            m[pk].transform_parameterization = (0., 0.999)

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, .1) # center at 0.1
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            m[pk].prior = ModelConstructors.NullablePriorUnivariate(BetaAlt(0.1, 0.2))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss77!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # Standard business cycle shocks that have a COVID-specific counterpart
        for pk in [:σ_g, :σ_μ, :σ_λ_f, :σ_σ_ω, :σ_lr, :σ_tfp, :σ_gdp, :σ_gdi, :σ_z_p]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Allow zero in the valuebounds
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, false)
            set_regime_fixed!(m[pk], 2, true)
        end

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid,
                   :σ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid,
                   :ρ_gdpvar_covid, :ρ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Allow persistence in COVID-19 shocks
        for pk in [:ρ_φ, :ρ_ziid, :ρ_biidc]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Unfix persistence
            m[pk].fixed = false

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., 0.999)
            m[pk].transform_parameterization = (0., 0.999)

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, .1) # center at 0.1
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            m[pk].prior = ModelConstructors.NullablePriorUnivariate(BetaAlt(0.1, 0.2))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss78!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid,
                   :σ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid,
                   :ρ_gdpvar_covid, :ρ_z_p_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Allow persistence in COVID-19 shocks
        for pk in [:ρ_φ, :ρ_ziid, :ρ_biidc]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Unfix persistence
            m[pk].fixed = false

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., 0.999)
            m[pk].transform_parameterization = (0., 0.999)

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, .1) # center at 0.1
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            m[pk].prior = ModelConstructors.NullablePriorUnivariate(BetaAlt(0.1, 0.2))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss79!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31),
                                                7 => Date(2021, 6, 30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Need to allow a zero value for sigma_z_p
    m <= parameter(:σ_z_p, 0.1662, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_z_p: The standard deviation of the shock to the permanent component of productivity.",
                   tex_label="\\sigma_{z^p}")

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Standard business cycle shocks
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.
        for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w,
                   :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_π_star, :σ_lr, :σ_tfp,
                   :σ_gdp, :σ_gdi, :σ_z_p]

            # Allow zero for value bounds
            m[pk].valuebounds                = (0., m[pk].valuebounds[2])
            m[pk].transform_parameterization = (0., m[pk].transform_parameterization[2])

            # Set up m2p
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (m[pk].valuebounds[1], max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))
            m[pk].transform_parameterization = (m[pk].transform_parameterization[1],
                                                max(m[pk].transform_parameterization[2],
                                                    m[pk].transform_parameterization[2] * mode_adj * spread_adj))


            if pk == :σ_z_p
                # Set value, fixed, and prior
                set_regime_val!(m[:σ_z_p], 1, m[:σ_z_p].value)
                set_regime_val!(m[:σ_z_p], 2, 0.)

                # Fix σ_z_p = 0 in para regime 2
                set_regime_fixed!(m[:σ_z_p], 1, false)
                set_regime_fixed!(m[:σ_z_p], 2, true)
            else
                set_regime_val!(m[pk], 1, m[pk].value)
                set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)

                # Re-center priors for parameter regime 2
                set_regime_prior!(m[pk], 1, get(m[pk].prior))
                newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
                newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
                newprior.τ = mode_adj * newprior.τ # τ is the mode
                set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
            end
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2, 2020:Q3-Q4 to para regime 3
            # OTHERWISE, ss79 is identical to ss64
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 3, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

# ss67 but also kills b, ziid, z_p, and λ_w during the second regime
function ss80!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31), 7 => Date(2021, 6, 30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # Standard business cycle shocks that have a COVID-specific counterpart, plus z_p
        for pk in [:σ_g, :σ_μ, :σ_λ_f, :σ_σ_ω, :σ_lr, :σ_tfp, :σ_gdp, :σ_gdi, :σ_b, :σ_ztil, :σ_z_p, :σ_λ_w]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Allow zero in the valuebounds
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, false)
            set_regime_fixed!(m[pk], 2, true)
        end

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid, :ρ_gdpvar_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 0.)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, true)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss81!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31),
                                                7 => Date(2021, 6, 30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Standard business cycle shocks
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.
        for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w,
                   :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_π_star, :σ_lr, :σ_tfp,
                   :σ_gdp, :σ_gdi, :σ_z_p]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (m[pk].valuebounds[1], max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2, 2020:Q3-Q4 to para regime 3
            # OTHERWISE, ss81 is identical to ss65
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 3, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss82!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31),
                                                7 => Date(2021, 6, 30)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid, :ρ_gdpvar_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2, 2020:Q3-Q4 to para regime 3
            # OTHERWISE, ss82 is identical to ss72
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 3, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss83!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    m <= Setting(:regime_dates, Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31),
                                                3 => Date(2020, 6, 30), 4 => Date(2020, 9, 30),
                                                5 => Date(2020, 12, 31), 6 => Date(2021, 3, 31)))
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Adjustment factors for priors
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.

        # COVID counterpart for standard business cycle shocks
        for pk in [:σ_g_covid, :σ_μ_covid, :σ_λ_f_covid, :σ_σ_ω_covid,
                   :σ_lr_covid, :σ_tfp_covid, :σ_gdp_covid, :σ_gdi_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj and to allow a zero value
            m[pk].valuebounds = (0., max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
            newprior.τ = mode_adj * newprior.τ # τ is the mode
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [:ρ_g_covid, :ρ_μ_covid, :ρ_λ_f_covid, :ρ_σ_w_covid,
                   :ρ_lr_covid, :ρ_tfp_covid, :ρ_gdp_covid, :ρ_gdi_covid, :ρ_gdpvar_covid]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., m[pk].valuebounds[2])

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, m[pk].value)
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2, 2020:Q3-Q4 to para regime 3
            # OTHERWISE, ss83 is identical to ss76
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 3, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Allow persistence in COVID-19 shocks
        for pk in [:ρ_φ, :ρ_ziid, :ρ_biidc]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Unfix persistence
            m[pk].fixed = false

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (0., 0.999)
            m[pk].transform_parameterization = (0., 0.999)

            # Set value, fixed, and prior
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, .1) # center at 0.1
            set_regime_fixed!(m[pk], 1, true) # these shocks don't apply outside of COVID times
            set_regime_fixed!(m[pk], 2, false)

            m[pk].prior = ModelConstructors.NullablePriorUnivariate(BetaAlt(0.1, 0.2))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss84!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    regime_dates = Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31))
    n_hist_regimes = DSGE.subtract_quarters(get_setting(m,:date_forecast_start), Date(2019,12,31))
    for i in 2:n_hist_regimes
        regime_dates[i+1] = DSGE.iterate_quarters(Date(2019,12,31), i)
    end
    m <= Setting(:regime_dates, regime_dates)

    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Need to allow a zero value for sigma_z_p
    m <= parameter(:σ_z_p, 0.1662, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_z_p: The standard deviation of the shock to the permanent component of productivity.",
                   tex_label="\\sigma_{z^p}")

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Standard business cycle shocks
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.
        for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w,
                   :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_π_star, :σ_lr, :σ_tfp,
                   :σ_gdp, :σ_gdi, :σ_z_p]

            # Allow zero for value bounds
            m[pk].valuebounds                = (0., m[pk].valuebounds[2])
            m[pk].transform_parameterization = (0., m[pk].transform_parameterization[2])

            # Set up m2p
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (m[pk].valuebounds[1], max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))
            m[pk].transform_parameterization = (m[pk].transform_parameterization[1],
                                                max(m[pk].transform_parameterization[2],
                                                    m[pk].transform_parameterization[2] * mode_adj * spread_adj))


            if pk == :σ_z_p
                # Set value, fixed, and prior
                set_regime_val!(m[:σ_z_p], 1, m[:σ_z_p].value)
                set_regime_val!(m[:σ_z_p], 2, 0.)

                # Fix σ_z_p = 0 in para regime 2
                set_regime_fixed!(m[:σ_z_p], 1, false)
                set_regime_fixed!(m[:σ_z_p], 2, true)
            else
                set_regime_val!(m[pk], 1, m[pk].value)
                set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)

                # Re-center priors for parameter regime 2
                set_regime_prior!(m[pk], 1, get(m[pk].prior))
                newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
                newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
                newprior.τ = mode_adj * newprior.τ # τ is the mode
                set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
            end
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, RootInverseGamma(2., get(m[:σ_φ].prior).τ))
                set_regime_prior!(m[:σ_biidc], i, RootInverseGamma(2., get(m[:σ_biidc].prior).τ))
                set_regime_prior!(m[:σ_ziid], i, RootInverseGamma(2., get(m[:σ_ziid].prior).τ))
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(2.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(2.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end

function ss85!(m::Model1002)
    ss9!(m) # fix γ_gdi, δ_gdi; also add Iskander's changes and change bounds on rhos

    ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    regime_dates = Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31))
    n_hist_regimes = DSGE.subtract_quarters(get_setting(m,:date_forecast_start), Date(2019,12,31))
    for i in 2:n_hist_regimes
        regime_dates[i+1] = DSGE.iterate_quarters(Date(2019,12,31), i)
    end
    m <= Setting(:regime_dates, regime_dates)
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)

    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)
    # TODO: Set up with temporary ZLB + flexible AIT rule and imperfect awareness

    ## Set up regime-switching parameters

    # Need to allow a zero value for sigma_z_p
    m <= parameter(:σ_z_p, 0.1662, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_z_p: The standard deviation of the shock to the permanent component of productivity.",
                   tex_label="\\sigma_{z^p}")

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Standard business cycle shocks
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.
        for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w,
                   :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_π_star, :σ_lr, :σ_tfp,
                   :σ_gdp, :σ_gdi, :σ_z_p]

            # Allow zero for value bounds
            m[pk].valuebounds                = (0., m[pk].valuebounds[2])
            m[pk].transform_parameterization = (0., m[pk].transform_parameterization[2])

            # Set up m2p
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (m[pk].valuebounds[1], max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))
            m[pk].transform_parameterization = (m[pk].transform_parameterization[1],
                                                max(m[pk].transform_parameterization[2],
                                                    m[pk].transform_parameterization[2] * mode_adj * spread_adj))


            if pk == :σ_z_p
                # Set value, fixed, and prior
                set_regime_val!(m[:σ_z_p], 1, m[:σ_z_p].value)
                set_regime_val!(m[:σ_z_p], 2, 0.)

                # Fix σ_z_p = 0 in para regime 2
                m[:σ_z_p].fixed = false
                set_regime_fixed!(m[:σ_z_p], 1, false)
                set_regime_fixed!(m[:σ_z_p], 2, true)
            else
                set_regime_val!(m[pk], 1, m[pk].value)
                set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)

                # Re-center priors for parameter regime 2
                set_regime_prior!(m[pk], 1, get(m[pk].prior))
                newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
                newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
                newprior.τ = mode_adj * newprior.τ # τ is the mode
                set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
            end
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            m[pk].fixed = true
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, Uniform(0., 600.))
                set_regime_prior!(m[:σ_biidc], i, Uniform(0., 10.))
                set_regime_prior!(m[:σ_ziid], i, Uniform(0., 10.))
            end
            set_regime_prior!(m[:σ_φ], 3, Uniform(0., 6.))
            set_regime_prior!(m[:σ_biidc], 3, Uniform(0., 1.))
            set_regime_prior!(m[:σ_ziid], 3, Uniform(0., 1.))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            m[pk].fixed = true
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            m[pk].prior = regime_prior(m[:σ_biidc], 1)
        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            m[pk].fixed = true
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1
end


function ss86!(m)
    ss64!(m)
    add_sigma_mkup_iid!(m)
end

function ss87!(m)
    ss64!(m)
    add_meas_pi!(m)
end

function ss88!(m)
    ss86!(m)
    add_zero_meas_pi!(m)
end

function ss89!(m)
    ss88!(m)
    remove_persist_mkup!(m)
end

function ss90!(m)
    ss89!(m)
end

function ss91!(m)
    ss89!(m)

    ######
    # Add mean-reverting measurement error
    ######
    add_meas_pi!(m)

    # Set regime value bounds
    set_regime_valuebounds!(m[:ρ_meas_π], 1, (0.0, 5.0))
    set_regime_valuebounds!(m[:σ_meas_π], 1, (0.0, 5.0))
    set_regime_valuebounds!(m[:ρ_meas_π], 2, (1.0e-8, 5.0))
    set_regime_valuebounds!(m[:σ_meas_π], 2, (1.0e-8, 5.0))

    # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
    set_regime_val!(m[:ρ_meas_π], 1, 0.)
    set_regime_val!(m[:ρ_meas_π], 2, 0.2320)
    set_regime_val!(m[:σ_meas_π], 1, 0.)
    set_regime_val!(m[:σ_meas_π], 2, 0.0999)

    # Set prior for standard deviation to be large since we are removing other measurement error
    set_regime_prior!(m[:σ_meas_π], 1, m[:σ_meas_π].prior)
    set_regime_prior!(m[:σ_meas_π], 2, m[:σ_meas_π].prior)
    set_regime_prior!(m[:ρ_meas_π], 1, m[:ρ_meas_π].prior)
    set_regime_prior!(m[:ρ_meas_π], 2, m[:ρ_meas_π].prior)
    prior2 = get(m[:σ_meas_π].prior)
    prior2.τ = 0.2
    set_regime_prior!(m[:σ_meas_π], 2, prior2)

    ######
    # Remove iid inflation measurement error
    ######
    rm_iid_pce_meas_err!(m)
end

function ss92!(m)
    ss91!(m)
end

function ss93!(m)
    ss87!(m)

    # Set regime value bounds
    # set_regime_valuebounds!(m[:ρ_meas_π], 1, (0.0, 5.0))
    set_regime_valuebounds!(m[:σ_meas_π], 1, (0.0, 5.0))
    # set_regime_valuebounds!(m[:ρ_meas_π], 2, (1.0e-8, 5.0))
    m[:ρ_meas_π].valuebounds = (1.0e-8, 5.0)
    set_regime_valuebounds!(m[:σ_meas_π], 2, (1.0e-8, 5.0))

    # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
    # set_regime_val!(m[:ρ_meas_π], 1, 0.)
    # set_regime_val!(m[:ρ_meas_π], 2, 0.2320)
    m[:ρ_meas_π].value = 0.2320
    set_regime_val!(m[:σ_meas_π], 1, 0.)
    set_regime_val!(m[:σ_meas_π], 2, 0.0999)

    # Set prior for standard deviation to be large since we are removing other measurement error
    set_regime_prior!(m[:σ_meas_π], 1, m[:σ_meas_π].prior)
    prior2 = get(m[:σ_meas_π].prior)
    prior2.τ = 0.2
    set_regime_prior!(m[:σ_meas_π], 2, prior2)

    ######
    # Remove iid inflation measurement error
    ######
    rm_iid_pce_meas_err!(m)
end

function ss94!(m)
    ss88!(m)
end

function ss95!(m)
    ss90!(m)
end

function ss96!(m)
    ss92!(m)
end

# Model 93 with higher prior mean
function ss97!(m)
    ss93!(m)
    prior2 = get(m[:σ_meas_π].prior)
    prior2.τ = 0.4
    set_regime_prior!(m[:σ_meas_π], 2, prior2)

    expected_nominal_rates!(m)

end

# Model 97 with mean reversion in biidc shock
function ss98!(m)
    ss97!(m)

    # Note that here in eqcond we liberate rho_biidc - the higher it is, the less negative the rho
    ## Don't do multiple regimes because sigma_biidc is 0 outside Covid
    ## so it will just persist the after effects of Covid which is fine.
end

# 97 but removes subtraction by e_{pi,t-1} in first post-MR period
function ss99!(m)
    ss97!(m)

    # Create new parameter for coefficient of e_{pi,t-1}
    get_setting(m, :model2para_regime)[:meas_π1] = copy(get_setting(m, :model2para_regime)[:ρ_meas_π])

    set_regime_valuebounds!(m[:meas_π1], 1, (0.0, 5.0))
    set_regime_valuebounds!(m[:meas_π1], 2, (0.0, 5.0))
    set_regime_val!(m[:meas_π1], 1, 0.0)
    set_regime_val!(m[:meas_π1], 2, 1.0)
    set_regime_fixed!(m[:meas_π1], 1, true)
    set_regime_fixed!(m[:meas_π1], 2, true)

end

# ss97 w/ estimated AIT parameters
function ss100!(m)
    ss97!(m)
end

# ss100 w/ estimated expected ZLB length in 2020Q4 ## not yet: estimated imperfect cred wts
function ss101!(m)
    ss100!(m)
end

function ss102!(m)
    ss97!(m) #but with change to long run inflation series and no reduction of bps
end



"""
'''
ss103!(m::Model1002)
'''

ss103 builds on a combination of 100 and 97 in simplifying and estimating post covid, as of 05/24. Changes include introducing and estimating a κ_pce/business_cycle parameter, estimating AIT parameters (as in ss100), and simplifying other regime changes made during covid so that we are not estimating regimes on minimal quarters of data. This is only a preliminary test model and will not be used in production.

Implementation by RAs Brian Pacula and Pranay Gundam
"""

function ss103!(m)
    ss100!(m)

    # Covid Shocks changed to turn off one period before they do in ss100

    set_regime_val!(m[:κ_covid], 1, m[:κ_covid].value)
    set_regime_val!(m[:κ_covid], 2, m[:κ_covid].value)

    set_regime_fixed!(m[:κ_covid], 1, true)
    set_regime_fixed!(m[:κ_covid], 2, false)

    set_regime_prior!(m[:κ_covid], 1, m[:κ_covid].prior)
    set_regime_prior!(m[:κ_covid], 2, m[:κ_covid].prior)

    set_regime_valuebounds!(m[:κ_covid], 1, (0.0, 1.0))
    set_regime_valuebounds!(m[:κ_covid], 2, (0.0, 1.0))

    m2p_dict = Dict()
    for i in vcat(1:4, 10:get_setting(m, :n_regimes))
        m2p_dict[i] = 1
    end

    for i in 5:9
        m2p_dict[i] = 2
    end

    get_setting(m, :model2para_regime)[:κ_covid] = m2p_dict

    toggle_regime!(m[:κ_covid], 1)

    get_setting(m, :model2para_regime)[:κ_covid][10] = 1

    # Remove 2020 Q2 and 2020 Q3 Anticipated Covid Shocks

    for i = 4:5
        get_setting(m, :model2para_regime)[:σ_biidc1][i] = 1
    end

    for i = 5:9
        get_setting(m, :model2para_regime)[:σ_biidc][i] = 2
        get_setting(m, :model2para_regime)[:σ_ziid][i] = 2
        get_setting(m, :model2para_regime)[:σ_φ][i] = 2
    end

    # Measurement Error shocks (everything but core pce) go straight back to pre-covid regimes in 2020Q3

    get_setting(m, :model2para_regime)[:σ_gdpdef][4] = 1

    # Standard Shocks: still uncertain but potentially implement a κ_standardcovid (either estimated or fixed it tbd) during 2020Q1 and 2020Q2 rather than estimating a different regime

    for para in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w, :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_π_star]
        for i in 1:get_setting(m, :n_regimes)
            get_setting(m, :model2para_regime)[para][i] = 1
        end
    end


    set_regime_val!(m[:κ_std_bcshocks], 1, m[:κ_std_bcshocks].value)
    set_regime_val!(m[:κ_std_bcshocks], 2, m[:κ_std_bcshocks].value)

    set_regime_fixed!(m[:κ_std_bcshocks], 1, true)
    set_regime_fixed!(m[:κ_std_bcshocks], 2, false)

    set_regime_prior!(m[:κ_std_bcshocks], 1, m[:κ_std_bcshocks].prior)
    set_regime_prior!(m[:κ_std_bcshocks], 2, m[:κ_std_bcshocks].prior)

    set_regime_valuebounds!(m[:κ_std_bcshocks], 1, (0.0, 1.0))
    set_regime_valuebounds!(m[:κ_std_bcshocks], 2, (0.0, 1.0))

    m2p_dict = Dict(1 => 1, 2 => 2, 3 => 2)
    for i in 4:get_setting(m, :n_regimes)
        m2p_dict[i] = 1
    end

    get_setting(m, :model2para_regime)[:κ_std_bcshocks] = m2p_dict

    toggle_regime!(m[:κ_std_bcshocks], 1)

    # Add κ_pce, return model back to pre-covid regimes starting in 2022 Q1, IS THIS ESTIMATED?

    set_regime_val!(m[:κ_pce], 1, m[:κ_pce].value)
    set_regime_val!(m[:κ_pce], 2, m[:κ_pce].value)

    set_regime_fixed!(m[:κ_pce], 1, true)
    set_regime_fixed!(m[:κ_pce], 2, false)

    set_regime_prior!(m[:κ_pce], 1, m[:κ_pce].prior)
    set_regime_prior!(m[:κ_pce], 2, m[:κ_pce].prior)

    set_regime_valuebounds!(m[:κ_pce], 1, (0.0, 1.0))
    set_regime_valuebounds!(m[:κ_pce], 2, (0.0, 1.0))

    m2p_dict = Dict()
    for i in vcat(1:4, 10:get_setting(m, :n_regimes))
        m2p_dict[i] = 1
    end

    for i in 5:9
        m2p_dict[i] = 2
    end

    get_setting(m, :model2para_regime)[:κ_pce] = m2p_dict

    #get_setting(m, :model2para_regime)[:ρ_meas_π][10] = 1
    #get_setting(m, :model2para_regime)[:ρ_meas_π][11] = 1

    for i = 2:9
        get_setting(m, :model2para_regime)[:σ_meas_π][i] = 2
        get_setting(m, :model2para_regime)[:σ_corepce][i] = 2
    end

    for i = 10:get_setting(m, :n_regimes)
        get_setting(m, :model2para_regime)[:σ_meas_π][i] = 1
        get_setting(m, :model2para_regime)[:σ_corepce][i] = 1
    end

    toggle_regime!(m[:κ_pce], 1)

    # Inflation Target tbd


    # Taylor Shocks both cont and ant are as is in either SS97 or SS100, one thing to clear up DO PEOPLE WITH IMPERFECT CRED BELIEFS ON TAYLOR STILL NEED TAYLOR SHOCKS IN THE MODEL TO STAY TRUE TO THEIR BELIEF EXPERIENCE


end


"""
'''
ss104!(m::Model1002)
'''

This subspecification was created in an effort to clean the forecasting process in the post-covid era (currently July 2024), and is based off of ss97.
"""

function ss104!(m)
    # The regimes below are set up from 2020Q1 on and the forecast start must be one of them
    @assert date_forecast_start(m) > Date(2019, 12, 31) "ss104 needs a forecast start of 2020Q1 or later (:date_forecast_start = $(date_forecast_start(m)))"
    ss97!(m)

    # ss64! only creates the post-2019 regimes up to the forecast start, so with a forecast start of
    # 2020Q1 or 2020Q2 the 2020Q2-Q3 regimes are missing and setup_flexait_tempzlb! appends 2020Q4 as
    # regime 3 or 4. The code below (and setup_flexait_tempzlb!) hard-codes 2020Q4 = regime 5, so
    # always create the 2020Q1-Q3 regimes. Forecast starts from 2020Q3 on already have them.
    regime_dates = get_setting(m, :regime_dates)
    if !all(haskey(regime_dates, i) for i in 2:4)
        for i in 2:4
            regime_dates[i] = DSGE.iterate_quarters(Date(2019, 12, 31), i - 1)
        end
        m <= Setting(:regime_dates, regime_dates)
        setup_regime_switching_inds!(m)
    end

    m <= Setting(:cur_model_regime, Dict(map(reverse, collect(get_setting(m, :regime_dates))))[date_forecast_start(m)])

    # The credibility block below ends the regimes at end_tvcred_date, so at a forecast start in or after that quarter
    # the forecast-start regime would also be every later quarter. The Model1002 constructor therefore appends a copy
    # of it after the subspec is built (add_regime_after_forecast_start!). Can be switched off with a custom setting.
    haskey(get_settings(m), :add_regime_after_forecast_start) ||
        (m <= Setting(:add_regime_after_forecast_start, true, "Append a regime after the forecast-start regime if it is the last one"))

    # Hardcoding these because they rarely (and I mean never) change now that we are past the covid era nad have determined the nessesary settings
    sig_condgdp = 2.0
    sig_condcorepce = 1.25
    start_zlb_date = Date(2020, 12, 31)
    end_zlb_date = Date(2021, 12, 31)
    φ_π = 4.
    φ_y = 3.
    Thalf = 10.
    pgap_init = 0.125
    ygap_init = 12.
    ρ_smooth = 0.9
    end_tvcred_level = 1.0
    start_tvcred_date = Date(2020, 12, 31)
    end_tvcred_date = Date(2026, 12, 31)
    tworule_zlb = true
    adjusted_historical_expectations = true
    spd_expect = true
    cond_type = :full
    pgap_ygap_init_date = Date(2020, 6, 30)
    start_tvcred_level = 0.
    endo_zlb = false
    sig_meas_pi = true

    θ = (φ_π = φ_π, φ_y = φ_y, Thalf = Thalf, pgap = pgap_init, ygap = ygap_init, ρ_smooth = ρ_smooth, cred = 1., historical_policy = default_policy())

    qtrs_before_last = DSGE.subtract_quarters(date_forecast_start(m), Date(2019, 12, 31))

    set_regime_vals_fnct = (x, n) -> model2para_covid_set_regime_vals(x, n; start_regime = qtrs_before_last + 1)


    m2p = get_setting(m, :model2para_regime)
    m <= Setting(:remove_rm_t_shocks, 8)
    m <= Setting(:remove_pistar_shocks, 5)


    m2p[:σ_condgdp] = Dict()
    for i in 1:qtrs_before_last
        m2p[:σ_condgdp][i] = 1
    end


    set_regime_val!(m[:σ_condgdp], 1, 0.)
    set_regime_val!(m[:σ_condgdp], 2, sig_condgdp * m[:σ_gdp].value)
    set_regime_fixed!(m[:σ_condgdp], 1, true)
    set_regime_fixed!(m[:σ_condgdp], 2, false)

    m2p[:σ_condcorepce] = Dict()
    for i in vcat(1:qtrs_before_last, qtrs_before_last+2:get_setting(m, :n_regimes))
        m2p[:σ_condcorepce][i] = 1
    end

    set_regime_val!(m[:σ_condcorepce], 1, 0.)
    set_regime_val!(m[:σ_condcorepce], 2, sig_condcorepce * m[:σ_corepce].value)
    set_regime_fixed!(m[:σ_condcorepce], 1, true)
    set_regime_fixed!(m[:σ_condcorepce], 2, false)

    # Setting changes relevant for setting up flexible ait and temporary zero lower bound policies
    setup_flexait_tempzlb!(m, cond_type, start_zlb_date, end_zlb_date, θ; pgap_ygap_init_date = pgap_ygap_init_date,
                           altpolicy = false, skip_altpolicy_state_init = true, uncertain_altpolicy = true,
                           set_regime_vals_fnct = set_regime_vals_fnct,
                           tvcred_dates = (start_tvcred_date, end_tvcred_date), start_tvcred_level = start_tvcred_level,
                           end_tvcred_level = end_tvcred_level,
                           adjusted_historical_expectations = true,
                           spd_expect = true,
                           tworule_zlb = true, endo_zlb = endo_zlb)

    for i in 1:6

        for mreg in 9:get_setting(m, :cur_model_regime)
            get_setting(m, :model2para_regime)[Symbol("σ_ait_r_m$(i)")][mreg] = 2
        end
        for mreg in get_setting(m, :cur_model_regime)+1:get_setting(m, :n_regimes)
            get_setting(m, :model2para_regime)[Symbol("σ_ait_r_m$(i)")][mreg] = 1
        end
    end

    m2p[:σ_condgdp][qtrs_before_last+1] = 2
    m2p[:σ_condcorepce][qtrs_before_last+1] = 2

    para_meas = [:ρ_meas_π, :σ_meas_π, :ρ_corepce, :σ_corepce]
    for p in para_meas
        end_ind = sig_meas_pi ? 10 : 9
        for i in 2:end_ind
            get_setting(m, :model2para_regime)[p][i] = 2
        end
        if p == :ρ_meas_π
            for i in 2:get_setting(m, :n_regimes)
                get_setting(m, :model2para_regime)[p][i] = 2
            end
        end
        if p == :ρ_corepce
            for i in 1:get_setting(m, :n_regimes)
                get_setting(m, :model2para_regime)[p][i] = 1
            end
        end
        if (p != :ρ_meas_π && p != :ρ_corepce)
            for i in end_ind+1:get_setting(m, :n_regimes)
                get_setting(m, :model2para_regime)[p][i] = 1
            end
        end
    end

    # σ_*_prop (anticipated COVID shocks, toggled in eqcond): para regime 2 in 2020Q1 only. With a 2020Q1
    # forecast start, ss64! maps them before the later regimes exist (2020Q1 = para regime 2 is then the
    # last mapping), and setup_flexait_tempzlb! maps every later regime to that last para regime.
    reg_2020Q1 = only([r for (r, d) in get_setting(m, :regime_dates) if d == Date(2020, 3, 31)])
    for pk in (:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop)
        haskey(get_setting(m, :model2para_regime), pk) || continue   # ss64! skips them if :model2para_regime was a custom setting
        get_setting(m, :model2para_regime)[pk] = Dict(r => (r == reg_2020Q1 ? 2 : 1) for r in 1:get_setting(m, :n_regimes))
    end



    # Add settings to speed up computation for estimation
    zlb_start_reg = minimum(collect(keys(get_setting(m, :regime_eqcond_info))))
    altpol_names = [get_setting(m, :regime_eqcond_info)[reg].alternative_policy.key
                    for reg in sort!(collect(keys(get_setting(m, :regime_eqcond_info))))]
    flex_ait_start = findfirst(x -> x == :flexible_ait, altpol_names) + # minus 1 to correctly account for regimes that
        minimum(collect(keys(get_setting(m, :regime_eqcond_info)))) - 1 # have passed since the ZLB started
    m <= Setting(:tvis_information_set, vcat([i:i for i in 1:(zlb_start_reg - 1)],
                                             [i:flex_ait_start for i in zlb_start_reg:flex_ait_start],
                                             [i:i for i in (flex_ait_start + 1):get_setting(m, :n_regimes)]))

    m <= Setting(:baseline_start_reg, [r for (r, d) in get_setting(m, :regime_dates) if d == date_forecast_start(m)][1] + 1)


    if haskey(get_settings(m), :add_ant_markup_shocks_ind) && get_setting(m, :add_ant_markup_shocks_ind) > 0

        m2p = get_setting(m, :model2para_regime)
        m2p_regs = Dict(i => 1 for i in 1:get_setting(m, :n_regimes))
        #Turn on std deviation for anticipated markup shocks on in 2025 Q2 and 3. To be clear, this means that in 2025 Q2 and Q3, we anticipate 1 period ahead mkup shocks to hit in Q3 and Q4. Likewise, 2 period ahead mkup shocks to hit in Q4 and 2026 Q1.The goal of this was to include short run inflation expectations (and a structural shock to support it) given the tariff announcements and ensuing uncertainty that had yet to materialize in hard inflation data up to this point. This allowed the model to better capture the "stagflation"-like dynamics that were pervasive in narratives and judgemental forecasting models of low growth and high inflation.

        @assert get_setting(m, :add_ant_markup_shocks_ind) <= 2 "ss104 only defines when the 1- and 2-quarter-ahead anticipated mark-up shocks are on; :add_ant_markup_shocks_ind = $(get_setting(m, :add_ant_markup_shocks_ind)) would add shocks that are never switched on"

        # Look the regimes up by date, so they stay right if :regime_dates changes. If a date is not
        # the start of a regime (e.g. a forecast origin before 2025), the shocks stay off there.
        ant_markup_reg(d) = begin
            regs = [r for (r, rd) in get_setting(m, :regime_dates) if rd == d]
            isempty(regs) && @warn "ss104: no regime starts on $d, so the anticipated mark-up shocks are off then"
            regs
        end
        ant_markup_on = haskey(get_settings(m), :fix_ant_markup_shocks_0) && !get_setting(m, :fix_ant_markup_shocks_0)
        regs_2025Q2 = ant_markup_on ? ant_markup_reg(Date(2025, 6, 30)) : Int[]
        regs_2025Q3 = ant_markup_on ? ant_markup_reg(Date(2025, 9, 30)) : Int[]

        for r in vcat(regs_2025Q2, regs_2025Q3)
            m2p_regs[r] = 2
        end

        # σ_λ_f$(i) regime 1 = shock off, regime 2 = shock on. When on, the shock's standard deviation is
        # the estimated σ_λ_f (measurement.jl reads it through :ant_markup_σ_from_σ_λ_f), so it follows
        # the mode / posterior draws. The regime-2 value below only marks the shock as on.
        m <= Setting(:ant_markup_σ_from_σ_λ_f, true)
        for i in 1:get_setting(m, :add_ant_markup_shocks_ind)
            set_regime_val!(m[Symbol("σ_λ_f$(i)")], 1, 0.)
            set_regime_val!(m[Symbol("σ_λ_f$(i)")], 2, m[:σ_λ_f].value)

            set_regime_fixed!(m[Symbol("σ_λ_f$(i)")], 1, true)
            set_regime_fixed!(m[Symbol("σ_λ_f$(i)")], 2, true) #For now, maybe we estimate in the future
        end

        # mp_regs_aug = Set the second period ahead anticipated markup shock to 0 for 2025Q3 - Short-term implementation -
        # (on in 2025Q2 only, and only when the shocks are switched on at all)
        m2p_regs_aug = Dict(i => 1 for i in 1:get_setting(m, :n_regimes))
        for r in regs_2025Q2
            m2p_regs_aug[r] = 2
        end

        m2p[:σ_λ_f1] = m2p_regs
        #m2p[:σ_λ_f2] = m2p_regs
        m2p[:σ_λ_f2] = m2p_regs_aug

        m <= Setting(:model2para_regime, m2p)

    end




end

"""
'''
ss114!(m::Model1002)
'''

ss114 is ss104 without the switch to flexible AIT, and hence without imperfect credibility between AIT and
the Taylor rule. It is identical to ss104 through 2020Q3. The realized temporary ZLB is unchanged
(2020Q4-2021Q4, model regimes 5-9, liftoff in 2022Q1 = regime 10), and so are the ZLB lengths agents expect
in each ZLB quarter: 2020Q4 through 2024Q1, 2021Q1-Q2 through 2023Q2, 2021Q3 through 2023Q1 and 2021Q4
through 2022Q1. These beliefs are held with full credibility, with the historical (Taylor) rule after the
expected liftoff. From liftoff on, the historical rule is implemented and perfectly credible.

Implementation: ss104!, then
- of ss104's nine perfectly credible alternative policies (`setup_historical_expectations!`), keep the four
  "expected ZLB length, then Taylor" ones and drop the "then AIT" ones and `two_rule`. Each ZLB regime puts
  weight 1 on its alternative (the same one that has weight 1 - c_t in ss104). The quarter-specific expected
  ZLB lengths still need the uncertain-altpolicy machinery: a single perfect-foresight gensys2 path cannot
  have them, so ss114 keeps `:uncertain_altpolicy` with degenerate (0/1) weights.
- from liftoff on, every `:regime_eqcond_info` entry is the default (Taylor) policy with weight 1 on it.
- the Taylor shocks take their regime-1 values after 2020: the contemporaneous σ_r_m is off for the whole ZLB
  (2020Q4-2021Q4, regimes 5-9, via its regime 2 fixed at 0) and on from liftoff; the anticipated σ_r_m1-6 are on
  in 2021Q4 (regime 9, exempt from the ZLB rule's removal via
  `:zlb_rule_keep_mon_anticipated_shocks_regimes = 9:10`, 2021Q4 and its expected ZLB quarter), off in ZLB regimes 5-8 and in the forecast
  regime after the forecast start.
- the AIT policy shocks (σ_ait_rm, σ_ait_r_m1-6) enter the Taylor rule through ait_rm_t (`:add_taylor_rm`),
  so they are switched off in every regime (mapped to their parameter regime 1, fixed at 0); their regime-2
  values and ρ_ait_rm no longer enter and are fixed at the ss104 defaults.
- the price- and output-gap states and their 2020Q2 initialization observables are not built
  (`init_settings!`), and the AIT gap settings are removed.
"""
function ss114!(m)
    ss104!(m)

    regime_dates = get_setting(m, :regime_dates)
    @assert regime_dates[5] == Date(2020, 12, 31) && regime_dates[9] == Date(2021, 12, 31) && regime_dates[10] == Date(2022, 3, 31) "ss114 expects the ZLB in regimes 5-9 and liftoff in regime 10"
    eqinfo  = get_setting(m, :regime_eqcond_info)
    altpols = get_setting(m, :alternative_policies)
    n_reg   = get_setting(m, :n_regimes)

    # ss104's alternatives: 1 two_rule; 2k / 2k+1 = (expected ZLB length, then AIT / then Taylor)
    expected_keys = [:two_rule, :longzlb_ait, :longzlb_taylor, :longzlb_ait_2021Q1_Q3, :longzlb_taylor_2021Q1_Q3,
                     :longzlb_ait_2020Q4, :longzlb_taylor_2020Q4, :superlongzlb_ait, :superlongzlb_taylor]
    @assert [a.key for a in altpols] == expected_keys "ss114: unexpected ss104 alternative policies $([a.key for a in altpols])"

    # ZLB regime => ss104 index of its "then Taylor" alternative, and the last expected ZLB regime of that alternative
    taylor_alt = Dict(5 => 9, 6 => 7, 7 => 7, 8 => 5, 9 => 3)
    last_zlb   = Dict(9 => 18, 7 => 15, 5 => 14, 3 => 10)   # 2024Q1, 2023Q2, 2023Q1, 2022Q1
    keep = [3, 5, 7, 9]                                      # ss114 alternatives, in this order
    for (r, a) in taylor_alt
        w = eqinfo[r].weights
        @assert eqinfo[r].alternative_policy.key == :zlb_rule && length(w) == length(altpols) + 1 &&
            w[a + 1] == 1 - w[a] && all(iszero, w[setdiff(1:length(w), [a, a + 1])]) "ss114: unexpected ss104 weights in regime $r: $w"
    end
    for a in keep
        info = altpols[a].regime_eqcond_info
        @assert all(info[r].alternative_policy.key == (r <= last_zlb[a] ? :zlb_rule : :default_policy) for r in keys(info)) "ss114: alternative $(altpols[a].key) is not ZLB through regime $(last_zlb[a]), then Taylor"
    end

    # Imperfect awareness with degenerate weights: regime r's beliefs are its alternative, with weight 1
    new_altpols = DSGE.AbstractAltPolicy[altpols[a] for a in keep]
    for r in sort!(collect(keys(eqinfo)))
        w = zeros(length(new_altpols) + 1)
        if r < 10
            w[findfirst(==(taylor_alt[r]), keep) + 1] = 1.0
        else
            eqinfo[r] = DSGE.EqcondEntry(DSGE.default_policy(), w) # the historical rule is implemented ...
            w[1] = 1.0                                             # ... and perfectly credible
        end
        eqinfo[r].weights = w
    end
    @assert sort!(collect(keys(eqinfo))) == collect(5:n_reg)
    m <= Setting(:regime_eqcond_info, eqinfo)
    m <= Setting(:alternative_policies, new_altpols)

    m2p = get_setting(m, :model2para_regime)
    # Taylor-rule shocks at their regime-1 values after 2020 (Marco, 7 Nov):
    # - the contemporaneous one is off for the whole ZLB, 2020Q4-2021Q4 (regimes 5-9), via its regime 2 (fixed at 0),
    #   instead of ss104's :remove_rm_t_shocks = 8 (off from regime 8 on, by Ψ and QQ)
    delete!(get_settings(m), :remove_rm_t_shocks)
    @assert ModelConstructors.regime_val(m[:σ_r_m], 2) == 0.0 && ModelConstructors.regime_fixed(m[:σ_r_m], 2)
    m2p[:σ_r_m] = Dict(r => (5 <= r <= 9 ? 2 : 1) for r in 1:n_reg)
    # - the anticipated ones are on in 2021Q4 (regime 9; they replace ss104's anticipated AIT shocks there): the
    #   ZLB rule keeps them, and their propagation to rm_t, from regime 9 on. In the realized system only regime 9 is
    #   a ZLB regime from then on; in the belief systems the later expected-ZLB quarters also keep the propagation,
    #   so news received in 2021Q4 reaches the expected post-liftoff rate. ZLB regimes 5-8 still remove them.
    m <= Setting(:zlb_rule_keep_mon_anticipated_shocks_regimes, collect(9:last_zlb[3]))   # 9:10 (2021Q4 beliefs: ZLB through regime 10)
    # - anticipated ones off after the forecast-start regime, as ss104 has its anticipated policy shocks there
    for i in 1:n_mon_anticipated_shocks(m)
        @assert ModelConstructors.regime_val(m[Symbol("σ_r_m$i")], 2) == 0.0
        m2p[Symbol("σ_r_m$i")] = Dict(r => (r > get_setting(m, :cur_model_regime) ? 2 : 1) for r in 1:n_reg)
    end

    # AIT policy shocks off everywhere (they would enter the Taylor rule via ait_rm_t); fix what no longer enters
    for k in vcat(:σ_ait_rm, [Symbol("σ_ait_r_m$i") for i in mon_anticipated_ait_shocks(m)])
        @assert ModelConstructors.regime_val(m[k], 1) == 0.0 && ModelConstructors.regime_fixed(m[k], 1)
        m2p[k] = Dict(r => 1 for r in 1:n_reg)
        set_regime_fixed!(m[k], 2, true)
    end
    let p = m[:ρ_ait_rm]
        m <= parameter(p.key, p.value, p.valuebounds, p.transform_parameterization, p.transform, get(p.prior);
                       fixed = true, description = p.description, tex_label = p.tex_label)
    end
    m <= Setting(:model2para_regime, m2p)

    # No AIT gap states in ss114 (init_settings!): drop the AIT gap settings
    for k in (:pgap_type, :ygap_type, :pgap_value, :ygap_value)
        delete!(get_settings(m), k)
    end

    ModelConstructors.toggle_regime!(m.parameters, 1)
end

"""
```
ss115!(m::Model1002)
```

ss115 is ss114 with these restrictions, all in the COVID period (chosen by a Bayes-factor search, route C spec
"re_G2" of work/ss115/sddr). Model regimes: 2 = 2020Q1, 3 = 2020Q2, 4 = 2020Q3, 5 = 2020Q4.
1. No 2020Q4 COVID shocks: σ_φ, σ_ziid and σ_biidc map model regime 5 to their parameter regime 1 (fixed at 0);
   their regime 3 is fixed (unused).
2. No contemporaneous σ_biidc at all: σ_biidc maps model regimes 2-4 to its regime 1 (fixed at 0); regime 2 is
   fixed (unused). The anticipated σ_biidc1 (regime 2, model regimes 4-5) stays free as in ss114.
3. Unscaled: σ_ztil, σ_λ_f, σ_lr, σ_gdi (model regimes 2-3) and σ_gdpdef (2-4) take their pre-COVID (regime-1)
   value; their regime 2 is fixed (unused).
4. One common κ: σ_g, σ_b, σ_μ, σ_λ_w, σ_σ_ω, σ_π_star, σ_tfp, σ_gdp map every model regime to regime 1 (regime 2
   fixed, unused), and their QQ in 2020Q1-Q2 (model regimes 2-3) is (κ σ[1])^2 with κ = κ_std_bcshocks (measurement.jl).
   κ_std_bcshocks: regime 1 fixed at 1.0, regime 2 free (Gamma(4, 1/3), as ss207; bounds (0, 20)); model regimes
   2-3 -> 2, all others -> 1.
Everything else is ss114's.
"""
function ss115!(m)
    ss114!(m)

    n_reg = get_setting(m, :n_regimes)
    regime_dates = get_setting(m, :regime_dates)
    @assert regime_dates[2] == Date(2020, 3, 31) && regime_dates[3] == Date(2020, 6, 30) &&
        regime_dates[4] == Date(2020, 9, 30) && regime_dates[5] == Date(2020, 12, 31) "ss115 expects 2020Q1-Q4 in regimes 2-5"
    m2p = get_setting(m, :model2para_regime)
    rv(k, r) = ModelConstructors.regime_val(m[k], r)
    rf(k, r) = (p = m[k]; haskey(p.regimes, :fixed) && haskey(p.regimes[:fixed], r) ? p.regimes[:fixed][r] : p.fixed)
    # ss114's maps (asserted): r => parameter regime
    covid3  = Dict(r => (r == 1 ? 1 : r <= 4 ? 2 : r == 5 ? 3 : 1) for r in 1:n_reg)   # 1 | 2-4 | 5 | 6+
    std23   = Dict(r => (r in 2:3 ? 2 : 1) for r in 1:n_reg)
    std24   = Dict(r => (r in 2:4 ? 2 : 1) for r in 1:n_reg)
    all1    = Dict(r => 1 for r in 1:n_reg)
    # new Dicts throughout (some m2p entries share one Dict object)

    # 1-2. COVID shocks: off in 2020Q4; σ_biidc off everywhere
    for k in (:σ_φ, :σ_ziid, :σ_biidc)
        @assert Dict(m2p[k]) == covid3 "ss115: unexpected ss114 regime map of $k: $(m2p[k])"
        @assert length(m[k].regimes[:value]) == 3 && rv(k, 1) == 0.0 && rf(k, 1) && !rf(k, 2) && !rf(k, 3) "ss115: unexpected ss114 regimes of $k"
        m2p[k] = k == :σ_biidc ? copy(all1) : Dict(r => (r in 2:4 ? 2 : 1) for r in 1:n_reg)
        set_regime_fixed!(m[k], 3, true)
    end
    set_regime_fixed!(m[:σ_biidc], 2, true)
    @assert Dict(m2p[:σ_biidc1]) == Dict(r => (r in 4:5 ? 2 : 1) for r in 1:n_reg) && !rf(:σ_biidc1, 2) "ss115: unexpected ss114 σ_biidc1"

    # 3-4. standard shocks and measurement errors: COVID value = pre-COVID value (unscaled), or κ times it
    UNSCALED23 = (:σ_ztil, :σ_λ_f, :σ_lr, :σ_gdi)
    KAPPA23    = (:σ_g, :σ_b, :σ_μ, :σ_λ_w, :σ_σ_ω, :σ_π_star, :σ_tfp, :σ_gdp)   # QQ scaled by κ in measurement.jl
    for k in (UNSCALED23..., KAPPA23..., :σ_gdpdef)
        @assert Dict(m2p[k]) == (k == :σ_gdpdef ? std24 : std23) "ss115: unexpected ss114 regime map of $k: $(m2p[k])"
        @assert length(m[k].regimes[:value]) == 2 && !rf(k, 1) && !rf(k, 2) "ss115: unexpected ss114 regimes of $k"
        m2p[k] = copy(all1)
        set_regime_fixed!(m[k], 1, false)                  # creates the :fixed and :valuebounds entries of regime 1 (= p.valuebounds)
        set_regime_fixed!(m[k], 2, true)
    end

    # κ_std_bcshocks (as ss207's, with bounds (0, 20) in regime 2: ss114's COVID/pre-COVID sd ratios are 3-14)
    @assert !haskey(m2p, :κ_std_bcshocks) && !haskey(m.keys, :κ_covid) && !haskey(m.keys, :κ_pce)
    p = m[:κ_std_bcshocks]
    set_regime_val!(p, 1, 1.0)
    set_regime_val!(p, 2, 1.0)
    set_regime_fixed!(p, 1, true)                       # valuebounds (1, 1)
    set_regime_fixed!(p, 2, false)
    set_regime_prior!(p, 1, p.prior)
    set_regime_prior!(p, 2, p.prior)
    set_regime_valuebounds!(p, 2, (0.0, 20.0))
    m2p[:κ_std_bcshocks] = copy(std23)
    m <= Setting(:model2para_regime, m2p)

    ModelConstructors.toggle_regime!(m.parameters, 1)
end

"""
```
ss116!(m::Model1002)
```

ss116 is ss115 plus a transitory shock to TFP growth, and one cleanup:
1. New state z_tr_t = ρ_ztr z_tr_{t-1} + ztr_sh_t (shock sd σ_ztr), which enters the growth rate of the stochastic
   trend one for one (z_t = ... + z_tr_t) and E_t z_{t+1} with coefficient ρ_ztr (eqcond.jl). The state, equation and
   shock are appended after all of ss115's (init_model_indices!). ρ_ztr (BetaAlt(0.5, 0.2), fixed at 0 for now, so
   z_tr is an iid growth shock = a permanent level shift) and σ_ztr (RootInverseGamma(2, 0.10), free) are defined in
   init_parameters!. Both have a single regime: σ_ztr takes the same value in every model regime (unscaled in COVID;
   not among the κ_std_bcshocks shocks).
2. σ_condgdp and σ_condcorepce regime 2 (which enter only the conditioning quarter, after the estimation sample) are
   fixed at their default values (ss104!: sig_condgdp σ_gdp and sig_condcorepce σ_corepce at the defaults).
Everything else is ss115's.
"""
function ss116!(m)
    ss115!(m)

    @assert haskey(m.keys, :ρ_ztr) && haskey(m.keys, :σ_ztr) && isempty(m[:ρ_ztr].regimes) && isempty(m[:σ_ztr].regimes)
    @assert m[:ρ_ztr].fixed && m[:ρ_ztr].value == 0.0 && !m[:σ_ztr].fixed
    m2p = get_setting(m, :model2para_regime)
    @assert !haskey(m2p, :ρ_ztr) && !haskey(m2p, :σ_ztr)
    for k in (:σ_condgdp, :σ_condcorepce)
        p = m[k]
        @assert length(p.regimes[:value]) == 2 && p.regimes[:fixed][1] && !p.regimes[:fixed][2] "ss116: unexpected ss115 regimes of $k"
        set_regime_fixed!(p, 2, true)                    # at its current (default) regime-2 value
    end

    ModelConstructors.toggle_regime!(m.parameters, 1)
end

"""
```
ss119!(m::Model1002)
```

ss119 is ss116 with the measurement error of Fernald (unadjusted) TFP growth in LOG LEVELS instead of growth rates:
    obs_tfp_t = z_t + α/(1-α) (u_t - u_{t-1}) + e_tfp_t - e_tfp_{t-1},   e_tfp_t = ρ_tfp e_tfp_{t-1} + tfp_sh_t,
so the error is mean-reverting in growth rates (ss116: + e_tfp_t, an AR(1) error in the growth rate). This is the
Setting :tfp_me_level (true for ss119 in init_settings!, unless given as a custom setting; see tfp_me_level): the
augmented state e_tfp_t1 (appended after all of ss116's augmented states) with TTT_aug[e_tfp_t1, e_tfp_t] = 1, and
ZZ[obs_tfp, e_tfp_t1] = -1. COVID: unchanged from ss116 (sd of tfp_sh = κ_std_bcshocks σ_tfp in 2020Q1-Q2; ss116
has no separate COVID TFP-error process). Parameters, free slots, priors and regimes are exactly ss116's (σ_tfp
RootInverseGamma(2, 0.10), ρ_tfp BetaAlt(0.5, 0.2)), so an ss116 -> ss119 SMC model bridge has identical layouts
(incremental weight Δφ (loglh_119 - loglh_116)). With Setting(:tfp_me_level, false) ss119 is ss116.
ρ_tfp = 0.9 (Marco, 20 Nov 2026): the system matrices use Setting :tfp_me_rho_fixed (0.9 by default for ss119; see
tfp_me_rho) instead of the ρ_tfp slot, which keeps its ss116 prior BetaAlt(0.5, 0.2) and stays free but does not
enter the likelihood (an exact dummy: the bridge convention for parameters the new model fixes). ss119 with
Setting(:tfp_me_level, false) and Setting(:tfp_me_rho_fixed, NaN) is ss116. ss119f: ρ_tfp actually fixed at 0.9.
"""
function ss119!(m)
    ss116!(m)
    ModelConstructors.toggle_regime!(m.parameters, 1)
end

"""
```
ss119f!(m::Model1002)
```

ss119f is ss119 (the same likelihood, bitwise) with ρ_tfp FIXED at 0.9 (= Setting :tfp_me_rho_fixed, the value
ss119 uses in the system matrices instead of the ρ_tfp slot). The parameter vector and slot layout are ss119's (the
fixed slot stays in the vector), with 1 fewer free slot (75), and the log prior has no ρ_tfp term. For forecasting
with the ss119 posterior: set the ρ_tfp slot of an ss119 cloud to 0.9 and recompute the log prior (loglh unchanged).
"""
function ss119f!(m)
    ss119!(m)
    r = get_setting(m, :tfp_me_rho_fixed)
    @assert !isnan(r) "ss119f: Setting :tfp_me_rho_fixed must be a number"
    p = m[:ρ_tfp]
    @assert isempty(p.regimes) "ss119f: ρ_tfp has regimes"
    m <= parameter(p.key, Float64(r), p.valuebounds, p.transform_parameterization, p.transform, get(p.prior);
                   fixed = true, description = p.description * " (ss119f: fixed at $r = Setting :tfp_me_rho_fixed)",
                   tex_label = p.tex_label)
    ModelConstructors.toggle_regime!(m.parameters, 1)
end

"""
```
ss121!(m::Model1002)
```

ss121 is ss119 (unadjusted Fernald TFP; TFP measurement error in log levels, e_tfp AR(1) coefficient fixed at 0.9
through Setting :tfp_me_rho_fixed, ρ_tfp an exact dummy slot; σ_tfp estimated as in ss119) with two DATA changes:
1. obs_hours uses the fixed-age-weight employment rate (hours_fixed_age_weights; work/hoursadj variant "(2) fixedw"):
   100 log(3 · AWHNONAG · EPWFIX / 100), EPWFIX__hoursfixedw from raw/hoursfixedw_<vint>.csv, instead of
   CE16OV / HP-filtered CNP16OV.
2. obs_tfp is missing (NaN) in 2020Q2 and 2020Q3 (tfp_missing_dates), with the ss119 demeaning unchanged.
Parameters, free slots, priors, regimes, states and system matrices are exactly ss119's (= ss116's parameter
layout), so an ss119 -> ss121 SMC model bridge has identical layouts; the two models use different data.
"""
function ss121!(m)
    ss119!(m)
    ModelConstructors.toggle_regime!(m.parameters, 1)
end

"""
```
ss121f!(m::Model1002)
```

ss121f is ss121 (the same likelihood, bitwise) with ρ_tfp FIXED at Setting :tfp_me_rho_fixed (0.9), as ss119f is to
ss119: same slot layout, 1 fewer free slot (75), no ρ_tfp term in the log prior.
"""
function ss121f!(m)
    ss121!(m)
    r = get_setting(m, :tfp_me_rho_fixed)
    @assert !isnan(r) "ss121f: Setting :tfp_me_rho_fixed must be a number"
    p = m[:ρ_tfp]
    @assert isempty(p.regimes) "ss121f: ρ_tfp has regimes"
    m <= parameter(p.key, Float64(r), p.valuebounds, p.transform_parameterization, p.transform, get(p.prior);
                   fixed = true, description = p.description * " (ss121f: fixed at $r = Setting :tfp_me_rho_fixed)",
                   tex_label = p.tex_label)
    ModelConstructors.toggle_regime!(m.parameters, 1)
end

"""
```
ss123!(m::Model1002)
```

ss123 is ss121 (same data, same states and shocks) WITHOUT the transitory TFP-growth shock z_tr: QQ[ztr_sh] = 0 in
every regime (measurement.jl) and σ_ztr FIXED at 0 (σ_ztr has a single regime, so this is every regime). ρ_ztr is
already fixed at 0 (ss116), so z_tr_t ≡ 0 and no z_tr parameter is left free. The z_tr state, equation and shock stay
in the model, so the parameter vector and the 188-slot layout are ss121's, with 1 fewer free slot (75; ss121: 76).
Bridge form (Setting :ztr_free_dummy = true, a custom setting): σ_ztr keeps ss121's definition (free, prior
RootInverseGamma(2, 0.10)) but does not enter the likelihood (QQ[ztr_sh] = 0 regardless): an exact dummy, so an
ss121 -> ss123 SMC model bridge has identical free slots and priors in both models (σ_ztr is θ1, old-model-only).
"""
function ss123!(m)
    ss121!(m)
    p = m[:σ_ztr]
    @assert isempty(p.regimes) && !p.fixed "ss123: σ_ztr must be a free single-regime parameter in ss121"
    @assert m[:ρ_ztr].fixed && m[:ρ_ztr].value == 0.0 "ss123: ρ_ztr must be fixed at 0"
    m2p = get_setting(m, :model2para_regime)
    @assert !haskey(m2p, :σ_ztr) && !haskey(m2p, :ρ_ztr)
    if !(haskey(get_settings(m), :ztr_free_dummy) && get_setting(m, :ztr_free_dummy))
        m <= parameter(p.key, 0.0, p.valuebounds, p.transform_parameterization, p.transform, get(p.prior);
                       fixed = true, description = p.description * " (ss123: fixed at 0, z_tr switched off)",
                       tex_label = p.tex_label)
    end
    ModelConstructors.toggle_regime!(m.parameters, 1)
end

"""
```
ss123f!(m::Model1002)
```

ss123f is ss123 with ρ_tfp FIXED at Setting :tfp_me_rho_fixed (0.9), as ss121f is to ss121 (the same likelihood,
bitwise): same slot layout, 74 free slots (ss121f: 75). With Setting :ztr_free_dummy = true (the ss121f -> ss123f
bridge form) σ_ztr stays a free exact dummy: 75 free slots, exactly ss121f's.
"""
function ss123f!(m)
    ss123!(m)
    r = get_setting(m, :tfp_me_rho_fixed)
    @assert !isnan(r) "ss123f: Setting :tfp_me_rho_fixed must be a number"
    p = m[:ρ_tfp]
    @assert isempty(p.regimes) "ss123f: ρ_tfp has regimes"
    m <= parameter(p.key, Float64(r), p.valuebounds, p.transform_parameterization, p.transform, get(p.prior);
                   fixed = true, description = p.description * " (ss123f: fixed at $r = Setting :tfp_me_rho_fixed)",
                   tex_label = p.tex_label)
    ModelConstructors.toggle_regime!(m.parameters, 1)
end

"""
'''
ss105!(m::Model1002)
'''

ss105 builds on a combination of subspecs 100 and 104 in simplifying and estimating post covid, as of 08/24. Changes include introducing and estimating a κ_pce/business_cycle parameter, estimating AIT parameters (as in ss100), and simplifying other regime changes made during covid so that we are not estimating regimes on minimal quarters of data.
"""
function ss105!(m)
    ss97!(m)
end

"""
'''
ss110!(m::Model1002)
'''

ss110 is a version of ss10 (pre-covid model) where we remove observed TFP.
"""
function ss110!(m)
    ss10!(m)
end


"""
'''
ss205!(m::Model1002)
'''

ss205 looks to build a simple, barebones version of ss97 but from the ground up. Critically, it does not include AIT.
"""
function ss205!(m)
    ss9!(m)


      ## Set up model regime-switching
    m <= Setting(:regime_switching, true)
    regime_dates = Dict{Int, Date}(1 => date_presample_start(m), 2 => Date(2020, 3, 31))
    n_hist_regimes = DSGE.subtract_quarters(get_setting(m,:date_forecast_start), Date(2019,12,31))
    for i in 2:n_hist_regimes
        regime_dates[i+1] = DSGE.iterate_quarters(Date(2019,12,31), i)
    end
    m <= Setting(:regime_dates, regime_dates)
    m <= Setting(:time_varying_trends, true)
    setup_regime_switching_inds!(m)



    ## Set up regime-switching parameters

    # Need to allow a zero value for sigma_z_p
    m <= parameter(:σ_z_p, 0.1662, (0., 5.), (0., 5.), ModelConstructors.Exponential(), RootInverseGamma(2, 0.10), fixed=false,
                   description="σ_z_p: The standard deviation of the shock to the permanent component of productivity.",
                   tex_label="\\sigma_{z^p}")

    # Populate model2para_regime if it wasn't passed as a custom_setting
    if !haskey(get_settings(m), :model2para_regime) # check if it was set by custom_settings already
        m2p = Dict{Symbol, Dict{Int, Int}}() # initialize model2para_regime dict

        # Standard business cycle shocks
        mode_adj = haskey(get_settings(m), :standard_shocks_mode_adjust) ? get_setting(m, :standard_shocks_mode_adjust) : 1.
        spread_adj = haskey(get_settings(m), :standard_shocks_spread_adjust) ? get_setting(m, :standard_shocks_spread_adjust) : 1.
        for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w,
                   :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_π_star, :σ_lr, :σ_tfp,
                   :σ_gdp, :σ_gdi, :σ_z_p]

            # Allow zero for value bounds
            m[pk].valuebounds                = (0., m[pk].valuebounds[2])
            m[pk].transform_parameterization = (0., m[pk].transform_parameterization[2])

            # Set up m2p
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Update valuebounds based on the mode_adj, spread_adj
            m[pk].valuebounds = (m[pk].valuebounds[1], max(m[pk].valuebounds[end], m[pk].valuebounds[end] * mode_adj * spread_adj))
            m[pk].transform_parameterization = (m[pk].transform_parameterization[1],
                                                max(m[pk].transform_parameterization[2],
                                                    m[pk].transform_parameterization[2] * mode_adj * spread_adj))


            if pk == :σ_z_p
                # Set value, fixed, and prior
                set_regime_val!(m[:σ_z_p], 1, m[:σ_z_p].value)
                set_regime_val!(m[:σ_z_p], 2, 0.)

                # Fix σ_z_p = 0 in para regime 2
                set_regime_fixed!(m[:σ_z_p], 1, false)
                set_regime_fixed!(m[:σ_z_p], 2, true)
            else
                set_regime_val!(m[pk], 1, m[pk].value)
                set_regime_val!(m[pk], 2, mode_adj .* m[pk].value)

                # Re-center priors for parameter regime 2
                set_regime_prior!(m[pk], 1, get(m[pk].prior))
                newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
                newprior.ν = newprior.ν / spread_adj # smaller ν implies larger spread
                newprior.τ = mode_adj * newprior.τ # τ is the mode
                set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
            end
        end

        # Adjust inflation measurement error and monetary policy shocks
        amplify_adj = 10.
        for pk in [:σ_r_m, :σ_gdpdef, :σ_corepce]
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q2 to para regime 2
            m2p[pk][4] = pk == :σ_r_m ? 1 : 2      # inflation measurement error is still high in 2020:Q3
            for i in 5:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1 TODO: check if we want regime 1 or 3
                m2p[pk][i] = 1
            end

            # Set values
            set_regime_val!(m[pk], 1, m[pk].value)
            set_regime_val!(m[pk], 2, amplify_adj .* m[pk].value)

            # Re-center priors for parameter regime 2
            set_regime_prior!(m[pk], 1, get(m[pk].prior))
            newprior = deepcopy(get(m[pk].prior)) # all σ's have RootInverseGamma priors where τ is mode and ν dof.
            newprior.τ = newprior.τ * amplify_adj # To recenter, we just need to adjust mode τ
            set_regime_prior!(m[pk], 2, ModelConstructors.NullablePriorUnivariate(newprior))
        end

        for pk in [Symbol("σ_r_m$i") for i in 1:n_mon_anticipated_shocks(m)]
            # standard deviations should be the same across regimes, so do nothing
        end

        # Contemporaneous COVID-19 shocks
        for pk in [:σ_φ, :σ_ziid, :σ_biidc]
            # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1-Q3 to para regime 2, 2020:Q4 to para regime 3
            m2p[pk] = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2, 5 => 3)
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            if pk == :σ_φ
                set_regime_val!(m[pk], 2, 400.)
                set_regime_val!(m[pk], 3, 4.)
            elseif pk == :σ_ziid
                set_regime_val!(m[pk], 2, 5.)
                set_regime_val!(m[pk], 3, .05)
            else
                set_regime_val!(m[pk], 2, 4.)
                set_regime_val!(m[pk], 3, .04)
            end

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)
            set_regime_fixed!(m[pk], 3, false)
            # Regime-switching priors for regime 3
            for i in 1:2
                set_regime_prior!(m[:σ_φ], i, m[:σ_φ].prior)
                set_regime_prior!(m[:σ_biidc], i, m[:σ_biidc].prior)
                set_regime_prior!(m[:σ_ziid], i, m[:σ_ziid].prior)
            end
            set_regime_prior!(m[:σ_φ], 3, RootInverseGamma(2 * (40.)^2 / 40., sqrt(4.)^2))
            set_regime_prior!(m[:σ_biidc], 3, RootInverseGamma(8.0, 0.0401248))
            set_regime_prior!(m[:σ_ziid], 3, RootInverseGamma(10.0, 0.0501))
        end

        # Anticipated shocks proportional to today's contemporaneous shock
        for pk in [:σ_φ_prop, :σ_ziid_prop, :σ_biidc_prop]
            m2p[pk] = Dict(1 => 1, 2 => 2) # map 1959:Q3-2019:Q4 to parameter regime 1, 2020:Q1 to para regime 2
            for i in 3:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 2.)

            # Fix both shocks
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Anticipated contemporaneous shock
        for pk in [:σ_biidc1]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 2, 5 => 2) # map 1959:Q3-2020:Q2 to parameter regime 1, 2020:Q3-Q4 to para regime 2
            for i in 6:get_setting(m, :n_regimes)  # map 2021:Q1 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 4.)

            # Fix shocks to 0 in para regime 1
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, false)

            # Update valuebounds
            set_regime_valuebounds!(m[pk], 2, (0., 1e2))
            m[pk].transform_parameterization = (0., 1e2)

            # Set prior
            set_regime_prior!(m[pk], 1, regime_prior(m[:σ_biidc], 1))
            set_regime_prior!(m[pk], 2, regime_prior(m[:σ_biidc], 1))

        end
        # pgap and ygap initialization shocks
        for pk in [:σ_pgap, :σ_ygap]
            m2p[pk] = Dict(1 => 1, 2 => 1, 3 => 2) # map 1959:Q3-2020:Q1 to parameter regime 1, 2020:Q2 to para regime 2
            for i in 4:get_setting(m, :n_regimes)  # map 2020:Q3 onward to para regime 1
                m2p[pk][i] = 1
            end

            # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
            set_regime_val!(m[pk], 1, 0.)
            set_regime_val!(m[pk], 2, 20.)

            # Fix shocks to their calibrated values
            set_regime_fixed!(m[pk], 1, true)
            set_regime_fixed!(m[pk], 2, true)
        end

        # Turn some shocks to be fixed to avoid issues
        for pk in [:σ_φ1, :σ_ziid1]
            m[pk].value = 0.
            m[pk].fixed = true
        end

        # Flexible AIT shocks (to initialize the pgap and ygap values)
        m <= Setting(:model2para_regime, m2p)
    end

ModelConstructors.toggle_regime!(m.parameters, 1) # ensure that regimes are toggled to regime 1


#FFR:
#Note, this does nothing! Need AIT for this
expected_nominal_rates!(m)

#Note we do not include any σ_meas_π, ρ_meas_π, etc



end


"""
Subspec 206 builds off subspec 205 but replaces the covid changes with kappas, which are fixed. This can later be generalized to being estimated.

"""

function ss206!(m::Model1002)

    ss205!(m)

    m2p = get_setting(m, :model2para_regime)

    #Fix all standard business cycle shocks to regime 1, so that we only use κ_SBC.
    #Omitting σ_lr, :σ_π_star, :σ_gdp, :σ_gdi, σ_tfp (meas errors)
     for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w,
                   :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_z_p]

         #= m2p[pk] = Dict(i => 1 for i in 1:29) =# # hard-coded 29 breaks once n_regimes >= 30 (forecast start >= 2027Q1)
         m2p[pk] = Dict(i => 1 for i in 1:get_setting(m, :n_regimes))
     end

    #Get rid of regime 3 for all covid parameters:
    covid_dict = Dict(i => 2 for i in 2:7) #Covid parameters in regime 2 from 2020 Q1-2021 Q4, inclusive
    covid_dict[1] = 1
    #= for per in 8:29 =#
    for per in 8:get_setting(m, :n_regimes)
        covid_dict[per] = 1
    end

    for pk in [:σ_biidc, :σ_ziid, :σ_φ]
        m2p[pk] = covid_dict
    end


    #Fix all inflation and inflation target σs to regime 1 so we use κ_pce
    for pk in [:σ_corepce]

         #= m2p[pk] = Dict(i => 1 for i in 1:29) =#
         m2p[pk] = Dict(i => 1 for i in 1:get_setting(m, :n_regimes))
     end



    set_regime_val!(m[:κ_std_bcshocks], 1, m[:κ_std_bcshocks].value)
    set_regime_val!(m[:κ_std_bcshocks], 2, m[:κ_std_bcshocks].value)

    set_regime_fixed!(m[:κ_std_bcshocks], 1, true)
    set_regime_fixed!(m[:κ_std_bcshocks], 2, false)

    set_regime_prior!(m[:κ_std_bcshocks], 1, m[:κ_std_bcshocks].prior)
    set_regime_prior!(m[:κ_std_bcshocks], 2, m[:κ_std_bcshocks].prior)

    set_regime_valuebounds!(m[:κ_std_bcshocks], 1, (0.0, 1.0))
    set_regime_valuebounds!(m[:κ_std_bcshocks], 2, (0.0, 2.0))

    m2p_dict = Dict(1 => 1, 2 => 2, 3 => 2)
    for i in 4:get_setting(m, :n_regimes)
        m2p_dict[i] = 1
    end

    m2p[:κ_std_bcshocks] = m2p_dict

    toggle_regime!(m[:κ_std_bcshocks], 1)

    # Add κ_pce, return model back to pre-covid regimes starting in 2022 Q1. In effect 2020 Q1 - 2021 Q4

    set_regime_val!(m[:κ_pce], 1, m[:κ_pce].value)
    set_regime_val!(m[:κ_pce], 2, m[:κ_pce].value)

    set_regime_fixed!(m[:κ_pce], 1, true)
    set_regime_fixed!(m[:κ_pce], 2, false)

    set_regime_prior!(m[:κ_pce], 1, m[:κ_pce].prior)
    set_regime_prior!(m[:κ_pce], 2, m[:κ_pce].prior)

    set_regime_valuebounds!(m[:κ_pce], 1, (0.0, 1.0))
    set_regime_valuebounds!(m[:κ_pce], 2, (0.0, 2.0))

    m2p_dict = Dict()
    for i in vcat(1, 8:get_setting(m, :n_regimes))
        m2p_dict[i] = 1
    end

    for i in 2:7
        m2p_dict[i] = 2
    end

    m2p[:κ_pce] = m2p_dict




    set_regime_val!(m[:κ_covid], 1, m[:κ_covid].value)
    set_regime_val!(m[:κ_covid], 2, m[:κ_covid].value)

    set_regime_fixed!(m[:κ_covid], 1, true)
    set_regime_fixed!(m[:κ_covid], 2, false)

    set_regime_prior!(m[:κ_covid], 1, m[:κ_covid].prior)
    set_regime_prior!(m[:κ_covid], 2, m[:κ_covid].prior)

    set_regime_valuebounds!(m[:κ_covid], 1, (0.0, 1.0))
    set_regime_valuebounds!(m[:κ_covid], 2, (0.0, 2.0))

    m2p_dict = Dict(1 => 1, 2 => 2, 3 => 2)
    for i in 4:get_setting(m, :n_regimes)
        m2p_dict[i] = 1
    end

    m2p[:κ_covid] = m2p_dict

    toggle_regime!(m[:κ_covid], 1)




end




function ss207!(m)

"""
Continuation of ss206 with additional changes

1) κ_std_bcshocks that scales UP standard business cycle shocks, measurement errors, AND inflation. We use a Γ distribution centered at 1 as the prior
2) κ_covid that scales DOWN covid shocks (σ_biidc, σ_ziid, σ_φ) in later periods from 2020 Q4 - 2021 Q4 to reflect that these shocks were not hitting as hard in these periods. Estimated with prior Uniform(0,1)
3) Regimes for all parameters affected by κ reverted either to 1) precovid regime (κ_std_bcshocks) or 2) early covid regime (κ_covid)
4) Removing AIT (all Taylor, all the time) and no expected FFR Measurement error σ_exp_rm(1:6) (fixed at 0)
5) Alternative specification asserting that std deviation of anticipated covid shocks (σ_biidc1) is equal to the std deviation of contemporaneous shocks (σ_biidc) -- use setting :covid_ant_equal_contemp
6) π_star shocks left in pre-covid regime, but setting used to kill it after 2020 Q4.
"""


        ss205!(m)

    # The gap states remain in the model even though this subspec uses the
    # historical Taylor rule. Give their equations the same default types as
    # the other post-ss62 subspecs, while respecting caller overrides.
    if !haskey(m.settings, :pgap_type)
        m <= Setting(:pgap_type, :flexible_ait)
    end
    if !haskey(m.settings, :ygap_type)
        m <= Setting(:ygap_type, :flexible_ait)
    end

    m2p = get_setting(m, :model2para_regime)
    #= m <= Setting(:covid_ant_equal_contemp, true) =#
    # Default to true, but don't clobber a value passed via custom_settings (applied before init_subspec!)
    if !haskey(m.settings, :covid_ant_equal_contemp)
        m <= Setting(:covid_ant_equal_contemp, true)
    end

    # π_star shocks off from regime 5 (2020 Q4), per docstring item 6. Previously never set for ss207
    # (only ss104 set it), so nopish was always 1 in eqcond. Don't clobber a custom_settings value.
    if !haskey(m.settings, :remove_pistar_shocks)
        m <= Setting(:remove_pistar_shocks, 5)
    end

    #Fix all standard business cycle shocks to regime 1, so that we only use κ_SBC.

     for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w,
                :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_z_p,
                :σ_lr, :σ_gdp, :σ_gdi, :σ_tfp, :σ_gdpdef]

         #= m2p[pk] = Dict(i => 1 for i in 1:29) =# # hard-coded 29 breaks once n_regimes >= 30 (forecast start >= 2027Q1)
         m2p[pk] = Dict(i => 1 for i in 1:get_setting(m, :n_regimes))
     end

    #Get rid of regime 3 for all covid parameters: Regime three is a fossil which was estimated separetely, and we don't want to do that anymore.
    #= covid_dict = Dict(i => 2 for i in 2:7) =# # 2:7 is 2020Q1-2021Q2, not 2021Q4; κ_covid (regimes 5:9) was scaling a zero σ in 2021Q3-Q4
    covid_dict = Dict(i => 2 for i in 2:9) #Covid parameters in regime 2 from 2020 Q1-2021 Q4, inclusive
    covid_dict[1] = 1
    #= for per in 8:29 =#
    for per in 10:get_setting(m, :n_regimes)
        covid_dict[per] = 1
    end

    for pk in [:σ_biidc, :σ_ziid, :σ_φ]
        m2p[pk] = covid_dict
    end


    #Fix all inflation and inflation target σs to regime 1
    #NOTE: :remove_pistar_shocks (Int, set to 5 = 2020 Q4) denotes the regime from which pi_star shocks turn off. For subspec>=207, setting :restore_pistar_post2022=true additionally brings them BACK from regime 10 (2022 Q1); default (unset) leaves them off permanently. (The old name :rm_pi_star was never actually set — a phantom; see eqcond.jl.)
    for pk in [:σ_corepce, :σ_π_star]
         m2p[pk] = Dict(i => 1 for i in 1:get_setting(m, :n_regimes))
    end

    #Kill FFR Measurement Error (Always in reg 1, fixed at 0)
    for i in 1:6
        m2p[Symbol("σ_exp_rm$(i)")] = Dict(i => 1 for i in 1:get_setting(m, :n_regimes))
    end




    ############## KAPPA std_bcshocks ##################
    # Kappa which scales UP the standard deviation of 1) standard business cycle shocks 2) measurement errors on GDP, GDI, GDPDEF, CPI, 10 year rates, etc. from 2020 Q1 to 2020 Q3.

    set_regime_val!(m[:κ_std_bcshocks], 1, m[:κ_std_bcshocks].value)
    set_regime_val!(m[:κ_std_bcshocks], 2, m[:κ_std_bcshocks].value)

    set_regime_fixed!(m[:κ_std_bcshocks], 1, true)
    set_regime_fixed!(m[:κ_std_bcshocks], 2, false)

    set_regime_prior!(m[:κ_std_bcshocks], 1, m[:κ_std_bcshocks].prior)
    set_regime_prior!(m[:κ_std_bcshocks], 2, m[:κ_std_bcshocks].prior)

    set_regime_valuebounds!(m[:κ_std_bcshocks], 1, (0.0, 1.0))
    set_regime_valuebounds!(m[:κ_std_bcshocks], 2, (0.0, 5.0))


    m2p_dict = Dict(1 => 1, 2 => 2, 3 => 2, 4 => 2) #Regime 2 2020 Q1 to 2020 Q3:
    for i in 5:get_setting(m, :n_regimes) #2020 Q4:end
        m2p_dict[i] = 1
    end

    m2p[:κ_std_bcshocks] = m2p_dict

    toggle_regime!(m[:κ_std_bcshocks], 1)


    ############ KAPPA COVID ##########################
    #Kappa which scales DOWN the standard deviation of covid shocks from 2020 Q4 - 2021 Q4. This is fixed at 1 otherwise.

    set_regime_val!(m[:κ_covid], 1, m[:κ_covid].value)
    set_regime_val!(m[:κ_covid], 2, m[:κ_covid].value)

    set_regime_fixed!(m[:κ_covid], 1, true)
    set_regime_fixed!(m[:κ_covid], 2, false)

    set_regime_prior!(m[:κ_covid], 1, m[:κ_covid].prior)
    set_regime_prior!(m[:κ_covid], 2, m[:κ_covid].prior)

    set_regime_valuebounds!(m[:κ_covid], 1, (0.0, 1.0))
    set_regime_valuebounds!(m[:κ_covid], 2, (0.0, 2.0))

    m2p_dict = Dict(1 => 1, 2 => 1, 3 => 1, 4 => 1) #Regime 1 to 2020 Q3:
    for i in 5:9 #2020 Q4: 2021 Q4
        m2p_dict[i] = 2
    end
    for i in 10:get_setting(m, :n_regimes)
        m2p_dict[i] = 1
    end

    m2p[:κ_covid] = m2p_dict
    toggle_regime!(m[:κ_covid], 1)


    ############ INFLATION MEASUREMENT ERROR (re-added from ss97) ##########################
    # Mean-reverting measurement error on GDP deflator and Core PCE inflation (e_meas_π_t - e_meas_π_t1),
    # with AR persistence ρ_meas_π. On 2020 Q1 - 2021 Q4 (σ_meas_π para regime 2), off from 2022 Q1.
    # Same construction as ss305 (ss205 + ss97 features). The iid Core PCE error (σ_corepce) is kept as
    # set above, i.e. rm_iid_pce_meas_err! (ss97) is NOT applied.
    add_meas_pi!(m)
    # ss97 prior on the mean-reverting measurement error (deepcopy so the regime-1 prior isn't mutated too)
    prior2 = deepcopy(get(m[:σ_meas_π].prior))
    prior2.τ = 0.4
    set_regime_prior!(m[:σ_meas_π], 2, prior2)
    toggle_regime!(m[:σ_meas_π], 1)
    toggle_regime!(m[:ρ_meas_π], 1)


    ############ FIX ORPHANED PARAMETER REGIMES ##########################
    # ss207 remaps the σ's above so that some parameter regimes created by ss205! are never used
    # (no model regime maps to them), but they were left free, so the sampler drew them from their
    # priors without affecting the likelihood. Fix them instead of removing them, so the parameter
    # vector keeps its length and existing ss207 draws still load.
    for pk in [:σ_g, :σ_b, :σ_μ, :σ_ztil, :σ_λ_f, :σ_λ_w, :σ_σ_ω, :σ_μ_e, :σ_γ, :σ_z_p,
               :σ_lr, :σ_gdp, :σ_gdi, :σ_tfp, :σ_gdpdef, :σ_corepce, :σ_π_star]
        if haskey(m[pk].regimes, :value) && length(m[pk].regimes[:value]) >= 2
            # set_regime_fixed! creates the :fixed/:valuebounds regime dicts if missing; register
            # regime 1 first (with its current status) or toggle_regime!(p, 1) errors.
            if !haskey(m[pk].regimes, :fixed) || !haskey(m[pk].regimes[:fixed], 1)
                set_regime_fixed!(m[pk], 1, m[pk].fixed)
            end
            set_regime_fixed!(m[pk], 2, true)
        end
    end
    for pk in [:σ_biidc, :σ_ziid, :σ_φ] # regime 3 is no longer mapped to by covid_dict
        if haskey(m[pk].regimes, :value) && length(m[pk].regimes[:value]) >= 3
            set_regime_fixed!(m[pk], 3, true)
        end
    end
    # With :covid_ant_equal_contemp, anticipated biidc uses σ_biidc (measurement.jl), so σ_biidc1 is unused
    if get_setting(m, :covid_ant_equal_contemp) &&
        haskey(m[:σ_biidc1].regimes, :value) && length(m[:σ_biidc1].regimes[:value]) >= 2
        set_regime_fixed!(m[:σ_biidc1], 2, true)
    end
    # κ_pce is defined for ss207 (m1002.jl) but only used by ss206
    m[:κ_pce].fixed = true

end






"""

ss305 is a proof of concept of ss205. In order to validate the construction, I should be able to build the same model as ss97 in the limit of not removing anything. This is tested below

"""

function ss305!(m)

    ss205!(m)



    ## Default settings for flexible AIT rule
    m <= Setting(:pgap_type, :flexible_ait)
    m <= Setting(:pgap_value, 0.)
    m <= Setting(:ygap_type, :flexible_ait)
    m <= Setting(:ygap_value, 12.)

    m <= Setting(:ait_Thalf, 10.)
    m <= Setting(:gdp_Thalf, 10.)
    m <= Setting(:flexible_ait_ρ_smooth, 0.)
    m <= Setting(:flexible_ait_φ_π, 6.)
    m <= Setting(:flexible_ait_φ_y, 6.)




    #Add meas error for pi (ss87)
    add_meas_pi!(m)



    #Establish mean reverting meas error things (ss93)
    # Set regime value bounds
    # set_regime_valuebounds!(m[:ρ_meas_π], 1, (0.0, 5.0))
    set_regime_valuebounds!(m[:σ_meas_π], 1, (0.0, 5.0))
    # set_regime_valuebounds!(m[:ρ_meas_π], 2, (1.0e-8, 5.0))
    m[:ρ_meas_π].valuebounds = (1.0e-8, 5.0)
    set_regime_valuebounds!(m[:σ_meas_π], 2, (1.0e-8, 5.0))

    # Set values (priors are set already unless regime-switching is desired in 2020:Q4)
    # set_regime_val!(m[:ρ_meas_π], 1, 0.)
    # set_regime_val!(m[:ρ_meas_π], 2, 0.2320)
    m[:ρ_meas_π].value = 0.2320
    set_regime_val!(m[:σ_meas_π], 1, 0.)
    set_regime_val!(m[:σ_meas_π], 2, 0.0999)

    # Set prior for standard deviation to be large since we are removing other measurement error
    set_regime_prior!(m[:σ_meas_π], 1, m[:σ_meas_π].prior)
    prior2 = get(m[:σ_meas_π].prior)
    prior2.τ = 0.2
    set_regime_prior!(m[:σ_meas_π], 2, prior2)

    ######
    # Remove iid inflation measurement error
    ######
    rm_iid_pce_meas_err!(m)

    #ss97 change (higher prior mean) on mean reverting measurement error
     prior2 = get(m[:σ_meas_π].prior)
    prior2.τ = 0.4
    set_regime_prior!(m[:σ_meas_π], 2, prior2)

    #expected_nominal_rates!(m)





end
