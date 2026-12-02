using Dates

const stage = ARGS[1]
const setup = ARGS[2]
const repetition = parse(Int, ARGS[3])
const root = @__DIR__
const envdir = joinpath(root, "run", setup, "env")
const results = joinpath(root, "run", "measurements.tsv")

function record(value; detail = "")
    open(results, "a") do io
        println(io, join((stage, setup, repetition, round(value; digits = 6),
                          get(ENV, "HOSTNAME", ""), Dates.format(now(), dateformat"yyyy-mm-ddTHH:MM:SS"), detail), '\t'))
    end
    println("RESULT ", stage, " ", setup, " ", repetition, " ", value, " s ", detail)
    flush(stdout)
end

if stage == "precompile"
    using Pkg
    t = time_ns()
    Pkg.precompile(; strict = setup == "B")
    record((time_ns() - t) / 1e9)
elseif stage == "using"
    t = time_ns()
    @eval using DSGE
    cache = Base.pkgorigins[Base.PkgId(DSGE)].cachepath
    setup == "B" && cache === nothing && error("B loaded DSGE from source after precompile")
    record((time_ns() - t) / 1e9; detail = "cache=$(cache === nothing ? "none" : cache)")
elseif stage == "model"
    using DSGE
    t = time_ns()
    model = Model1002("ss104")
    record((time_ns() - t) / 1e9; detail = "parameters=$(length(model.parameters))")
elseif stage == "workers"
    include(joinpath(root, "workers.jl"))
elseif stage == "likelihood"
    using DSGE
    model = Model1002("ss104")
    theta = [p.value for p in model.parameters]
    sys = compute_system(model)
    nT = DSGE.subtract_quarters(date_forecast_start(model), date_presample_start(model))
    data = fill(NaN, n_observables(model), nT)
    for (j, key) in enumerate((:obs_gdp, :obs_corepce, :obs_hours))
        row = model.observables[key]
        data[row, :] .= sys[1, :DD][row] .+ 0.1 .* sin.(j .* (1:nT))
    end
    value = likelihood(model, data)
    isfinite(value) || error("Nonfinite likelihood: $value")
    open(joinpath(root, "run", "likelihood_$setup.txt"), "w") do io
        println(io, "theta=", repr(theta))
        println(io, "likelihood=", repr(value))
        println(io, "bits=", bitstring(value))
    end
    println("LIKELIHOOD ", setup, " ", repr(value), " ", bitstring(value))
else
    error("Unknown stage: $stage")
end
