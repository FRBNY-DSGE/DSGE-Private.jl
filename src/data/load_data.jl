"""
```
load_data(m::AbstractDSGEModel; cond_type::Symbol = :none, try_disk::Bool = true,
          verbose::Symbol=:low, check_empty_columns::Bool = true,
          summary_statistics::Symbol = :low, add_vals = (false, Date(2020,12,31)),
          fomc_dates::Vector{Int64} = Vector{Int64}(), builtin_mods::Vector{Symbol} = [],
          custom_mods::Vector{Function} = [], cm_ffr::DataFrame = DataFrame(),
          recreate_data = false)
```

Create a DataFrame with all data series for this model, fully transformed.

First, check the disk to see if a valid dataset is already stored in `inpath(m, \"data\")`. A
dataset is valid if every series in `m.observable_mappings` is present and the entire sample is
contained (from `date_presample_start` to `date_mainsample_end`. If no valid dataset is
already stored, the dataset will be recreated. This check can be eliminated by passing
`try_disk=false`.

If the dataset is to be recreated, in a preliminary stage,
intermediate data series as specified in `m.observable_mappings` are
loaded in levels using `load_data_levels`. See `?load_data_levels` for
more details.

Then, the series in levels are transformed as specified in `m.observable_mappings`. See
`?transform_data` for more details.

If `m.testing` is false, then the resulting DataFrame is saved to disk as `data_<yymmdd>.csv`.
The data are then returned to the caller.

The keyword `check_empty_columns` throws an error whenever a column is completely empty
in the loaded data set if it is set to true.

The keyword `summary_statistics` prints out a variety of summary statistics
on the loaded data. When set to :low, we print only the number of
missing/NaNs for each data series. When set to :high, we also print
means and standard deviations.

Additionally, `builtin_mods` takes in a list of symbols which determine what DataFrame modification
functions we want to use from the `manual_data_adjustments.jl` file.

`custom_mods` on the other hand takes in a list of functions that map the model object and
DataFrame back to a DataFrame. This allows the user to have more flexibility with merging their
personal data loading and transforming routines with DSGE.jl.

`cm_ffr` is passed on to `post_covid_data_mods` (with `builtin_mods = [:post_covid]`). It is the
6 Apr 2022 market-implied FFR curve used only for the 2022Q2 forecast, and it has no effect
here because `load_data` does not set `add_22Q1_ffr` (see `?post_covid_data_mods`). The keyword
is kept for backward compatibility.
"""
function load_data(m::AbstractDSGEModel; cond_type::Symbol = :none, try_disk::Bool = true,
                   verbose::Symbol=:low, check_empty_columns::Bool = true,
                   summary_statistics::Symbol = :low, add_vals = (false, Date(2020,12,31)),
                   fomc_dates::Vector{Int64} = Vector{Int64}(),
                   builtin_mods::Vector{Symbol} = Vector{Symbol}(),
                   custom_mods::Vector{Any} = [], cm_ffr::DataFrame = DataFrame(),
                   recreate_data = false)


    # Check if already downloaded
    if try_disk && has_saved_data(m; cond_type=cond_type)
        filename = get_data_filename(m, cond_type)
        print(verbose, :low, "Reading dataset $(filename) from disk...")
        df = read_data(m; cond_type = cond_type, check_empty_columns = check_empty_columns)
        # A cached dataset must also pass check_data (empty, stale or late-starting core
        # series); otherwise it is recreated, which then stops with check_data's error
        # if the raw data are still bad
        if isvalid_data(m, df; cond_type = cond_type, check_empty_columns = check_empty_columns) &&
           passes_check_data(m, df)
            println(verbose, :low, "dataset from disk valid")
        #= Old: the cached path never ran check_data
        if isvalid_data(m, df; cond_type = cond_type, check_empty_columns = check_empty_columns)
            println(verbose, :low, "dataset from disk valid")
        =#
        else
            println(verbose, :low, "dataset from disk not valid")
            recreate_data = true
        end
    else
        recreate_data = true
    end

    # Download routines
    if recreate_data
        println(verbose, :low, "Creating dataset...")

        # SPD survey expectations: make spd_<vint>.csv from spd_raw_<vint>.csv before
        # load_data_levels reads it for the in-sample obs_exp_nominalrate rows, so that
        # the in-sample rows and the conditional rows below come from the same file. (Before,
        # the file was written only in the conditional block, after load_data_levels: on the
        # first build of a new vintage the in-sample survey rows were empty.)
        # When the survey expectations are not conditional observables, an existing spd_<vint>.csv
        # is never rewritten; a missing one is made only if fomc_dates are given (as the
        # conditional block needs them for the same file).
        spd_raw_file = inpath(m, "raw", "spd_raw_$(data_vintage(m)).csv")
        spd_file     = inpath(m, "raw", "spd_$(data_vintage(m)).csv")
        use_cond_spd = any(occursin.("obs_exp_nominalrate", string.(vcat(cond_semi_names(m), cond_full_names(m)))))
        make_spd = use_cond_spd || (!isempty(expected_ffr(m)) && !isfile(spd_file) &&
                                    isfile(spd_raw_file) && !isempty(fomc_dates))
        if make_spd
            spd_data = CSV.read(spd_raw_file, DataFrame, copycols = true)
            # Transform into usable form
            spd_data = transform_spd_data(spd_data, fomc_dates = fomc_dates)
            CSV.write(spd_file, spd_data)
        elseif !isempty(expected_ffr(m)) && !isfile(spd_file)
            @warn "$spd_file not found and not made (needs $spd_raw_file and fomc_dates): the survey expectations obs_exp_nominalrate will be missing"
        end

        levels = load_data_levels(m; verbose=verbose, add_vals = add_vals)

        if cond_type in [:semi, :full]
            cond_levels = load_cond_data_levels(m; verbose=verbose)
            levels, cond_levels = reconcile_column_names(levels, cond_levels)
            levels = vcat(levels, cond_levels)
        end
        df = transform_data(m, levels; cond_type=cond_type, verbose=verbose)

        # Conditional OIS data
        if :obs_nominalrate1 in cond_semi_names(m) || :obs_nominalrate1 in cond_full_names(m)
            ois_data = CSV.read(inpath(m, "raw", "ois_$(data_vintage(m)).csv"), DataFrame, copycols = true)
            dates = DSGE.get_quarter_ends(iterate_quarters(date_mainsample_end(m), 1), date_conditional_end(m))
            n_cond = length(dates)

            ois_data_want = ois_data[date_mainsample_end(m) .< ois_data[!, :date] .<= date_conditional_end(m), [Symbol("ant$i") for i in 1:n_mon_anticipated_shocks(m)]]

            df[date_mainsample_end(m) .< df[!, :date] .<= date_conditional_end(m), [Symbol("obs_nominalrate$i") for i in 1:n_mon_anticipated_shocks(m)]] .= Matrix{Float64}(ois_data_want)
        end

        # Conditional SPD Data
        # (spd_data was read, transformed and written to spd_<vint>.csv above)
        if use_cond_spd
            dates = DSGE.get_quarter_ends(iterate_quarters(date_mainsample_end(m), 1), date_conditional_end(m))
            n_cond = length(dates)

            spd_data_want = spd_data[date_mainsample_end(m) .< spd_data[!, :date] .<= date_conditional_end(m), [Symbol("exp_ant$i") for i in expected_ffr(m)]]


            df[date_mainsample_end(m) .< df[!, :date] .<= date_conditional_end(m), [Symbol("obs_exp_nominalrate$i") for i in expected_ffr(m)]] .= Matrix{Float64}(spd_data_want)
        end

        # Ensure that only appropriate rows make it into the returned DataFrame.
        start_date = date_presample_start(m)
        end_date   = if cond_type in [:semi, :full]
            date_conditional_end(m)
        else
            date_mainsample_end(m)
        end
        df = df[start_date .<= df[!,:date] .<= end_date, :]

        missing_cond_vars!(m, df; cond_type = cond_type,
                           check_empty_columns = check_empty_columns)

        # check that dataset is valid. Missing observables or main-sample dates (or gaps)
        # are an error and nothing is saved; conditional rows that do not reach
        # date_conditional_end only warn, as before
        isvalid_data(m, df; cond_type = :none, check_empty_columns = check_empty_columns) ||
            error("Created dataset for vintage $(data_vintage(m)) is not valid (see the messages above); not saving it.")
        if cond_type in [:semi, :full] &&
           !isvalid_data(m, df; cond_type = cond_type, check_empty_columns = check_empty_columns)
            @warn "Created dataset for vintage $(data_vintage(m)) does not cover the conditional period through $(date_conditional_end(m))"
        end
        #= Old: the result was discarded, so an invalid dataset was saved and returned
        isvalid_data(m, df; cond_type = cond_type, check_empty_columns = check_empty_columns)
        =#

        # Stop on gaps/stale series in the core observables (before anything is saved)
        allow_data_gaps(m) || check_data(m, df)

        if !m.testing
            save_data(m, df; cond_type=cond_type)
        end
        println(verbose, :low, "dataset creation successful")

        # print summary statistics
        if summary_statistics == :low || summary_statistics == :high
            str_nondate_names = [string(name) for name in propertynames(df[:,2:end])]
            freq_nan_empty = zeros(size(df,2) - 1)
            for (colnum, name) in enumerate(propertynames(df[:,2:end]))
                is_missing_in_col = ismissing.(df[!,name])
                is_nan_in_col = isnan.(df[!,name][.!is_missing_in_col])
                n_miss = count(is_missing_in_col)
                n_nan  = count(is_nan_in_col)
                freq_nan_empty[colnum] = (n_nan + n_miss) / length(is_missing_in_col)
                println("$(name), Frequency of missing/NaNs: $(freq_nan_empty[colnum])")
                if summary_statistics == :high
                    colmean = mean(df[!,name][.!is_missing_in_col][.!is_nan_in_col])
                    colstd  = std(df[!,name][.!is_missing_in_col][.!is_nan_in_col])
                    println("$(name), Column Mean: $(colmean)")
                    println("$(name), Standard deviation: $(colstd)")
                end
            end
        end
    end

    # DSGE in-built adjustments to the dataframe.
    for mod in builtin_mods
        if mod == :post_covid
            df = post_covid_data_mods(m, df, cond_type, fomc_dates; cm_ffr)
        end
        if mod == :pgbpid_estim
            df = ss104_estimation(df)
        end
    end

    # Custom adjustments to the dataframe
    for func in custom_mods
        df = func(m, df)
    end

    return df
end

"""
```
load_data_levels(m::AbstractDSGEModel; verbose::Symbol=:low)
```

Load data in levels by appealing to the data sources specified for the model. Data from FRED
is loaded first, by default; then, merge other custom data sources.

Check on disk in `inpath(m, \"data\")` datasets, of the correct
vintage, corresponding to the ones required by the entries in
`m.observable_mappings`. Load the appropriate data series (specified
in `m.observable_mappings[key].input_series`) for each data source.

To accomodate growth rates and other similar transformations, more rows of data may be
downloaded than otherwise specified by the date model settings. (By the end of the process,
these rows will have been dropped.)

Data from FRED (i.e. the `:fred` data source) are treated separately. These are downloaded
using `load_fred_data`. See `?load_fred_data` for more details.

Data from non-FRED data sources are read from disk, verified, and merged.
"""
function load_data_levels(m::AbstractDSGEModel; verbose::Symbol=:low,
                          add_vals = (false,Date(2020,12,31)))
    # Start two quarters further back than `start_date` as we need these additional
    # quarters to compute differences.
    start_date = date_presample_start(m) - Dates.Month(6)
    end_date = date_mainsample_end(m)

    # Parse m.observable_mappings for data series
    data_series = parse_data_series(m)

    # Load FRED data
    df = load_fred_data(m; start_date=firstdayofquarter(start_date),
                        end_date=end_date, verbose=verbose)

    if add_vals[1]
        temp2 = CSV.read(get_setting(m, :cond_filename), DataFrame)
        for k in names(temp2)[2:end]
            if k in names(df)
                df[!, k][df[!, :date] .== add_vals[2]] .= temp2[1, k]
            end
        end
    end

    # Set ois series to load
    if n_mon_anticipated_shocks(m) > 0
        if get_setting(m, :rate_expectations_source) == :ois
            data_series[:OIS] = [Symbol("ant$i") for i in 1:n_mon_anticipated_shocks(m)]
        elseif get_setting(m, :rate_expectations_source) == :bluechip
            data_series[:bluechip] = [Symbol("ant$i") for i in 1:n_mon_anticipated_shocks(m)]
        end
    end
    try
        if n_z_anticipated_shocks(m) > 0
            data_series[:Z] = [Symbol("z$i") for i in 1:n_z_anticipated_shocks(m)]
        end
    catch err
        if isa(err, KeyError)
            nothing
        else
            rethrow(err)
        end
    end

    # Set SPD expected FFR to load
    if !isempty(expected_ffr(m))
        data_series[:SPD] = [Symbol("exp_ant$i") for i in expected_ffr(m)]
    end

    # For each additional source, search for the file with the proper name. Open
    # it, read it in, and merge it with fred_series

    vint = data_vintage(m)

    for source in keys(data_series)

        # Check that this source is actually used
        mnemonics = data_series[source]
        if isempty(mnemonics)
            @warn "No series were specified from $(string(source))"
            continue
        end

        # Skip FRED sources, which have already been handled
        # Conditional data are handled in `load_cond_data_levels`
        if source in [:FRED, :conditional]
            continue
        end

        # Read and merge data from this source
        file = inpath(m, "raw", "$(lowercase(string(source)))_$vint.csv")

        # Haver levels replaced the FRED pull (Oct 2026) and use the same column names.
        # Without haver_<vint>.csv (older and realtime vintages), load the same series the
        # old way: fred_<vint>.csv, or the FRED/ALFRED API at this vintage. FRED's
        # BAMLC8A0C15PYEY only has 3 years of history from Apr 2026 on, so those vintages
        # fail the gap check below; make haver_<vint>.csv with backfill_haver_from_fred
        # (proc/data/data_automation/pull_haver_levels.jl).
        #= if source == :HAVER && !isfile(file) && isfile(inpath(m, "raw", "fred_$vint.csv"))
            @warn "$file not found; using $(inpath(m, "raw", "fred_$vint.csv")) instead"
            file = inpath(m, "raw", "fred_$vint.csv")
        end =#
        if source == :HAVER && !isfile(file)
            @warn "$file not found; loading the Haver series from fred_$vint.csv / the FRED API instead"
            addl_data = load_fred_data(m; start_date = firstdayofquarter(start_date),
                                       end_date = end_date, verbose = verbose, mnemonics = mnemonics)
            df = isdefined(DataFrames, :outerjoin) ? outerjoin(df, addl_data, on = :date) :
                join(df, addl_data, on = :date, kind = :outer)
            continue
        end

        if isfile(file)
            println(verbose, :low, "Reading data from $file...")

            # Read in dataset and check that the file contains data for the proper dates
            addl_data = CSV.read(file, DataFrame, copycols = true)

            # Convert dates from strings to quarter-end dates for date arithmetic
            format_dates!(:date, addl_data)

            # Warn on sources with incomplete data; missing data will be replaced with missing
            # during merge.
            if !in(lastdayofquarter(start_date), addl_data[!,:date]) ||
                !in(lastdayofquarter(end_date), addl_data[!,:date])

                @warn "$file does not contain the entire date range specified; missings used."
            end

            # Make sure each mnemonic that was specified is present
            for series in mnemonics
                if !in(series, propertynames(addl_data))
                    error("$(string(series)) is missing from $file.")
                end
            end

            # Extract just the columns and rows of the dataset we want, and merge them with
            # data
            cols = [:date; mnemonics]
            rows = start_date .<= addl_data[!,:date] .<= end_date

            addl_data = addl_data[rows, cols]
            if isdefined(DataFrames, :outerjoin)
                df = outerjoin(df, addl_data, on=:date)
            else
                df = join(df, addl_data, on=:date, kind = :outer)
            end
        else
            # If series not found, use all missings
            addl_data = try
                DataFrame(fill(missing, (size(df,1), length(mnemonics))), :auto)
            catch
                DataFrame(fill(missing, (size(df,1), length(mnemonics)))) ## Backward compat w/ old DataFrames.jl
            end
            if isdefined(DataFrames, :rename!)
                rename!(addl_data, mnemonics)
            else
                names!(addl_data, mnemonics)
            end
            df = hcat(df, addl_data)
            @warn "$file was not found; missings used"
        end
    end

    sort!(df, :date)

    # print population level data to a file
    if !m.testing
        filename = inpath(m, "raw", "population_data_levels_$vint.csv")
        mnemonic = parse_population_mnemonic(m)[1]
        if !isnull(mnemonic) && get(mnemonic) ∈ names(df)
            CSV.write(filename, df[!,[:date, get(mnemonic)]])
        end
    end
    return df
end

"""
```
load_cond_data_levels(m::AbstractDSGEModel; verbose::Symbol=:low)
```

Check on disk in `inpath(m, \"cond\")` for a conditional dataset (in levels) of the correct
vintage and load it.

The following series are also loaded from `inpath(m, \"raw\")` and either
appended or merged into the conditional data:

- The last period of (unconditional) data in levels
  (`data_levels_<yymmdd>.csv`), used to calculate growth rates
- The first period of forecasted population
  (`population_forecast_<yymmdd>.csv`), used for per-capita calculations
"""
function load_cond_data_levels(m::AbstractDSGEModel; verbose::Symbol=:low)

    # Prepare file name
    cond_vint = cond_vintage(m)
    cond_idno = lpad(string(cond_id(m)), 2, string(0)) # print as 2 digits
    file = inpath(m, "cond", "cond_cdid=" * cond_idno * "_cdvt=" * cond_vint * ".csv")

    if isfile(file)
        println(verbose, :low, "Reading conditional data from $file...")

        # Read data
        cond_df = CSV.read(file, DataFrame, copycols = true)
        format_dates!(:date, cond_df)

        date_cond_end = cond_df[end, :date]

        # Use population forecast as population data
        population_forecast_file = inpath(m, "raw", "population_forecast_" * data_vintage(m) * ".csv")
        if isfile(population_forecast_file) && !isnull(get_setting(m, :population_mnemonic))
            pop_forecast = CSV.read(population_forecast_file, DataFrame, copycols = true)

            population_mnemonic = get(parse_population_mnemonic(m)[1])
            rename!(pop_forecast, :POPULATION =>  population_mnemonic)
            # na2nan!(pop_forecast) # Removed b/c DataFrames uses missing instead of NA, and missings are already handled
            format_dates!(:date, pop_forecast)

            cond_df = if isdefined(DataFrames, :leftjoin) # left joins using `join` is deprecated in DataFrames v0.21 (and higher)
                leftjoin(cond_df, pop_forecast, on = :date)
            else
                join(cond_df, pop_forecast, on = :date, kind = :left)
            end

            # Turn NAs into NaNs
            # na2nan!(cond_df) # Removed b/c DataFrames uses missing instead of NA, and missings are already handled

            # Make sure the data is ordered by the date
            sort!(cond_df, :date)

            return cond_df
        else
            error("Population forecast data in $population_forecast_file not found, but required to load conditional data")
        end
    else
        # If series not found, throw an error
        error("Conditional data in $file not found")
    end
end

"""
```
save_data(m::AbstractDSGEModel, df::DataFrame; cond_type::Symbol = :none)
```

Save `df` to disk as CSV. File is located in `inpath(m, \"data\")`.
"""
function save_data(m::AbstractDSGEModel, df::DataFrame; cond_type::Symbol = :none)
    filename = get_data_filename(m, cond_type)
    CSV.write(filename, df)
end

"""
```
has_saved_data(m::AbstractDSGEModel; cond_type::Symbol = :none)
```

Determine if there is a saved dataset on disk for the required vintage and
conditional type.
"""
function has_saved_data(m::AbstractDSGEModel; cond_type::Symbol = :none)
    filename = get_data_filename(m, cond_type)
    return isfile(filename)
end

"""
```
read_data(m::AbstractDSGEModel; cond_type::Symbol = :none)
```

Read CSV from disk as DataFrame. File is located in `inpath(m, \"data\")`.
"""
function read_data(m::AbstractDSGEModel; cond_type::Symbol = :none, check_empty_columns::Bool = true)
    filename = get_data_filename(m, cond_type)
    df       = CSV.read(filename, DataFrame, copycols = true)

    # Convert date column from string to Date
    df[!,:date] = map(Date, df[!,:date])

    missing_cond_vars!(m, df; cond_type = cond_type, check_empty_columns = check_empty_columns)

    return df
end

"""
```
isvalid_data(m::AbstractDSGEModel, df::DataFrame; cond_type::Symbol = :none,
    check_empty_columns::Bool = true)
```

Return if dataset is valid for this model, ensuring that all observables are contained and
that all quarters between the beginning of the presample and the end of the mainsample are
contained. Also checks to make sure that expected interest rate data is available if `n_mon_anticipated_shocks(m) > 0`.
"""
function isvalid_data(m::AbstractDSGEModel, df::DataFrame; cond_type::Symbol = :none,
                      check_empty_columns::Bool = true)
    valid = true

    # Ensure that every series in m_series is present in df_series
    m_series = collect(keys(m.observable_mappings))
    df_series = propertynames(df)
    coldiff = setdiff(m_series, df_series)
    valid = valid && isempty(coldiff)
    if !isempty(coldiff)
        println("Columns of 'df' do not match expected.")
        println(coldiff)
    end

    # Ensure the dates between date_presample_start and date_mainsample_end are contained.
    actual_dates = df[!,:date]

    start_date = date_presample_start(m)
    end_date   = if cond_type in [:semi, :full]
        date_conditional_end(m)
    else
        date_mainsample_end(m)
    end
    expected_dates = get_quarter_ends(start_date, end_date)
    datesdiff = setdiff(expected_dates, actual_dates)

    valid = valid && isempty(datesdiff)
    if !isempty(datesdiff)
        println("Dates of 'df' do not match expected.")
        println(datesdiff)
    end

    # Ensure that no series is all missing or NaNs
    if check_empty_columns
        empty_cols = Vector{String}(undef,0)
        for name in setdiff(propertynames(df), [:date])
            is_missing_in_col = ismissing.(df[!, name])
            is_nan_in_col = isnan.(df[!, name][.!is_missing_in_col])
            if sum(vcat(is_missing_in_col, is_nan_in_col)) == length(df[!, name])
                push!(empty_cols, string(name) * ", ")
            end
        end
        as_str = join(empty_cols)
        if !isempty(empty_cols)
            error("Column(s) $(as_str[1:end-2]) have only NaNs and/or missings.")
        end
    else
        for col in setdiff(propertynames(df), [:date])
            if all(ismissing.(df[!,col]))
                @warn "df[$col] is all missing."
            else
                not_missing_inds = .!(ismissing.(df[!, col]))
                if all(isnan.(df[not_missing_inds, col]))
                    @warn "df[$col] is entirely NaNs and/or missings."
                end
            end
        end
    end

    # Warn about gaps strictly inside a series (NaNs/missings between its first and last
    # observed values). Trailing NaNs from publication lags are not flagged.
    #= for col in intersect(m_series, df_series)
        is_obs  = map(x -> !ismissing(x) && !isnan(x), df[!, col])
        obs_ind = findall(is_obs)
        isempty(obs_ind) && continue
        gap_ind = findall(.!is_obs[obs_ind[1]:obs_ind[end]]) .+ (obs_ind[1] - 1)
        if !isempty(gap_ind)
            @warn "df[$col] has $(length(gap_ind)) NaN/missing values inside its sample " *
                "($(df[gap_ind[1], :date]) to $(df[gap_ind[end], :date])). Check the raw data."
        end
    end =#
    for (col, gap_dates) in observable_gaps(m, df)
        @warn "df[$col] has $(length(gap_dates)) NaN/missing values inside its sample " *
            "($(gap_dates[1]) to $(gap_dates[end])). Check the raw data."
        valid = valid && allow_data_gaps(m)
    end


    return valid
end

# `true` lets load_data return/cache data with gaps in CORE_OBSERVABLES (e.g. to rerun
# an old forecast on its original data). Off unless the :allow_data_gaps setting is set.
# (A testing model stores settings set with `<=` in m.test_settings, so check both.)
allow_data_gaps(m::AbstractDSGEModel) =
    (haskey(m.settings, :allow_data_gaps) || (m.testing && haskey(m.test_settings, :allow_data_gaps))) &&
    get_setting(m, :allow_data_gaps)
#= Old: missed the setting on testing models
allow_data_gaps(m::AbstractDSGEModel) =
    haskey(m.settings, :allow_data_gaps) && get_setting(m, :allow_data_gaps)
=#

"""
```
passes_check_data(m, df)
```
`true` if `df` passes `check_data` (or `:allow_data_gaps` is set). Otherwise warns with
`check_data`'s message and returns `false`. Used on datasets read from disk, so a bad
cached file is recreated instead of used.
"""
function passes_check_data(m::AbstractDSGEModel, df::DataFrame)
    allow_data_gaps(m) && return true
    try
        return check_data(m, df)
    catch e
        e isa ErrorException || rethrow()
        @warn "Cached dataset fails the data check; recreating it.\n" * e.msg
        return false
    end
end

# Observables that should have no gaps inside their sample. Others (obs_longinflation,
# obs_nominalrate1-6, obs_exp_nominalrate1-6, ...) have gaps by construction.
const CORE_OBSERVABLES = [:obs_gdp, :obs_hours, :obs_wages, :obs_gdpdeflator, :obs_corepce,
                          :obs_nominalrate, :obs_consumption, :obs_investment, :obs_spread,
                          :obs_longrate, :obs_tfp, :obs_gdi]

# Expected first observation of core observables, for check_data's late-start check.
# Where a series starts depends on the model's data definitions (e.g. m990's long
# rate starts in 1990), so the check runs only for models that set
# :observable_start_dates (Dict{Symbol, Date}; unlisted observables are expected from
# date_presample_start(m)). Returns nothing when the model does not set it.
# (A testing model stores settings set with `<=` in m.test_settings, so check both.)
observable_start_dates(m::AbstractDSGEModel) =
    haskey(m.settings, :observable_start_dates) ||
    (m.testing && haskey(m.test_settings, :observable_start_dates)) ?
    get_setting(m, :observable_start_dates) : nothing

"""
```
intended_missing_dates(m, col)
```

Quarters in which the model deliberately sets observable `col` to missing (e.g. m1002 ss121: obs_tfp in 2020Q2-Q3,
see `tfp_missing_dates`). `observable_gaps` does not report them as gaps. Default: none.
"""
intended_missing_dates(m::AbstractDSGEModel, col::Symbol) = Date[]

"""
```
observable_gaps(m, df; observables = CORE_OBSERVABLES)
```

Return an `OrderedDict` mapping each of `observables` (that is in both `m` and `df`) with
NaN/missing values strictly inside its sample (between its first and last observed
values) to the dates of those gaps. Leading NaNs (series starting late) and trailing
NaNs (publication lags) are not gaps, nor are `intended_missing_dates(m, col)`. Rows after `date_mainsample_end(m)` (conditional
data) are ignored.
"""
function observable_gaps(m::AbstractDSGEModel, df::DataFrame; observables = CORE_OBSERVABLES)
    gaps = OrderedDict{Symbol, Vector{Date}}()
    df   = df[Date.(df[!, :date]) .<= date_mainsample_end(m), :]
    for col in intersect(observables, collect(keys(m.observable_mappings)), propertynames(df))
        is_obs  = map(x -> !ismissing(x) && !isnan(x), df[!, col])
        obs_ind = findall(is_obs)
        isempty(obs_ind) && continue
        gap_ind = findall(.!is_obs[obs_ind[1]:obs_ind[end]]) .+ (obs_ind[1] - 1)
        gd = setdiff(Date.(df[gap_ind, :date]), intended_missing_dates(m, col))   # deliberate model choices are not gaps
        isempty(gd) || (gaps[col] = gd)
    end
    return gaps
end

"""
```
check_data(m, df; observables = CORE_OBSERVABLES, max_lag_quarters = 1,
           max_lead_quarters = 4)
```

Throw an error if the loaded data look wrong for estimation/forecasting:
- any of `observables` has NaN/missing values inside its sample (see `observable_gaps`),
- any of `observables` is all NaN/missing,
- any of `observables` ends more than `max_lag_quarters` quarters before
  `date_mainsample_end(m)` (a stale or truncated series), or
- any of `observables` starts more than `max_lead_quarters` quarters after its expected
  start (a series missing its early history). Only for models that set
  `:observable_start_dates`; the expected start is the later of `date_presample_start(m)`,
  the first row of `df`, and the observable's entry in that setting.
Returns `true` if all checks pass. Only main-sample rows are checked. `load_data` calls
this on every dataset it builds unless the `:allow_data_gaps` setting is `true`.
"""
function check_data(m::AbstractDSGEModel, df::DataFrame; observables = CORE_OBSERVABLES,
                    max_lag_quarters::Int = 1, max_lead_quarters::Int = 4)
    errs    = String[]
    df      = df[Date.(df[!, :date]) .<= date_mainsample_end(m), :]
    dates   = Date.(df[!, :date])
    min_end = date_mainsample_end(m) - Dates.Month(3 * max_lag_quarters)
    min_end = lastdayofquarter(min_end)
    isempty(dates) && error("Data check failed for vintage $(data_vintage(m)): no rows up to $(date_mainsample_end(m))")
    sample_start = max(lastdayofquarter(date_presample_start(m)), minimum(dates))
    start_dates  = observable_start_dates(m)

    for (col, gap_dates) in observable_gaps(m, df; observables = observables)
        push!(errs, "$col has $(length(gap_dates)) NaN/missing quarters inside its sample " *
                    "($(gap_dates[1]) to $(gap_dates[end]))")
    end
    for col in intersect(observables, collect(keys(m.observable_mappings)), propertynames(df))
        obs_ind = findall(x -> !ismissing(x) && !isnan(x), df[!, col])
        if isempty(obs_ind)
            push!(errs, "$col has no data")
        else
            if dates[obs_ind[end]] < min_end
                push!(errs, "$col ends $(dates[obs_ind[end]]); expected data through at least $min_end")
            end
            if !isnothing(start_dates)
                expected_start = max(sample_start, get(start_dates, col, sample_start))
                if subtract_quarters(dates[obs_ind[1]], expected_start) > max_lead_quarters
                    push!(errs, "$col starts $(dates[obs_ind[1]]); expected data from $expected_start")
                end
            end
        end
        #= Old: no check on where a series starts
        elseif dates[obs_ind[end]] < min_end
            push!(errs, "$col ends $(dates[obs_ind[end]]); expected data through at least $min_end")
        end
        =#
    end

    isempty(errs) || error("Data check failed for vintage $(data_vintage(m)):\n  - " * join(errs, "\n  - ") *
                           "\nFix the raw data (input_data/raw) before estimating or forecasting.")
    return true
end

"""
```
df_to_matrix(m, df; cond_type = :none, in_sample = true)
```

Return `df`, converted to matrix of floats, and discard date column. Also ensure
that rows are sorted by date and columns by `m.observables`, with the option to specify
whether or not the out of sample rows are discarded. The output of this
function is suitable for direct use in `estimate`, `posterior`, etc.

### Keyword Arguments:
- `include_presample::Bool`: indicates whether or not there are presample periods.
- `in_sample::Bool`: indicates whether or not to discard rows that are out of sample. Set this flag to false in
the case that you are calling filter_shocks! in the scenarios codebase.
"""
function df_to_matrix(m::Union{AbstractDSGEModel,AbstractVARModel}, df::DataFrame; cond_type::Symbol = :none, include_presample::Bool = true, in_sample::Bool = true)
    # Sort rows by date
    df1 = sort(df, :date)

    if in_sample
        start_date = if include_presample
            date_presample_start(m)
        else
            date_mainsample_start(m)
        end
        end_date = if cond_type in [:semi, :full]
            date_conditional_end(m)
        else
            date_mainsample_end(m)
        end
        df1 = df1[start_date .<= df[!,:date] .<= end_date, :]
    end

    # Discard columns not used
    cols = collect(keys(get_observables(m)))
    sort!(cols, by = x -> get_observables(m)[x])
    df1 = df1[!,cols]
    df1 = Matrix{Union{Missing, Float64}}(df1)

    return permutedims(Float64.(collect(Missings.replace(Matrix{Union{Missing, Float64}}(df1), NaN))))
end

"""
```
data_to_df(m, data, start_date)
```

Create a `DataFrame` out of the matrix `data`, including a `:date` column
beginning in `start_date`.  Variable names and indices are obtained from
`m.observables`.
"""
function data_to_df(m::AbstractDSGEModel, data::Matrix{T}, start_date::Date) where T<:AbstractFloat
    # Check number of rows = number of observables
    nobs = n_observables(m)
    @assert size(data, 1) == nobs "Number of rows of data matrix ($(size(data, 1))) must equal number of observables ($nobs)"

    # Initialize DataFrame and add dates
    nperiods = size(data, 2)
    end_date = iterate_quarters(start_date, nperiods - 1)
    dates = quarter_range(start_date, end_date)
    df = DataFrame(date = dates)

    # Add observables
    for var in keys(m.observables)
        ind = m.observables[var]
        df[!, var] = vec(data[ind, :])
    end

    return df
end

"""
```
parse_data_series(m::AbstractDSGEModel)
```

Parse `m.observable_mappings` for the data sources and mnemonics to read in.

Returns a `Dict{Symbol, Vector{Symbol}}` mapping sources => mnemonics found in that data file.
"""
function parse_data_series(m::AbstractDSGEModel)

    data_series = Dict{Symbol, Vector{Symbol}}()

    # Parse vector of observable mappings into data_series dictionary
    for obs in values(m.observable_mappings)
        for series in obs.input_series
            mnemonic, source = map(Symbol, split(string(series), DSGE_DATASERIES_DELIM))

            if !in(source, keys(data_series))
                data_series[source] = Vector{Symbol}()
            end

            if !in(mnemonic, data_series[source])
                push!(data_series[source], mnemonic)
            end
        end
    end
    data_series
end

"""
```
read_population_data(m; verbose = :low)

read_population_data(filename; verbose = :low)
```

Read in population data stored in levels, either from
`inpath(m, \"raw\", \"population_data_levels_[vint].csv\"`) or `filename`.
"""
function read_population_data(m::AbstractDSGEModel; verbose::Symbol = :low)
    vint = data_vintage(m)
    filename = inpath(m, "raw", "population_data_levels_" * vint * ".csv")
    read_population_data(filename; verbose = verbose)
end

function read_population_data(filename::String; verbose::Symbol = :low)
    println(verbose, :low, "Reading population data from $filename...")

    df = CSV.read(filename, DataFrame, copycols = true)
    DSGE.format_dates!(:date, df)
    sort!(df, :date)

    return df
end

"""
```
read_population_forecast(m; verbose = :low)

read_population_forecast(filename, population_mnemonic, last_recorded_date; verbose = :low)
```

Read in population forecast in levels, either from
`inpath(m, \"raw\", \"population_forecast_[vint].csv\")` or `filename`.
If that file does not exist, return an empty `DataFrame`.

"""
function read_population_forecast(m::AbstractDSGEModel; verbose::Symbol = :low)
    population_forecast_file = inpath(m, "raw", "population_forecast_" * data_vintage(m) * ".csv")
    population_mnemonic = parse_population_mnemonic(m)[1]

    if isnull(population_mnemonic)
        error("No population mnemonic provided")
    else
        read_population_forecast(population_forecast_file, get(population_mnemonic); verbose = verbose)
    end
end

function read_population_forecast(filename::String, population_mnemonic::Symbol;
                                  verbose::Symbol = :low)
    if isfile(filename)
        println(verbose, :low, "Loading population forecast from $filename...")

        df = CSV.read(filename, DataFrame, copycols = true)
        rename!(df, :POPULATION => population_mnemonic)
        DSGE.format_dates!(:date, df)
        sort!(df, :date)

        return df[!,[:date, population_mnemonic]]
    else
        if VERBOSITY[verbose] >= VERBOSITY[:low]
            @warn "No population forecast found"
        end
        return DataFrame()
    end
end

# Takes  individual forecast
function construct_bluechip_data(m::AbstractModel, raw_forecasts::String, num_anticipated_shocks::Int, save_bluechip_rate_expectations_here::String)
    df = DataFrame(date = DSGE.quarter_range(date_zlb_start(m), date_zlb_end(m)))
    for h = 1:num_anticipated_shocks
        df[!, Symbol("ant$h")] = NaN
    end
    for date in DSGE.quarter_range(date_zlb_start(m), date_zlb_end(m))
        y, q = Dates.year(date), Dates.quarterofyear(date)
        bluechip = load_reference_forecast(m, y, q, raw_forecasts, num_anticipated_shocks)
        df_date_ind = findfirst(df[!, :date], date)
        for h=1:num_anticipated_shocks
            df[df_date_ind, Symbol("ant$h")] =
                # We use quarterly interest rates but bluechip forecasts annualized
                bluechip[h]/4
        end
    end
    CSV.write(save_bluechip_rate_expectations_here, df)
    print("Saved $(save_bluechip_rate_expectations_here)")
    return df
end

function load_reference_forecast(m::AbstractModel, year::Int, quarter::Int, file::String, num_anticipated_shocks::Int)
    # Dates
    start_date = DSGE.quartertodate(string(year)*"q"*string(quarter))
    end_date   = DSGE.iterate_quarters(start_date, num_anticipated_shocks)
    dates      = DSGE.quarter_range(start_date, end_date)

    df = DataFrame(date = dates)

    series = CSV.read(file, DataFrame)

    datestr = reference_forecast_vintage(year, quarter, :bluechip)
    date_index = something(findfirst(isequal(datestr), series[:date]), 0)

    horizon = num_anticipated_shocks
    # Assign t-quarters-ahead forecast of var to df[t, var]
    forecast = NaN*zeros(horizon)

    horizon = minimum([horizon, subtract_quarters(get_setting(m, :date_zlb_end), DSGE.quartertodate(string(year)*"q"*string(quarter))) + 1])
    for t = 1:horizon
        forecast[t] = series[date_index, Symbol("bluechip_nominalrate_", t)]
    end

    # Assign forecast of var to column of df
    #df[:obs_nominalrate] = forecast

    return forecast
end


function reference_forecast_vintage(year::Int, quarter::Int, reference_forecast::Symbol)
    # We compare to Jaunary, April, July, and October Blue Chip forecasts (bluechip_forecast_month = 1 in Realtime code
        bluechip_forecast_month = 1
        release_quarter = quarter % 4 + 1
        release_year = if release_quarter == 1
            year + 1
        else
            year
        end
        release_month = 3*(release_quarter - 1) + bluechip_forecast_month
        release_day   = 10

    return Date(release_year, release_month, release_day)
end
