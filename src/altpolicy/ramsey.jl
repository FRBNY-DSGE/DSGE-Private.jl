#=
Optimal (Ramsey) monetary policy under commitment, and its timeless-perspective variant.

The policymaker minimizes E_0 Σ_t β^t x_t' W x_t subject to the model's equilibrium
conditions without the monetary policy rule. The first-order conditions, with one Lagrange
multiplier per expectational equation, are stacked into a larger canonical system that
gensys solves (Söderlind 1999; Giannoni and Woodford 2003). The construction is a port of
the MATLAB `stackmat_v1.m` used for the FRBNY optimal-policy exercises, and the tests check
it against that code's stacked matrices, solution and forecast.

Earlier Julia versions of this code solved the stacked system in MATLAB instead. This port
reproduces the MATLAB stacked matrices exactly and solves them with DSGE's gensys (see
test/altpolicy/ramsey.jl). The stacking works on copies, so the model object is not modified.
=#

"""
```
RAMSEY_LOSS_PRESETS
```

Quadratic loss functions for `ramsey_loss_matrix`, as lists of `(state_i, state_j) => weight`.
An off-diagonal entry `(i, j) => w` sets both `W[i, j]` and `W[j, i]` to `w`.

- `:frbny2017`: `0.3 π_t² + 16 (y_t - y_f_t)² + 16 (R_t - R_{t-1})²`, the weights of the
  2017-18 FRBNY optimal-policy code (output gap to flexible-price output).
- `:frbny_matlab`: `100 π_t² + 33 (y_t - y_f_t)² + 120 (R_t - R_{t-1})²`, the weights of the
  MATLAB optimal-policy code (`piwt`, `xwt`, `rwt`, `delta_i = 1`).

Inflation and the policy rate are quarterly, in percent (the units of `π_t` and `R_t`).

The loss needs a policy-rate term (`R_t` or its change): without one the policy rate is not
pinned down and gensys finds no unique solution (e.g. for `(π_t - π_star_t)²` alone in m1002).
Whether a loss has a solution also depends on the parameters: `:frbny2017` solves at the
estimated ss123 parameters but not at the ss10 defaults.

There is no default: pass one of these, or your own weights, explicitly.
"""
const RAMSEY_LOSS_PRESETS = Dict{Symbol, Vector{Pair{Tuple{Symbol, Symbol}, Float64}}}(
    #= No policy-rate term, so no unique solution in m1002:
    :inflation_gap => [(:π_t, :π_t) => 1.0, (:π_star_t, :π_star_t) => 1.0, (:π_t, :π_star_t) => -1.0],
    =#
    :frbny2017     => [(:π_t, :π_t) => 0.3,
                       (:y_t, :y_t) => 16.0, (:y_f_t, :y_f_t) => 16.0, (:y_t, :y_f_t) => -16.0,
                       (:R_t, :R_t) => 16.0, (:R_t1, :R_t1) => 16.0, (:R_t, :R_t1) => -16.0],
    :frbny_matlab  => [(:π_t, :π_t) => 100.0,
                       (:y_t, :y_t) => 33.0, (:y_f_t, :y_f_t) => 33.0, (:y_t, :y_f_t) => -33.0,
                       (:R_t, :R_t) => 120.0, (:R_t1, :R_t1) => 120.0, (:R_t, :R_t1) => -120.0])

"""
```
ramsey_loss_matrix(m, loss)
```

The `n_states(m) x n_states(m)` matrix `W` of the period loss `x_t' W x_t` over the model's
endogenous states (before augmentation). `loss` is

- a `Symbol` naming a preset in `RAMSEY_LOSS_PRESETS`;
- a vector of `(state_i, state_j) => weight` pairs (off-diagonal pairs are set symmetrically);
- or the matrix itself.
"""
ramsey_loss_matrix(m::AbstractDSGEModel, loss::Symbol) =
    haskey(RAMSEY_LOSS_PRESETS, loss) ? ramsey_loss_matrix(m, RAMSEY_LOSS_PRESETS[loss]) :
    throw(ArgumentError("unknown Ramsey loss preset :$loss; presets are $(sort(collect(keys(RAMSEY_LOSS_PRESETS))))"))

function ramsey_loss_matrix(m::AbstractDSGEModel, loss::AbstractVector{<:Pair})
    endo = m.endogenous_states
    W = zeros(n_states(m), n_states(m))
    for ((a, b), w) in loss
        for s in (a, b)
            haskey(endo, s) || throw(ArgumentError("the loss uses state :$s, which $(spec(m)) $(subspec(m)) does not have"))
        end
        W[endo[a], endo[b]] = w
        W[endo[b], endo[a]] = w
    end
    return W
end

function ramsey_loss_matrix(m::AbstractDSGEModel, loss::AbstractMatrix)
    size(loss) == (n_states(m), n_states(m)) ||
        throw(DimensionMismatch("the loss matrix must be n_states(m) x n_states(m) = $(n_states(m)) x $(n_states(m))"))
    return Matrix{Float64}(loss)
end

"""
```
ramsey_stack(Γ0, Γ1, C, Ψ, Π, W, β; linear = zeros(size(W)))
```

Stack the first-order conditions of the Ramsey problem into a canonical gensys system.
`Γ0, Γ1, C, Ψ, Π` are the equilibrium conditions without the policy rule (one row fewer
than states). Rows with a nonzero entry in `Π` are the expectational equations: each must
read `y_t = E_{t-1}[y_t] + η_t`, a single 1 in `Γ0` (the variable) and in `Γ1` (its
expectation). `W` is the loss matrix (positive semidefinite: the loss `x_t' W x_t` is
minimized), `β` the discount factor and `linear` the linear part of the loss (only its
diagonal after the column permutation enters).

The MATLAB `stackmat_v1.m` maximizes `x_t' Ω x_t` instead: its `OMEGA` and `A` are `-W` and
`-linear`. The sign only flips the sign of the multipliers (the allocation is the same), so
a matrix taken from the MATLAB code must be negated to give the same multiplier states.

Returns `(Γ0, Γ1, C, Ψ, Π)` of the stacked system and the number of multiplier states `nmult`.
The stacked vector is `[y_t; multipliers; Lagrange terms]`, with `y_t` in the original order.
"""
function ramsey_stack(Γ0::AbstractMatrix, Γ1::AbstractMatrix, C::AbstractVector, Ψ::AbstractMatrix,
                      Π::AbstractMatrix, W::AbstractMatrix, β::Real; linear::AbstractMatrix = zeros(size(W)))
    ny = size(Γ0, 2)
    size(Γ0, 1) == ny - 1 ||
        throw(DimensionMismatch("Γ0 must have one row fewer than states (the policy rule removed); it is $(size(Γ0))"))

    # Reorder rows: non-expectational equations first, then the expectational ones
    is_exp   = vec(sum(abs.(Π), dims = 2)) .!= 0
    row_nexp = findall(.!is_exp)
    row_exp  = findall(is_exp)
    neq, nmult = length(row_nexp), length(row_exp)
    newrows = vcat(row_nexp, row_exp)
    G0, G1, CC, PS, PI = Γ0[newrows, :], Γ1[newrows, :], C[newrows], Ψ[newrows, :], Π[newrows, :]
    rexp = neq+1:neq+nmult
    (all(PS[rexp, :] .== 0) && all(CC[rexp] .== 0)) ||
        error("ramsey_stack: an expectational equation has a shock or a constant")

    # Reorder columns: other variables, then the variables with expectations, then the expectations
    G0col = Vector{Int}(undef, nmult)
    G1col = Vector{Int}(undef, nmult)
    for (i, r) in enumerate(rexp)
        c0, c1 = findall(==(1), G0[r, :]), findall(==(1), G1[r, :])
        (length(c0) == 1 && length(c1) == 1) ||
            error("ramsey_stack: expectational equation $(newrows[r]) is not y_t = E_{t-1}[y_t] + η_t " *
                  "(it has $(length(c0)) unit entries in Γ0 and $(length(c1)) in Γ1)")
        G0col[i], G1col[i] = c0[1], c1[1]
    end
    jcols  = union(G0col, G1col)
    length(jcols) == 2nmult || error("ramsey_stack: the expectational equations share variables")
    newcols = vcat(setdiff(1:ny, jcols), G0col, G1col)
    PP = Matrix{Float64}(I, ny, ny)[newcols, :]'

    G0a, G1a = G0 * PP, G1 * PP
    F1 =  G0a[1:neq, :]
    F3 = -G1a[1:neq, :]
    g3 = -G0a[neq+1:end, :]
    g1 =  G1a[neq+1:end, :]
    ns = size(PS, 2)
    Ineq = Matrix{Float64}(I, neq, neq)

    Γ0s = [F1*PP'             zeros(neq, nmult)    zeros(neq, neq)  zeros(neq, neq);
           -g3*PP'            zeros(nmult, nmult)  zeros(nmult, neq) zeros(nmult, neq);
           PP'*W              g1'                  zeros(ny, neq)   β*F3';
           zeros(neq, ny)     zeros(neq, nmult)    Ineq             zeros(neq, neq)]
    Γ1s = [-F3*PP'            zeros(neq, nmult)    zeros(neq, neq)  zeros(neq, neq);
           g1*PP'             zeros(nmult, nmult)  zeros(nmult, neq) zeros(nmult, neq);
           zeros(ny, ny)      -(1/β)*g3'           zeros(ny, neq)   -F1';
           zeros(neq, ny)     zeros(neq, nmult)    zeros(neq, neq)  Ineq]
    Cs  = vcat(CC, -diag(linear*PP), zeros(neq))
    Ψs  = [PS; zeros(ny, ns); zeros(neq, ns)]
    Πs  = [PI                 zeros(neq + nmult, neq);
           zeros(ny, nmult)   -F1';
           zeros(neq, nmult)  Ineq]
    return Γ0s, Γ1s, Cs, Ψs, Πs, nmult
end

"""
```
ramsey_discount_factor(m, reg = 1)
```

The discount factor of model `m` in regime `reg` as it enters the equilibrium conditions: the
scaled value of `m[:β]` (m1002 stores `100(1/β - 1)` and scales it), in that regime's parameter
regime when `β` is regime-switching. `m` is not modified.
"""
function ramsey_discount_factor(m::AbstractDSGEModel, reg::Int = 1)
    p = deepcopy(m[:β])
    if !isempty(p.regimes) && haskey(p.regimes, :value)
        m2p = haskey(get_settings(m), :model2para_regime) ? get_setting(m, :model2para_regime) : Dict()
        haskey(m2p, :β) ? ModelConstructors.toggle_regime!(p, reg, m2p[:β]) : ModelConstructors.toggle_regime!(p, reg)
    end
    return Float64(p isa ScaledParameter ? p.scaledvalue : p.value)
end

"""
```
ramsey_system(m, loss; reg = 1, policy_eq = :eq_mp, β = nothing, linear = nothing)
```

Transition matrices of model `m` (in regime `reg`) under optimal policy with commitment and
loss `loss` (see `ramsey_loss_matrix`; there is no default). The equilibrium condition
`policy_eq` (the policy rule) is dropped; the policymaker chooses the policy rate. The
discount factor `β` defaults to the model's (`m[:β]` as it enters `eqcond`, i.e. its scaled
value in regime `reg`, not the stored `m[:β].value`).

Returns a NamedTuple `(TTT, RRR, CCC, n_augmented, nmult)`. The state vector is the model's
augmented states (`n_augmented = n_states_augmented(m)`) followed by the `nmult` Lagrange
multipliers of the expectational equations. As in the MATLAB code, the augmented states are
built from the model-state block alone: an augmented state defined from an expectation (e.g.
expected inflation) ignores the multipliers' effect on it.
"""
function ramsey_system(m::AbstractDSGEModel, loss; reg::Int = 1, policy_eq::Symbol = :eq_mp,
                       β::Union{Nothing, Real} = nothing, linear::Union{Nothing, AbstractMatrix} = nothing)
    eq = m.equilibrium_conditions
    haskey(eq, policy_eq) || throw(ArgumentError("$(spec(m)) $(subspec(m)) has no equation :$policy_eq"))
    regime_switching = haskey(get_settings(m), :regime_switching) && get_setting(m, :regime_switching)
    Γ0, Γ1, C, Ψ, Π = regime_switching ? eqcond(m, reg) : eqcond(m)
    keep = setdiff(1:size(Γ0, 1), eq[policy_eq])
    W = ramsey_loss_matrix(m, loss)
    β = isnothing(β) ? ramsey_discount_factor(m, reg) : β
    lin = isnothing(linear) ? zeros(size(W)) : linear
    Γ0s, Γ1s, Cs, Ψs, Πs, nmult = ramsey_stack(Γ0[keep, :], Γ1[keep, :], C[keep], Ψ[keep, :], Π[keep, :],
                                               W, β; linear = lin)

    G1, Cg, impact, eu = gensys(Γ0s, Γ1s, Cs, Ψs, Πs)
    (eu[1] == 1 && eu[2] == 1) || throw(GensysError("Ramsey policy: gensys gives eu = $eu (existence, uniqueness). " *
                                                             "Check that the loss has a policy-rate term; existence also depends on the parameters"))
    G1, Cg, impact = real(G1), real(Cg), real(impact)

    ny = size(Γ0, 2)
    core, mults = 1:ny, ny+1:ny+nmult
    leak = maximum(abs, G1[1:ny+nmult, ny+nmult+1:end]; init = 0.0)
    leak < 1e-8 || error("Ramsey policy: the solution loads on the Lagrange terms ($leak); it should not")
    T11, T12, T21, T22 = G1[core, core], G1[core, mults], G1[mults, core], G1[mults, mults]
    R1, R2 = impact[core, :], impact[mults, :]
    C1, C2 = vec(Cg[core]), vec(Cg[mults])

    Taug, Raug, Caug = regime_switching ?
        augment_states(m, T11, R1, C1; regime_switching = true, reg = reg) : augment_states(m, T11, R1, C1)
    nadd = size(Taug, 1) - ny
    TTT = [Taug                        [T12; zeros(nadd, nmult)];
           [T21 zeros(nmult, nadd)]    T22]
    return (TTT = TTT, RRR = [Raug; R2], CCC = [Caug; C2], n_augmented = size(Taug, 1), nmult = nmult)
end

"""
```
ramsey_forecast(rs, s_T, horizon; shocks = nothing, histstates = nothing, histshocks = nothing)
```

Forecast under optimal policy from the last historical state `s_T` (the model's augmented
states, as `histstates[:, end]` of a forecast), with `rs = ramsey_system(...)`.

- Ramsey (commitment from today): without `histstates`, the multipliers start at 0.
- Timeless perspective: with `histstates` and `histshocks` (smoothed states and shocks, one
  column per period), the multipliers start where the optimal policy would have taken them,
  running it through the history from 0 in the first period.

`shocks` (n_shocks x horizon) defaults to zeros. Returns the `(n_augmented + nmult) x horizon`
states; the first `n_augmented` rows are the model's states, for its measurement equation.
"""
function ramsey_forecast(rs::NamedTuple, s_T::AbstractVector, horizon::Integer;
                         shocks::Union{Nothing, AbstractMatrix} = nothing,
                         histstates::Union{Nothing, AbstractMatrix} = nothing,
                         histshocks::Union{Nothing, AbstractMatrix} = nothing)
    na, nm = rs.n_augmented, rs.nmult
    length(s_T) == na || throw(DimensionMismatch("s_T has $(length(s_T)) states; the model has $na"))
    θ = zeros(nm)
    if !isnothing(histstates)
        isnothing(histshocks) && throw(ArgumentError("the timeless perspective needs histshocks too"))
        size(histstates, 2) == size(histshocks, 2) || throw(DimensionMismatch("histstates and histshocks differ in length"))
        mults = na+1:na+nm
        T21, T22, R2, C2 = rs.TTT[mults, 1:na], rs.TTT[mults, mults], rs.RRR[mults, :], rs.CCC[mults]
        for t in 2:size(histstates, 2)
            θ = C2 + T21 * histstates[:, t-1] + T22 * θ + R2 * histshocks[:, t]
        end
    end
    ε = isnothing(shocks) ? zeros(size(rs.RRR, 2), horizon) : shocks
    states = Matrix{Float64}(undef, na + nm, horizon)
    s = vcat(s_T, θ)
    for t in 1:horizon
        s = rs.TTT * s + rs.RRR * ε[:, t] + rs.CCC
        states[:, t] = s
    end
    return states
end
