using DSGE, ModelConstructors, Test, LinearAlgebra, HDF5, MAT

# Reference: the MATLAB optimal-policy code (stackmat_v1.m + Sims' gensys) on m1002 ss10 with the loss
# 100 π_t² + 33 (y_t - y_f_t)² + 120 (R_t - R_{t-1})² (Omega in the file, = minus the loss: MATLAB maximizes). Inputs written by Julia (eqcond of that model, smoothed states and shocks); outputs
# by MATLAB: the stacked system, the solution with the 16 MATLAB augmented states, and a 250-quarter Ramsey forecast
# from the last smoothed state.
const RAMSEY_IN  = matread(joinpath(@__DIR__, "..", "reference", "ramsey_m1002_inputs.mat"))
const RAMSEY_OUT = h5open(joinpath(@__DIR__, "..", "reference", "ramsey_m1002_matlab.h5"), "r") do h
    Dict(k => read(h, k) for k in keys(h))
end

@testset "Ramsey policy: stacking and solution match the MATLAB code" begin
    G0, G1, C, Ψ, Π = RAMSEY_IN["G0"], RAMSEY_IN["G1"], vec(RAMSEY_IN["C"]), RAMSEY_IN["Psi"], RAMSEY_IN["Pi"]
    mp = 15                                       # eq_mp in MATLAB's eqs1002.m
    keep = setdiff(1:size(G0, 1), mp)
    β = 1 / (1 + RAMSEY_IN["params"][12] / 100)   # as getpara00_1002.m
    W = -RAMSEY_OUT["Omega"]                      # MATLAB's OMEGA is minus the loss
    @test W ≈ ramsey_loss_matrix(Model1002("ss10"), :frbny_matlab)
    Γ0s, Γ1s, Cs, Ψs, Πs, nmult = ramsey_stack(G0[keep, :], G1[keep, :], C[keep], Ψ[keep, :], Π[keep, :], W, β)

    @test nmult == 13
    @test maximum(abs, Γ0s - RAMSEY_OUT["G0"]) < 1e-12
    @test maximum(abs, Γ1s - RAMSEY_OUT["G1"]) < 1e-12
    @test maximum(abs, Cs - vec(RAMSEY_OUT["C"])) < 1e-12
    @test maximum(abs, Ψs - RAMSEY_OUT["Psi"]) < 1e-12
    @test maximum(abs, Πs - RAMSEY_OUT["Pi"]) < 1e-12

    TTT, CCC, RRR, eu = gensys(Γ0s, Γ1s, Cs, Ψs, Πs)
    @test eu == [1, 1]
    TTT, RRR, CCC = real(TTT), real(RRR), real(vec(CCC))
    ny = size(G0, 2)
    core, mults = 1:ny, ny+1:ny+nmult
    @test maximum(abs, TTT[1:ny+nmult, ny+nmult+1:end]) < 1e-8   # no loading on the Lagrange terms

    # MATLAB's TTT: 68 states, its 16 augmented states, then the 13 multipliers
    M = RAMSEY_OUT["TTT"]; Mm = size(M, 1)-nmult+1:size(M, 1)
    @test maximum(abs, TTT[core, core]   - M[core, core]) < 1e-6
    @test maximum(abs, TTT[core, mults]  - M[core, Mm])   < 1e-6
    @test maximum(abs, TTT[mults, core]  - M[Mm, core])   < 1e-5   # entries up to ~1e4
    @test maximum(abs, TTT[mults, mults] - M[Mm, Mm])     < 1e-6
    @test maximum(abs, RRR[core, :]  - RAMSEY_OUT["RRR"][core, :]) < 1e-6
    @test maximum(abs, RRR[mults, :] - RAMSEY_OUT["RRR"][Mm, :])   < 1e-6

    # The 250-quarter forecast from MATLAB's initial state (multipliers at 0). The model states
    # and multipliers form their own block, so MATLAB's augmented states can be left out.
    rs = (TTT = TTT[vcat(core, mults), vcat(core, mults)], RRR = RRR[vcat(core, mults), :],
          CCC = CCC[vcat(core, mults)], n_augmented = ny, nmult = nmult)
    s_T = RAMSEY_OUT["s_T"]
    @test all(s_T[end-nmult+1:end] .== 0)
    fc = ramsey_forecast(rs, s_T[core], 250)
    ref = RAMSEY_OUT["forecaststates"]
    @test maximum(abs, fc[core, :] - ref[core, :]) < 1e-6
    @test maximum(abs, fc[ny+1:end, :] - ref[Mm, :]) < 1e-5

    # Timeless perspective: the multipliers are run through the history first
    hs, he = RAMSEY_IN["sm_states"], RAMSEY_IN["sm_shocks"]
    rs_full = (TTT = [rs.TTT[core, core] zeros(ny, size(hs, 1) - ny) rs.TTT[core, ny+1:end];
                      zeros(size(hs, 1) - ny, size(hs, 1) + nmult);
                      rs.TTT[ny+1:end, core] zeros(nmult, size(hs, 1) - ny) rs.TTT[ny+1:end, ny+1:end]],
               RRR = [rs.RRR[core, :]; zeros(size(hs, 1) - ny, size(rs.RRR, 2)); rs.RRR[ny+1:end, :]],
               CCC = [rs.CCC[core]; zeros(size(hs, 1) - ny); rs.CCC[ny+1:end]],
               n_augmented = size(hs, 1), nmult = nmult)
    tl = ramsey_forecast(rs_full, hs[:, end], 4; histstates = hs, histshocks = he)
    @test any(abs.(tl[end-nmult+1:end, 1]) .> 1e-8)          # the multipliers start away from 0
    @test_throws ArgumentError ramsey_forecast(rs_full, hs[:, end], 4; histstates = hs)
end

# In the linear-quadratic problem the commitment plan minimizes the loss path by path, so for
# every shock the discounted loss of the impulse response under Ramsey policy must be at most
# that under the model's own (estimated) policy rule.
@testset "Ramsey policy beats the estimated rule (m1002 ss10)" begin
    m = Model1002("ss10")
    ny = n_states(m)
    TTTb, RRRb, _ = solve(m)
    β = ramsey_discount_factor(m)
    @test β ≈ 1 / (1 + m[:β].value / 100) && 0.99 < β < 1
    # Σ_{t≥1} β^(t-1) x_t' W x_t for x_t = S A^(t-1) b (x = S s the model states), exactly, by doubling:
    # P = Σ_k β^k (A^k)' Q A^k with Q = S' W S
    function disc_loss(A, S, W, b)
        P = S' * W * S; B = sqrt(β) * A
        for _ in 1:60
            P = P + B' * P * B; B = B * B
        end
        return dot(b, P * b)
    end
    for loss in (:frbny_matlab, [(:π_t, :π_t) => 1.0, (:R_t, :R_t) => 0.1],
                 [(:π_t, :π_t) => 1.0, (:R_t, :R_t) => 1.0, (:R_t1, :R_t1) => 1.0, (:R_t, :R_t1) => -1.0])
        W = ramsey_loss_matrix(m, loss)
        @test W == W'
        rs = ramsey_system(m, loss)
        nr = rs.n_augmented + rs.nmult
        @test rs.n_augmented == n_states_augmented(m)
        @test size(rs.TTT) == (nr, nr)
        @test maximum(abs, eigvals(rs.TTT)) < 1 + 1e-8
        Sr = [Matrix{Float64}(I, ny, ny) zeros(ny, nr - ny)]
        Sb = Matrix{Float64}(I, ny, ny)
        for sh in 1:n_shocks_exogenous(m)
            all(RRRb[1:ny, sh] .== 0) && continue   # measurement-error shocks
            Lr = disc_loss(rs.TTT, Sr, W, rs.RRR[:, sh])
            Lb = disc_loss(TTTb[1:ny, 1:ny], Sb, W, RRRb[1:ny, sh])
            @test Lr <= Lb * (1 + 1e-8) + 1e-12
        end
    end
    # Without a policy-rate term the rate is not pinned down
    @test_throws DSGE.GensysError ramsey_system(m, [(:π_t, :π_t) => 1.0])
    # Bad inputs
    @test_throws ArgumentError ramsey_loss_matrix(m, :no_such_preset)
    @test_throws ArgumentError ramsey_loss_matrix(m, [(:no_such_state, :π_t) => 1.0])
    @test_throws ArgumentError ramsey_system(m, :frbny_matlab; policy_eq = :no_such_eq)
    # The model object is not modified
    m2 = Model1002("ss10")
    @test m.endogenous_states == m2.endogenous_states && m.equilibrium_conditions == m2.equilibrium_conditions
end
