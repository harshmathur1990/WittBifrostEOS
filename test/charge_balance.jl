# Charge conservation with non-LTE hydrogen (witt_charge_balance_parallel: the ionization ratio given, H-, H2, H2+ and the
# metals in LTE) and the metal electrons it uses (witt_metal_electrons_parallel): FFNOInversion's charge-conservation loop.
using Test
using WittBifrostEOS
const WC = WittBifrostEOS

@testset "charge balance" begin
    lib = WC.Libdl.dlopen(libwitt_path()); pf = default_pf_file()
    fb = WC.Libdl.dlsym(lib, :witt_charge_balance_parallel); fm = WC.Libdl.dlsym(lib, :witt_metal_electrons_parallel)
    fg = WC.Libdl.dlsym(lib, :witt_given_state_parallel)
    # per cell: n_e, H I, H+, H-, H2, H2+ [m^-3], P [Pa]; r = n(H+)/n(H I), nH the total hydrogen
    balance(T, r, nH; guess = nothing, threads = 1) = begin
        n = length(T); out = [zeros(n) for _ in 1:7]; its = zeros(Cint, n)
        st = ccall(fb, Cint, (Cstring, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble},
                              Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cint}, Csize_t, Cint),
                   pf, T, r, nH, guess === nothing ? C_NULL : guess, out[1], out[2], out[3], out[4], out[5], out[6], out[7], its, n, threads)
        st, (ne = out[1], neutral = out[2], protons = out[3], hminus = out[4], h2 = out[5], h2plus = out[6], pgas = out[7]), its
    end
    metals(T, ne) = begin
        m = zeros(length(T))
        st = ccall(fm, Cint, (Cstring, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Csize_t, Cint), pf, T, ne, m, length(T), 1)
        st, m
    end
    c = WittCtx(pf); ab, _ = witt_abundances(c); alpha = sum(ab[2:28]) / ab[1]; mH = witt_mass_per_H(c)

    # Wittmann's Saha ratio n_{i+1} / n_i in electron pressure [dyn cm^-2], as it writes it (theta = 5040 / T, ln 10 as
    # 2.302585093)
    saha(T, chi, u1, u2, pe) = u2 * exp(2.302585093 * (9.0804625434325867 - 5040 / T * chi)) / (u1 * pe * (5040 / T)^2.5)
    kcgs = 1.3806488e-16

    # the metal electrons per H nucleus: two-stage Saha-Boltzmann of He to Ni with the library's partition functions,
    # abundances and ionization energies, recomputed here
    for (T, ne) in ((4500.0, 1.0e17), (6500.0, 3.0e17), (1.0e4, 1.0e17), (3.0e4, 1.0e16))
        ref = 0.0; pe = ne * 1e-6 * kcgs * T
        for z in 2:28
            u = witt_pf(c, z, T)
            r1 = saha(T, WC.witt_eion_ev(c, z, 1), u[1], u[2], pe); r2 = saha(T, WC.witt_eion_ev(c, z, 2), u[2], u[3], pe)
            ref += ab[z] / ab[1] * r1 * (1 + 2r2) / (1 + r1 * (1 + r2))
        end
        st, m = metals([T], [ne])
        @test st == 0 && isapprox(m[1], ref; rtol = 1e-12)
    end

    # with the LTE ionization ratio and n_H = rho / (mass per H) the balance is the library's LTE state (its H I from
    # witt_given_state is simple Saha without molecules, so the protons are compared)
    for (T, P) in ((5800.0, 1.2e4), (4500.0, 50.0), (3500.0, 100.0), (6500.0, 0.5), (1.0e4, 0.05), (2.0e4, 0.02), (1.0e5, 0.01))
        rho = zeros(1); ne = zeros(1); neutral = zeros(1); protons = zeros(1)
        ccall(fg, Cint, (Cstring, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}, Csize_t, Cint),
              pf, [T], [P], rho, ne, neutral, protons, 1, 1)
        nH = rho[1] / mH; u = witt_pf(c, 1, T)
        ratio = saha(T, WC.witt_eion_ev(c, 1, 1), u[1], u[2], ne[1] * 1e-6 * kcgs * T)    # LTE n(H+)/n(H I)
        st, s, its = balance([T], [ratio], [nH])
        @test st == 0 && 0 < its[1] < 100
        @test isapprox(s.ne[1], ne[1]; rtol = 1e-8) && isapprox(s.pgas[1], P; rtol = 1e-8)
        @test isapprox(s.protons[1], protons[1]; rtol = 1e-8) && isapprox(s.protons[1] / s.neutral[1], ratio; rtol = 1e-12)
        # hydrogen and charge are conserved
        @test isapprox(s.neutral[1] + s.protons[1] + s.hminus[1] + 2s.h2[1] + 2s.h2plus[1], nH; rtol = 1e-9)
        _, m = metals([T], s.ne)
        @test isapprox(s.ne[1], s.protons[1] - s.hminus[1] + s.h2plus[1] + nH * m[1]; rtol = 1e-10)
    end

    # hot and ionized: n_e = n_H (1 + 2 sum(alpha)) with every metal (up to its second stage) ionized
    st, s, _ = balance([1.0e6], [1.0e12], [1.0e15])
    @test st == 0 && isapprox(s.ne[1], 1.0e15 * (1 + 2alpha); rtol = 1e-6)
    # no protons: the metals alone, less H-
    st, s, _ = balance([5000.0], [0.0], [1.0e21])
    @test st == 0 && s.protons[1] == 0 && 0 < s.ne[1] < 2alpha * 1.0e21

    # many cells: independent of the start, the thread count and the cell order
    n = 2000
    T = exp.(range(log(3500.0), log(2.0e5); length = n)); nH = exp.(range(log(1.0e23), log(1.0e14); length = n))
    r = exp.(range(log(1e-8), log(1e6); length = n))
    st1, a, _ = balance(T, r, nH; threads = 1)
    st4, b, _ = balance(T, r, nH; threads = 4)
    st5, d, _ = balance(T, r, nH; guess = 10 .* a.ne, threads = 3)
    @test st1 == st4 == st5 == 0 && a == b && all(isapprox.(a.ne, d.ne; rtol = 1e-10))
    @test all(isapprox.(a.neutral .+ a.protons .+ a.hminus .+ 2a.h2 .+ 2a.h2plus, nH; rtol = 1e-9))
    o = reverse(1:n); _, e, _ = balance(T[o], r[o], nH[o]; threads = 4)
    @test e.ne == a.ne[o]

    # invalid input fails the call
    @test balance([5000.0], [1.0], [0.0])[1] != 0
    @test balance([-1.0], [1.0], [1.0e15])[1] != 0
    @test balance([5000.0], [NaN], [1.0e15])[1] != 0
    @test balance([5000.0], [-1.0], [1.0e15])[1] != 0
    @test metals([5000.0], [0.0])[1] != 0
end
