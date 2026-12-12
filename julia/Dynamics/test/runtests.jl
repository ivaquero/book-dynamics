using Test
using Dynamics
using CairoMakie
using DynamicPolynomials
using LinearAlgebra

include("contract.jl")

# 契约基线覆盖边界：baselines/*.jl 固化的是「包 API 的确定性数值」。
# ch05 的分岔阈值依赖 BifurcationKit 迭代延拓、ch16 是脚本内随机数积分，
# 二者无确定性的包 API 数值可固化；ch15 无对应章节脚本。它们的包 API
# （分岔右端、根计数、离散映射、延迟方程）已在 ch04/ch12 基线中覆盖。

@testset "systems" begin
    # clarinet 在原点处的散度线索：X 分量导数即 V
    @test clarinet([2.0, 1.0], (a=1,), 0.0) == [1.0, -2.0 - (1 * 1.0^3 - 1.0)]
    # collins 的对称不动点 A=B 满足 A = 5/(1+A^4)，取 A≈1.2206 附近应为零
    rhs = collins([1.0, 1.0], 0.0)
    @test rhs ≈ [2.5 - 1.0, 2.5 - 1.0]

    # 集中参数对象：便捷重载 f(u,t) 与显式传入 DEFAULT_PARAMS 完全等价
    @test clarinet([2.0, 1.0], 0.0) == clarinet([2.0, 1.0], DEFAULT_PARAMS.clarinet, 0.0)
    @test lotka_volterra([1.0, 2.0], 0.0) == lotka_volterra([1.0, 2.0], DEFAULT_PARAMS.lotka_volterra, 0.0)
    @test lorenz([0.0, 1.0, 1.05], 0.0) == lorenz([0.0, 1.0, 1.05], DEFAULT_PARAMS.lorenz, 0.0)
    @test SEIR([0.9, 0.0, 0.1, 0.0], 0.6, 0.0) ==
          SEIR([0.9, 0.0, 0.1, 0.0], (rho=0.6, DEFAULT_PARAMS.SEIR...), 0.0)
    @test DEFAULT_PARAMS.hopf == (mu=1.0,) && DEFAULT_PARAMS.snic == (mu=1.0,)
end

@testset "integrators" begin
    # du/dt = -u 的显式 Euler：模长按 (1-h) 衰减，验证 traj 列语义与步进
    traj, times = euler_fixed((u, p, t) -> -u, [1.0], (), 0.1, 5)
    @test traj[:, 1] == [1.0]
    @test traj[1, end] ≈ 0.9^4
    @test times ≈ [0.0, 0.1, 0.2, 0.3, 0.4]  # t += h 累加语义，与 python 一致
    @test traj[:, end] ≈ [0.9^4]

    # 单步函数与解算器参数化：默认 RK4/Float64 不变，可切换 stepper 与数值类型
    f_decay = (u, p, t) -> -p.a .* u
    @test rk4_step(f_decay, [1.0], (a=0.5,), 0.0, 0.01) ≈ [exp(-0.005)]
    @test euler_step(f_decay, [1.0], (a=0.5,), 0.0, 0.01) ≈ [0.995]
    tr, ts = solve_traj(f_decay, [1.0], (a=0.5,), (0.0, 1.0), 100)
    @test eltype(tr) == Float64 && eltype(ts) == Float64
    @test tr[1, end] ≈ exp(-0.5) atol=1e-10
    trb, tsb = solve_traj(f_decay, [1.0], (a=0.5,), (0.0, 1.0), 100; T=BigFloat)
    @test eltype(trb) == BigFloat && eltype(tsb) == BigFloat
    tre, = solve_traj(f_decay, [1.0], (a=0.5,), (0.0, 1.0), 100; stepper=euler_step)
    @test abs(tre[1, end] - exp(-0.5)) > 1e-4  # Euler 一阶精度，误差显著大于 RK4

    # euler_fixed / euler_delay 的 T 参数化：默认 Float64 不变，BigFloat 生效
    trb, tsb = euler_fixed((u, p, t) -> -u, [1.0], (), 0.1, 5; T=BigFloat)
    @test eltype(trb) == BigFloat && eltype(tsb) == BigFloat
    @test Float64(trb[1, end]) ≈ 0.9^4
    delay_f(x, xτ, p, t) = -p.a * x + p.b * xτ
    dp = (a=0.5, b=0.2)
    xd = euler_delay(delay_f, 1.0, dp, 0.01, 100, 0.1)
    xdb = euler_delay(delay_f, 1.0, dp, 0.01, 100, 0.1; T=BigFloat)
    @test eltype(xd) == Float64 && eltype(xdb) == BigFloat
    @test Float64.(xdb) ≈ xd atol=1e-12
end

@require_baseline ch01 begin
    @testset "contracts/ch01" begin
        M = [9/7 -4/7; 8/7 -9/7]
        λs = sort(real.(eigvals(M)))
        @test contract_eq(λs, CH01.eigvals; rtol=1e-9)

        traj, = euler_fixed(clarinet, [2.0, 1.0], (a=1,), 0.01, 500)
        @test contract_eq(traj[:, end], CH01.clarinet_euler_last; rtol=1e-8)

        pts = ([0.0, 0.0], [1.0, 1.0], [2.0, 3.0])
        rhs = [collins(u, 0.0) for u in pts]
        @test contract_eq(rhs, CH01.collins_rhs; rtol=1e-12)

        p = (a=9/7, b=-4/7, c=8/7, d=-9/7)
        traj, = solve_traj(derivatives, [2.0, 1.0], p, (0, 10), 5000)
        @test contract_eq(traj[:, end], CH01.critical_traj_end; rtol=1e-5)

        @test contract_eq(sort(real.(eigvals([2.0 1.0; 1.0 2.0]))), CH01.ortho_eigvals; rtol=1e-9)
    end
end

@require_baseline ch02 begin
    @testset "contracts/ch02" begin
        @test contract_eq(lotka_volterra([1.0, 2.0], 0.0), CH02.lv_rhs; rtol=1e-12)
        @test contract_eq(lotka_volterra([1.0, 2.0], (a=1.0, b=0.7, c=0.35, d=1.0), 0.0),
                          CH02.lv_rhs_coefs; rtol=1e-12)
        @test contract_eq(Holling_Tanner([7.0, 0.1], 0.0), CH02.ht_rhs; rtol=1e-12)
        @test contract_eq(logistic_eq([50.0], 0.0), CH02.logistic_rhs; rtol=1e-12)
        @test contract_eq(SIR([9999.0, 1.0, 0.0], 0.0), CH02.sir_rhs; rtol=1e-12)
        @test contract_eq(SEIR([999999.0, 0.0, 1.0, 0.0], 0.6, 0.0), CH02.seir_rhs; rtol=1e-12)

        # 固定步长 Euler 与 python euler_fixed 逐步一致
        traj, = euler_fixed(lotka_volterra, [80.0, 60.0],
                            (a=0.5, b=0.01, c=0.2, d=0.005), 0.01, 500)
        @test contract_eq(traj[:, end], CH02.euler_last; rtol=1e-12)

        # RK4 与 python solve_ivp 高精度参考解终点比对
        traj, = solve_traj(logistic_eq, [50.0], (r=0.05, K=100.0), (0.0, 50.0), 2000)
        @test contract_eq(traj[:, end], CH02.logistic_end; rtol=1e-4)

        traj, = solve_traj(SIR, [9999.0, 1.0, 0.0],
                           (beta=0.7, gamma=0.2, population=10000.0), (0.0, 50.0), 2000)
        @test contract_eq(traj[:, end], CH02.sir_end; rtol=1e-4)

        traj, = solve_traj(SEIR, [999999.0, 0.0, 1.0, 0.0],
                           (rho=1.0, population=1e6, alpha=0.2, beta=0.266, gamma=1 / 14),
                           (0.0, 100.0), 2000)
        @test contract_eq(traj[:, end], CH02.seir_end; rtol=1e-4)
    end
end

@require_baseline ch03 begin
    @testset "contracts/ch03" begin
        @test contract_eq(duffing_simple([1.0, 0.0], 0.0), CH03.duffing_rhs; rtol=1e-12)
        @test contract_eq(duffing_simple([2.0, 1.0], (eps=0.0,), 0.0),
                          CH03.duffing_rhs_eps0; rtol=1e-12)
        @test contract_eq([hamiltonian_fun(0.0, 0.0), hamiltonian_fun(0.0, 2.0),
                           hamiltonian_fun(pi, 0.0)], CH03.hamiltonian_pts; rtol=1e-12)

        # RK4 与 python solve_ivp 高精度参考解终点比对
        traj, = solve_traj(duffing_simple, [1.0, 0.0], (eps=0.01,), (0.0, 20.0), 8000)
        @test contract_eq(traj[:, end], CH03.duffing_end20; rtol=1e-4)

        traj, = solve_traj(duffing_simple, [1.0, 0.0], (eps=0.01,), (0.0, 100.0), 8000)
        @test contract_eq(traj[:, end], CH03.duffing_end100; rtol=1e-4)
    end
end

@require_baseline ch04 begin
    @testset "contracts/ch04" begin
        @test contract_eq([logistic(0.5, 0.2, 0.3)], CH04.logistic_rhs; rtol=1e-12)
        @test contract_eq([budworm(2.0, 10.0, 0.3)], CH04.budworm_rhs; rtol=1e-12)
        @test contract_eq(hopf([1.0, 0.5], (mu=0.4,), 0.0), CH04.hopf_rhs; rtol=1e-12)
        @test contract_eq(snic([0.5, 0.2], (mu=-0.5,), 0.0), CH04.snic_rhs; rtol=1e-12)
        @test contract_eq([opinion(0.3, 1.3)], CH04.opinion_rhs; rtol=1e-12)
        @test contract_eq([lac(2.0, 0.006, 0.2)], CH04.lac_rhs; rtol=1e-12)
        @test contract_eq([allee(200.0, 100.0)], CH04.allee_rhs; rtol=1e-12)

        # python 基线按行保存，Julia 矩阵按列存储，逐行比对
        nt = number_track([0.0, 0.25, 0.5, 0.75, 1.0], [0.0, 0.25, 0.5, 0.75, 1.0])
        @test all(contract_eq(nt[i, :], row; rtol=1e-12)
                  for (i, row) in enumerate(CH04.number_track))

        @test contract_eq([Float64(stability(0.5, logistic, 0.2, 0.3)),
                           Float64(stability(0.99, opinion, 1.3)),
                           Float64(stability(0.0, allee, 100.0))], CH04.stability_flags)

        stable, unstable = track_in_3D([0.1, 0.3], [10.0, 20.0])
        @test contract_eq(collect(stable), CH04.track3d_stable; rtol=1e-10)
        @test contract_eq(collect(unstable), CH04.track3d_unstable; rtol=1e-10)

        traj, = solve_traj(hopf, [1.0, 0.0], (mu=0.4,), (0.0, 20.0), 8000)
        @test contract_eq(traj[:, end], CH04.hopf_end; rtol=1e-4)

        traj, = solve_traj(snic, [1.0, 0.0], (mu=-0.5,), (0.0, 20.0), 8000)
        @test contract_eq(traj[:, end], CH04.snic_end; rtol=1e-4)

        # 同批新增：受迫 Duffing / 4D 哈密顿 / 庞加莱系统
        @test contract_eq(duffing([1.0, 0.0], 0.0), CH04.forced_duffing_rhs; rtol=1e-12)
        @test contract_eq(duffing([0.5, -0.2], 1.0), CH04.forced_duffing_rhs_t1; rtol=1e-12)
        @test contract_eq(hamiltonian_4d([0.5, 1.5, 0.5, 0.0], 0.0),
                          CH04.hamiltonian4d_rhs; rtol=1e-12)
        @test contract_eq(poincare_derivatives([1.0, 0.0], 0.0),
                          CH04.poincare_derivatives_rhs; rtol=1e-12)
        @test contract_eq(poincare_dx_dt([0.5, 0.5], 0.0),
                          CH04.poincare_dx_dt_rhs; rtol=1e-12)

        p_duffing = (alpha=1.0, beta=-1.0, omega=1.25, gamma=0.5, k=0.3)
        traj, = solve_traj(duffing, [1.0, 0.0], p_duffing, (0.0, 10.0), 4000)
        @test contract_eq(traj[:, end], CH04.forced_duffing_end10; rtol=1e-4)

        traj, = solve_traj(hamiltonian_4d, [0.5, 1.5, 0.5, 0.0],
                           (w1=sqrt(2.0), w2=1.0), (0.0, 10.0), 4000)
        @test contract_eq(traj[:, end], CH04.hamiltonian4d_end10; rtol=1e-4)

        traj, = solve_traj(poincare_derivatives, [1.0, 0.0], NamedTuple(), (0.0, 10.0), 4000)
        @test contract_eq(traj[:, end], CH04.poincare_end10; rtol=1e-4)
    end
end

@require_baseline ch06 begin
    @testset "contracts/ch06" begin
        @test contract_eq(homoclinic([1.0, 0.0], 0.0), CH06.homoclinic_rhs; rtol=1e-12)
        @test contract_eq(homoclinic([0.5, 0.2], (C=0.1,), 0.0),
                          CH06.homoclinic_rhs_c01; rtol=1e-12)
        traj, = solve_traj(homoclinic, [1.0, 0.0], (C=0.0,), (0.0, 5.0), 4000)
        @test contract_eq(traj[:, end], CH06.homoclinic_end5; rtol=1e-4)
    end
end

@require_baseline ch07 begin
    @testset "contracts/ch07" begin
        @test contract_eq(lienard([1.0, 0.0], 0.0), CH07.lienard_rhs; rtol=1e-12)
        @test contract_eq(lienard([0.5, -0.2], (mu=2.0,), 0.0),
                          CH07.lienard_rhs_mu2; rtol=1e-12)
        traj, = solve_traj(lienard, [1.0, 0.0], (mu=1.0,), (0.0, 5.0), 4000)
        @test contract_eq(traj[:, end], CH07.lienard_end5; rtol=1e-4)
    end
end

@require_baseline ch08 begin
    @testset "contracts/ch08" begin
        @test contract_eq(lorenz([0.0, 1.0, 1.05], 0.0), CH08.lorenz_rhs; rtol=1e-12)
        @test contract_eq(rossler([1.0, 1.0, 1.0], 0.0), CH08.rossler_rhs; rtol=1e-12)
        @test contract_eq(HPG([1.0, 0.2, 2.0], 0.0), CH08.hpg_rhs; rtol=1e-12)
        @test contract_eq(HPG2([1.5, 0.0], 0.0), CH08.hpg2_rhs; rtol=1e-12)
        @test contract_eq(food_chain([1.0, 0.5, 8.0], 0.0), CH08.food_chain_rhs; rtol=1e-12)
        @test contract_eq(bz_reaction([0.0, 0.0, 0.1],
                                      (q=3.1746e-5, f=1.0, eps=0.0099, delta=2.4802e-5), 0.0),
                          CH08.bz_rhs; rtol=1e-12)

        traj, = euler_fixed(rossler, [1.0, 1.0, 1.0], (a=0.2, b=0.2, c=6.3), 0.01, 500)
        @test contract_eq(traj[:, end], CH08.rossler_euler_last; rtol=1e-12)

        traj, = solve_traj(lorenz, [0.0, 1.0, 1.05], (sigma=10.0, beta=2.667, rho=28.0),
                           (0.0, 1.0), 4000)
        @test contract_eq(traj[:, end], CH08.lorenz_end1; rtol=1e-4)
        traj, = solve_traj(rossler, [1.0, 1.0, 1.0], (a=0.2, b=0.2, c=6.3),
                           (0.0, 1.0), 4000)
        @test contract_eq(traj[:, end], CH08.rossler_end1; rtol=1e-4)
        traj, = solve_traj(HPG, [1.0, 0.2, 2.0], NamedTuple(), (0.0, 5.0), 4000)
        @test contract_eq(traj[:, end], CH08.hpg_end5; rtol=1e-4)
        traj, = solve_traj(HPG2, [1.5, 0.0], NamedTuple(), (0.0, 5.0), 4000)
        @test contract_eq(traj[:, end], CH08.hpg2_end5; rtol=1e-4)
        traj, = solve_traj(food_chain, [1.0, 0.5, 8.0],
                           (a1=5.0, a2=0.1, b1=3.0, b2=2.0, d1=0.4, d2=0.01),
                           (0.0, 5.0), 4000)
        @test contract_eq(traj[:, end], CH08.food_chain_end5; rtol=1e-4)
    end
end

@require_baseline ch09 begin
    @testset "contracts/ch09" begin
        L = [0.0 3.0 1.0; 0.3 0.0 0.0; 0.0 0.5 0.0]
        X50 = round.(L^50 * [1000.0, 2000.0, 3000.0])
        @test contract_eq(X50, CH09.leslie_x50; rtol=1e-12)
        @test contract_eq(sort(real.(eigvals(L))), CH09.leslie_eigvals; rtol=1e-12)
    end
end

@require_baseline ch10 begin
    @testset "contracts/ch10" begin
        @test contract_eq([logistic_map(0.4, 4.0), logistic_map(0.99, 4.0)],
                          CH10.logistic_map_pts; rtol=1e-12)
        @test contract_eq(cobweb_points(0.01, 4.0, 10), CH10.cobweb_first10; rtol=1e-12)
        @test contract_eq(collect(henon([1.0, 0.5], (a=1.2, b=0.4))),
                          CH10.henon_rhs; rtol=1e-12)
        X, Y = iterate_map_2d(henon, [0.3, 0.3], 10, (a=1.2, b=0.4))
        @test contract_eq([v for pair in zip(X, Y) for v in pair],
                          CH10.henon_first10; rtol=1e-12)
        # 长时 Lyapunov 指数对初值的舍入敏感，仅比对 20 步短时轨道
        @test contract_eq(collect(compute_henon_lyapunov_exponents(1.2, 0.4, 20, 0.0, 0.0)),
                          CH10.lyap_short20; rtol=1e-12)
    end
end

@require_baseline ch11 begin
    @testset "contracts/ch11" begin
        J = julia_set(complex(0.9, 0.5))
        @test contract_eq([J[1, 1], J[101, 101], J[151, 51]],
                          CH11.julia_samples; rtol=1e-12)
        X, Y, Q = complex_set(50, 200, (-2.0, 2.0, -2.0, 2.0))
        @test contract_eq([Q[101, 101], Q[101, 51], Q[151, 151], Q[51, 151]],
                          CH11.mandel_samples; rtol=1e-12)
    end
end

@require_baseline ch12 begin
    @testset "contracts/ch12" begin
        for (t, w) in zip((0.05, 0.5, 1.0, 2.0, 4.0), CH12.lambertw_roots)
            @test contract_eq(lambertw0(-t), w; rtol=1e-10)
        end
        function dde_steps(tau, t_end=30.0, dt=0.002)
            n = round(Int, t_end / dt)
            n_tau = round(Int, tau / dt)
            x = ones(n + 1)
            for i in 2:(n + 1)
                x[i] = x[i - 1] - dt * x[max(i - n_tau, 1)]
            end
            return x[end]
        end
        @test contract_eq([dde_steps(1.0), dde_steps(2.0)], CH12.dde_step_ends; rtol=1e-8)
        @test contract_eq([mckey_glass(1.0, 0.5, 9)], CH12.mckey_rhs; rtol=1e-12)
        x = euler_delay(mckey_glass, 2.0, (n=9, L=6.0, Vmax=16.0), 0.01, 1000, 0.2;
                        history_value=0.5)
        @test contract_eq([x[end]], CH12.mckey_euler_last; rtol=1e-8)
    end
end

@require_baseline ch13 begin
    @testset "contracts/ch13" begin
        @test contract_eq(FHN([0.2, 0.1], (I_ext=0.03, a=0.1, gamma=1.0, epsilon=0.01), 0.0),
                          CH13.fhn_rhs; rtol=1e-12)
        traj, = euler_fixed(pulsed_FHN(1.0, 1.2, 0.03), [0.0, 0.0], NamedTuple(), 0.01, 400)
        @test contract_eq(traj[:, end], CH13.fhn_euler_last; rtol=1e-8)
        @test contract_eq(FHN_coupled([0.1, 0.0, 0.2, 0.0], 0.025),
                          CH13.fhn_coupled_rhs; rtol=1e-12)
        traj, = euler_fixed(pulsed_FHN_coupled(1.0, 1.2, 0.025), zeros(4),
                            NamedTuple(), 0.01, 400)
        @test contract_eq(traj[:, end], CH13.fhn_coupled_euler_last; rtol=1e-8)
        @test contract_eq(fhn_lim_derivatives([0.5, 0.09],
                          (theta=0.14, omega=0.112, gamma=2.54, epsilon=0.01), 0.0),
                          CH13.fhn_lim_rhs; rtol=1e-12)
        traj, = solve_traj(fhn_lim_derivatives, [0.5, 0.09],
                           (theta=0.14, omega=0.112, gamma=2.54, epsilon=0.01),
                           (0.0, 100.0), 50000)
        @test contract_eq(traj[:, end], CH13.fhn_lim_end; rtol=1e-4)
        @test contract_eq(collect(fhn_nullclines([-0.5, 0.0, 0.5, 1.0];
                                                 theta=0.1, gamma_slope=2.0)),
                          CH13.fhn_nullclines; rtol=1e-12)
    end
end

@require_baseline ch14 begin
    @testset "contracts/ch14" begin
        function ogy_run(x0=0.6095824194223853)
            r = 3.8
            xf = 1 - 1 / r
            lu = r * (1 - 2xf)
            b = xf * (1 - xf)
            xs, dr = zeros(650), zeros(650)
            xs[1] = x0
            captured = nothing
            for n in 2:650
                if n > 150
                    ideal = -lu * (xs[n - 1] - xf) / b
                    if abs(ideal) <= 0.05
                        dr[n] = ideal
                        captured === nothing && (captured = n)
                    end
                end
                xs[n] = logistic_map(xs[n - 1], r + dr[n])
            end
            return xs[end], sum(abs.(dr)), captured - 1
        end
        x_end, dr_sum, captured = ogy_run()
        @test contract_eq([x_end], CH14.ogy_x_last; rtol=1e-12)
        @test contract_eq([dr_sum], CH14.ogy_dr_sum; rtol=1e-12)
        @test contract_eq([captured], CH14.ogy_captured; rtol=0)

        sigma, rho, beta = 10.0, 28.0, 8 / 3
        p_lor = (sigma=sigma, beta=beta, rho=rho)
        target = [sqrt(beta * (rho - 1)), sqrt(beta * (rho - 1)), rho - 1]
        @test contract_eq(target, CH14.pyragas_lorenz_target; rtol=1e-12)
        function lor_rk4(s, u, dt)
            k1 = lorenz(s, p_lor, 0.0) .+ u
            k2 = lorenz(s .+ 0.5dt .* k1, p_lor, 0.0) .+ u
            k3 = lorenz(s .+ 0.5dt .* k2, p_lor, 0.0) .+ u
            k4 = lorenz(s .+ dt .* k3, p_lor, 0.0) .+ u
            return s .+ dt / 6 .* (k1 .+ 2k2 .+ 2k3 .+ k4)
        end
        # 从 t=0 接入控制，避开接入前混沌段对舍入误差的放大
        function lor_end(t_total=20.0, dt=0.005)
            n_steps = round(Int, t_total / dt)
            n_tau = round(Int, 0.5 / dt)
            traj = Matrix{Float64}(undef, 3, n_steps)
            traj[:, 1] = ones(3)
            for i in 2:n_steps
                u = 2.0 .* (traj[:, max(i - n_tau, 1)] .- traj[:, i - 1])
                traj[:, i] = lor_rk4(traj[:, i - 1], u, dt)
            end
            return traj[:, end]
        end
        @test contract_eq(lor_end(), CH14.pyragas_lorenz_end; rtol=1e-6)

        function mg_equilibrium()
            f(x) = 16x^10 - 6x^9 - 6
            lo, hi = 0.0, 2.0
            for _ in 1:200
                mid = (lo + hi) / 2
                f(mid) > 0 ? (hi = mid) : (lo = mid)
            end
            return (lo + hi) / 2
        end
        @test contract_eq([mg_equilibrium()], CH14.mg_equilibrium; rtol=1e-10)
        # 镜像 julia/ch14_pyragas_mackey_glass.jl：延迟严格取 τ=2，历史窗口前补 fl 拍
        # （旧镜像逐字复刻 python 索引，有效延迟实为 2τ，已随脚本一并修正）
        function mg_end(gain=8.0, tau_fb=2.14; t_end=50.0, dt=5e-4)
            lag = round(Int, 2.0 / dt)
            fl = round(Int, tau_fb / dt)
            pre = lag + fl
            steps = floor(Int, t_end / dt)
            xv = Vector{Float64}(undef, pre + steps + 1)
            for k in 0:pre
                xv[k + 1] = 1.0 + 0.2 * sin(8π * ((k - pre) * dt + 2.0) / 2.0)
            end
            for i in 1:steps
                cur = pre + i
                z = xv[cur - lag]^9
                dx = 6.0 - 16.0 * z / (1 + z) * xv[cur] + gain * (xv[cur - fl] - xv[cur])
                xv[cur + 1] = xv[cur] + dt * dx
            end
            return xv[pre + steps + 1]
        end
        @test contract_eq([mg_end()], CH14.mg_feedback_end; rtol=1e-6)
    end
end

@require_baseline ch_sympy begin
    @testset "contracts/ch_sympy" begin
        @polyvar sx sy sz monomial_order=LexOrder

        G = groebner_lex(
            [sx + sy^2 - sx^3, 4sx^3 - 12sx * sy^2 + sx^4 + 2sx^2 * sy^2 + sy^4];
            vars=[sx, sy],
        )
        g1, g2 = integerize(G[2]), integerize(G[1])
        c1 = [poly_coeff(g1, sx), poly_coeff(g1, sy^10), poly_coeff(g1, sy^8),
              poly_coeff(g1, sy^6), poly_coeff(g1, sy^4), poly_coeff(g1, sy^2)]
        c2 = [poly_coeff(g2, sy^k) for k in (12, 10, 8, 6, 4)]
        @test contract_eq(Float64.(c1), CH_SYMPY.groebner_g1)
        @test contract_eq(Float64.(c2), CH_SYMPY.groebner_g2)

        f = sx^4 + sy^4 + sz^4
        ra = polynomial_divrem(f, [sx^2 + sy, sz^2 * sy - 1, sy - sz^2])[2]
        rb = polynomial_divrem(f, [sy - sz^2, sz^2 * sy - 1, sx^2 + sy])[2]
        @test contract_eq(Float64.([poly_coeff(ra, sz^4), constant_coeff(ra)]), CH_SYMPY.reduced_ra)
        @test contract_eq(Float64.([poly_coeff(rb, sz^8), poly_coeff(rb, sz^4)]), CH_SYMPY.reduced_rb)

        s = s_polynomial(sx - 13sy^2 - 12sz^3, sx^2 - sx * sy + 92sz)
        sc = [poly_coeff(s, sx * sy^2), poly_coeff(s, sx * sy), poly_coeff(s, sx * sz^3), poly_coeff(s, sz)]
        @test contract_eq(Float64.(sc), CH_SYMPY.spoly)

        seq = Float64[]
        xv = 1 // 5
        for _ in 1:10
            yv = tent_map_rational(xv, 2)
            append!(seq, [Float64(xv), Float64(yv)])
        end
        @test contract_eq(seq, CH_SYMPY.tent_seq)

        @test contract_eq(Float64.(power_series_coefficients(8)), CH_SYMPY.series_coeffs)
        @test contract_eq(Float64.(analytic_solution_coefficients(8)), CH_SYMPY.analytic_coeffs)

        for (tag, N) in (("05", 0.5), ("1", 1.0))
            pts, jac, eig = Float64[], Float64[], ComplexF64[]
            for (px, py) in holling_tanner_fixed_points(N)
                append!(pts, [px, py])
                J = holling_tanner_jacobian(px, py, N)
                append!(jac, vec(J'))
                append!(eig, eigvals(J))
            end
            key(t, suffix) = getfield(CH_SYMPY, Symbol("ht$(t)_$(suffix)"))
            @test contract_eq(pts, key(tag, "points"); rtol=1e-10)
            @test contract_eq(jac, key(tag, "jac"); rtol=1e-10)
            byval(z) = (real(z), imag(z))
            @test contract_eq(Tuple(sort(eig; by=byval)),
                              Tuple(sort(key(tag, "eig"); by=byval)); rtol=1e-10)
        end
    end
end

# 导出 API 冒烟测试：覆盖未被章节基线直接触达的符号。
# 使用解析值或自洽性质，不依赖外部基线文件。
@testset "exported api surface" begin
    @testset "symbolic helpers" begin
        @test first_order_difference(2, 5) == (5, 2)
        @test second_order_linear_closed_form(3, -2, 1, 3) == (2 // 1, 1 // 1, 2 // 1, -1 // 1)
        @test poly_eval(Rational{Int}[1, 2], 3) == 7
        @test poly_shift(Rational{Int}[1, 2], 1) == Rational{Int}[3, 2]
        @test poly_integrate(Rational{Int}[1, 2]) == Rational{Int}[0, 1, 1]
        cs = piecewise_time_coefficients(2)
        @test length(cs) == 3 && all(c -> c isa Vector{Rational{Int}}, cs)
        fs = piecewise_time_functions(2)
        @test length(fs) == 3 && all(f -> f isa Function, fs)
        @test julia_unstable_measure(0.5, 0.0) ≈ 2 * abs(0.5 + sqrt(complex(0.25 - 0.5)))
        @test cubic_real_roots(0, 1, 0, -1) == [-1.0, 1.0]
        @test bisect(identity, -1.0, 1.0) ≈ 0.0 atol=1e-10
        @test bisect(x -> x^2 - 4, 0.0, 3.0) ≈ 2.0 atol=1e-10
    end

    @testset "polynomial printing" begin
        @polyvar tx ty
        p = tx + 1
        @test sympy_poly_string(p) == "tx + 1"
        @test sympy_reduced_string([p], ty) == "([tx + 1], ty)"
    end

    @testset "mesh and cobweb" begin
        X, Y = gen_mesh((-1.0, 1.0, -2.0, 2.0), 5)
        @test size(X) == (5, 5) && size(Y) == (5, 5)
        @test X[1, 1] == -1.0 && X[1, end] == 1.0
        @test Y[1, 1] == -2.0 && Y[end, 1] == 2.0
        ts, xs, tc, xc = prepare_cobweb_data(4.0, 0.1, 6, 0.01)
        @test xs == cobweb_points(0.1, 4.0, 6)
        @test length(ts) == 6 && length(tc) == 100 && length(xc) == 100
    end

    @testset "plotting primitives" begin
        fig = Figure(size=(240, 240))
        ax = Axis(fig[1, 1])
        @test base_panel!(ax, (1, 0, 0, -1)) === ax
        @test panel_label!(fig, 1, "a") === fig
        X, Y = gen_mesh((-1.0, 1.0, -1.0, 1.0), 3)
        @test vector_field!(ax, X, Y, X, Y; color=:black) === ax
        @test arrows_param!(ax, 0.5, -1.0:0.5:1.0, (x, p) -> p * x) === ax
        @test arrows_with_r!(ax, 0.5, -1.0:0.5:1.0, (x, a, r) -> a * x + r, 2.0) === ax
        xs, ys = collect(1.0:100.0), collect(1.0:100.0)
        px, py, pt = pillar(xs, ys, 1)
        @test length(px) == 100 && px[1] == 1.0 && px[end] == 100.0
        @test pt == Float64.(1:100)
        @test pillars!(ax, xs, ys, 1) === ax
        @test trajectory_arrows!(ax, xs, ys) === ax
        @test eigen_ray!(ax, false; color=:black, sense=+1) === ax
        @test endswith(figure_path("__probe__"), "__probe__.svg")
        @test isabspath(figure_path("__probe__"))
        @test book_theme!() === nothing
    end
end

# 第 17 章：演化核来自 CellularAutomata.jl，这里只锁住本书依赖的约定——
# 查表位序、边界语义、输出形状（时间在最末维）与 λ 的取值。
@testset "cellular automata" begin
    # 查表按 000…111 升序，索引 = 左*4 + 中*2 + 右
    @test rule_lookup_table(DCA(30)) == [0, 1, 1, 1, 1, 0, 0, 0]
    @test rule_lookup_table(DCA(18)) == [0, 1, 0, 0, 1, 0, 0, 0]
    @test rule_lookup_table(DCA(110)) == [0, 1, 1, 1, 0, 1, 1, 0]

    # Langton 的 λ（正文 §4 表）：查表中不返回背景态的比例
    @test ca_lambda(18) == 0.25
    @test ca_lambda(30; states=2, radius=1) == 0.5
    @test ca_lambda(110) == 0.625
    @test ca_lambda(250) == 0.75

    # 邻域：Moore(1) 八格、VonNeumann(1) 四格，均不含中心格
    moor = collect(neighborhood_offsets(Moore(1)))
    vneum = collect(neighborhood_offsets(VonNeumann(1)))
    @test length(moor) == 8 && length(vneum) == 4
    @test (0, 0) ∉ moor && (0, 0) ∉ vneum
    @test (1, 1) ∈ moor && (1, 1) ∉ vneum
    @test neighborhood_radius(Moore(1)) == 1 && neighborhood_radius(VonNeumann(1)) == 1

    # 边界语义：240 输出左邻居、170 输出右邻居，据此校验三种边界
    S = [1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1]
    @test next_state(DCA(240), S; boundary=Periodic())[1] == S[end]
    @test next_state(DCA(170), S; boundary=Periodic())[end] == S[1]
    @test next_state(DCA(240), S; boundary=Reflecting())[1] == S[2]
    @test next_state(DCA(170), S; boundary=Reflecting())[end] == S[end - 1]
    @test next_state(DCA(240), S; boundary=ConstantBoundary(0))[1] == 0
    @test next_state(DCA(90), [1, 0, 1, 0, 1]; boundary=Periodic()) == [1, 0, 0, 0, 1]

    # 输出形状：时间恒在最末维，且第一列即初态
    h = rollout(DCA(90), [0, 0, 1, 0, 0], 3; save=true)
    @test size(h) == (5, 4) && h[:, 1] == [0, 0, 1, 0, 0]
    e = ca_evolve(30, [0, 0, 1, 0, 0], 4)
    @test size(e) == (5, 4) && e[:, 1] == [0, 0, 1, 0, 0]
    @test size(ca_seed(90, 5, 1)) == (5, 1)
    @test_throws ArgumentError ca_evolve(30, [0, 1, 0], 0)

    # 单粒初态取第 x0 格，缺省正中
    s = ca_seed(90, 5, 2; x0=1)
    @test s[:, 1] == [1, 0, 0, 0, 0] && s[:, 2] == [0, 1, 0, 0, 1]

    # 规则 18 的严格自相似：活格数 y(t) = 2^s₂(t-1)（图案未触环边界时成立），
    # 故 y(2i) = 2y(i)，前 2^k 行累计活格 S(2^k) = 3^k。n=129 时 t ≤ 65 内有效，
    # 再晚图案与自身平移叠合，等式失效——这正说明环上"无周期"只是有限窗口的结论。
    h18 = ca_seed(18, 129, 33; x0=65)
    y18 = [count(!iszero, h18[:, t]) for t in 1:33]
    s2(m) = count(==(1), digits(m; base=2))
    @test all(y18 .== 2 .^ s2.(0:32))
    @test all(y18[2i] == 2y18[i] for i in 1:16)
    @test all(sum(y18[1:2^k]) == 3^k for k in 1:5)

    # 规则 90 在 GF(2) 上线性，倍时刻构型退化为初态的两个平移之和
    seed90 = [1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0, 0, 1, 0]
    h90 = ca_evolve(90, seed90, 5)
    @test h90[:, 5] == xor.(circshift(seed90, 4), circshift(seed90, -4))

    # 规则 184：自由车流在周期边界下整体右移一格
    @test next_state(DCA(184), [1, 0, 1, 0, 0, 0]; boundary=Periodic()) == [0, 1, 0, 1, 0, 0]

    # 生命游戏的滑翔机：4 代后平移 (1,1)，二维历史为 rows × cols × t
    g = zeros(Int, 8, 8)
    for (i, j) in ((2, 4), (3, 5), (4, 5), (4, 4), (4, 3))
        g[i, j] = 1
    end
    gg = ca_evolve(Life(((3,), (2, 3))), g, 5)
    @test size(gg) == (8, 8, 5) && gg[:, :, 1] == g
    @test gg[:, :, 5] == circshift(g, (1, 1))
end

# 覆盖率不变量：每个导出的函数符号都必须在测试源码中被直接调用一次。
# 常量（DEFAULT_PARAMS）与模块自引用（Dynamics）非函数，不在此约束内。
@testset "exported functions are directly exercised" begin
    test_src = read(@__FILE__, String)
    exported_funcs = [n for n in names(Dynamics) if getfield(Dynamics, n) isa Function]
    uncalled = [string(n) for n in exported_funcs if !occursin(string(n) * "(", test_src)]
    @test isempty(uncalled)
end
