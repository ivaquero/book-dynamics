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

