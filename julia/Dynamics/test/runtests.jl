using Test
using Dynamics
using LinearAlgebra

include("contract.jl")

@testset "systems" begin
    # clarinet 在原点处的散度线索：X 分量导数即 V
    @test clarinet([2.0, 1.0], (a=1,), 0.0) == [1.0, -2.0 - (1 * 1.0^3 - 1.0)]
    # collins 的对称不动点 A=B 满足 A = 5/(1+A^4)，取 A≈1.2206 附近应为零
    rhs = collins([1.0, 1.0], 0.0)
    @test rhs ≈ [2.5 - 1.0, 2.5 - 1.0]
end

@testset "integrators" begin
    # du/dt = -u 的显式 Euler：模长按 (1-h) 衰减，验证 traj 列语义与步进
    traj, times = euler_fixed((u, p, t) -> -u, [1.0], (), 0.1, 5)
    @test traj[:, 1] == [1.0]
    @test traj[1, end] ≈ 0.9^4
    @test times ≈ [0.0, 0.1, 0.2, 0.3, 0.4]  # t += h 累加语义，与 python 一致
    @test traj[:, end] ≈ [0.9^4]
end

baseline_file = joinpath(@__DIR__, "baselines", "ch01.jl")
if isfile(baseline_file)
    include(baseline_file)  # 定义 const CH01 :: NamedTuple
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
else
    @warn "缺少基线 julia/Dynamics/test/baselines/ch01.jl —— 先运行：python tests/export_baselines.py"
end

ch02_file = joinpath(@__DIR__, "baselines", "ch02.jl")
if isfile(ch02_file)
    include(ch02_file)  # 定义 const CH02 :: NamedTuple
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
else
    @warn "缺少基线 julia/Dynamics/test/baselines/ch02.jl —— 先运行：python tests/export_baselines.py"
end

ch03_file = joinpath(@__DIR__, "baselines", "ch03.jl")
if isfile(ch03_file)
    include(ch03_file)  # 定义 const CH03 :: NamedTuple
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
else
    @warn "缺少基线 julia/Dynamics/test/baselines/ch03.jl —— 先运行：python tests/export_baselines.py"
end
