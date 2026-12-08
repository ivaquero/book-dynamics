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

ch04_file = joinpath(@__DIR__, "baselines", "ch04.jl")
if isfile(ch04_file)
    include(ch04_file)  # 定义 const CH04 :: NamedTuple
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
else
    @warn "缺少基线 julia/Dynamics/test/baselines/ch04.jl —— 先运行：python tests/export_baselines.py"
end

ch06_file = joinpath(@__DIR__, "baselines", "ch06.jl")
if isfile(ch06_file)
    include(ch06_file)  # 定义 const CH06 :: NamedTuple
    @testset "contracts/ch06" begin
        @test contract_eq(homoclinic([1.0, 0.0], 0.0), CH06.homoclinic_rhs; rtol=1e-12)
        @test contract_eq(homoclinic([0.5, 0.2], (C=0.1,), 0.0),
                          CH06.homoclinic_rhs_c01; rtol=1e-12)
        traj, = solve_traj(homoclinic, [1.0, 0.0], (C=0.0,), (0.0, 5.0), 4000)
        @test contract_eq(traj[:, end], CH06.homoclinic_end5; rtol=1e-4)
    end
else
    @warn "缺少基线 julia/Dynamics/test/baselines/ch06.jl —— 先运行：python tests/export_baselines.py"
end

ch07_file = joinpath(@__DIR__, "baselines", "ch07.jl")
if isfile(ch07_file)
    include(ch07_file)  # 定义 const CH07 :: NamedTuple
    @testset "contracts/ch07" begin
        @test contract_eq(lienard([1.0, 0.0], 0.0), CH07.lienard_rhs; rtol=1e-12)
        @test contract_eq(lienard([0.5, -0.2], (mu=2.0,), 0.0),
                          CH07.lienard_rhs_mu2; rtol=1e-12)
        traj, = solve_traj(lienard, [1.0, 0.0], (mu=1.0,), (0.0, 5.0), 4000)
        @test contract_eq(traj[:, end], CH07.lienard_end5; rtol=1e-4)
    end
else
    @warn "缺少基线 julia/Dynamics/test/baselines/ch07.jl —— 先运行：python tests/export_baselines.py"
end
