# 第 14 章：Pyragas 时滞反馈控制 Lorenz 不稳平衡点
# 运行（仓库根目录）：julia --project julia/ch14_pyragas_lorenz.jl
# 输出：images/pyragas-lorenz.svg，并打印表 14 前的增益扫描

using CairoMakie
using LinearAlgebra
using Printf
using Dynamics

const SIGMA = 10.0
const RHO = 28.0
const BETA = 8.0 / 3.0
const P = (sigma=SIGMA, beta=BETA, rho=RHO)
const TARGET = [sqrt(BETA * (RHO - 1)), sqrt(BETA * (RHO - 1)), RHO - 1]
const DT = 0.005
const TAU = 0.5
const T_SWITCH = 40.0
const T_TOTAL = 80.0
const T_TABLE = 200.0
const GAINS = (1.0, 2.0, 4.0, 8.0, 12.0, 20.0)
const X0 = [1.0, 1.0, 1.0]

"""反馈 u 在一步内视为常量，逐阶段加到 RK4 的右端（与 python rk4 一致）。"""
function rk4(s, u, dt)
    k1 = lorenz(s, P, 0.0) .+ u
    k2 = lorenz(s .+ 0.5dt .* k1, P, 0.0) .+ u
    k3 = lorenz(s .+ 0.5dt .* k2, P, 0.0) .+ u
    k4 = lorenz(s .+ dt .* k3, P, 0.0) .+ u
    return s .+ dt / 6 .* (k1 .+ 2k2 .+ 2k3 .+ k4)
end

function integrate(t_total, dt, tau, gain, t_switch, x0)
    n_steps = round(Int, t_total / dt)
    n_tau = round(Int, tau / dt)
    traj = Matrix{Float64}(undef, 3, n_steps)
    traj[:, 1] = x0
    for i in 2:n_steps
        u = zeros(3)
        if i * dt >= t_switch
            u = gain .* (traj[:, max(i - n_tau, 1)] .- traj[:, i - 1])
        end
        traj[:, i] = rk4(traj[:, i - 1], u, dt)
    end
    return (0:(n_steps - 1)) .* dt, traj
end

function errors(traj)
    return [norm(traj[:, i] .- TARGET) for i in axes(traj, 2)]
end

function gain_table()
    @printf("tau = %.1f, 目标 C_+ = [%.3f, %.3f, %.3f]\n", TAU, TARGET...)
    for gain in GAINS
        _, traj = integrate(T_TABLE, DT, TAU, gain, T_SWITCH, X0)
        err = errors(traj)[end]
        @printf("K = %5.1f  |x(T) - x*| = %.2e\n", gain, err)
    end
end

function main()
    book_theme!()
    t, small = integrate(T_TOTAL, DT, TAU, 2.0, T_SWITCH, X0)
    _, large = integrate(T_TOTAL, DT, TAU, 12.0, T_SWITCH, X0)
    e_small = errors(small)
    e_large = errors(large)

    fig = Figure(size=(620, 440))
    ax_t = Axis(fig[1, 1]; ylabel="x(t)", limits=(nothing, nothing, -12, 22))
    lines!(ax_t, t, small[1, :]; color=:black, linewidth=0.8)
    hlines!(ax_t, TARGET[1]; color="#d7301f", linestyle=:dash, linewidth=1.0,
            label="x*_C+")
    vlines!(ax_t, T_SWITCH; color="#1f77b4", linestyle=:dot, linewidth=1.2)
    text!(ax_t, T_SWITCH + 2, 0.92 * 34 - 12; text="control on, K = 2",
          color="#1f77b4", fontsize=8)
    axislegend(ax_t; position=:rt)

    ax_e = Axis(fig[2, 1]; xlabel="t", ylabel="|x - x*|", yscale=log10)
    lines!(ax_e, t, max.(e_small, 1e-6); color="#1f77b4", linewidth=1.0, label="K = 2")
    lines!(ax_e, t, max.(e_large, 1e-6); color="#ff7f0e", linewidth=1.0, label="K = 12")
    vlines!(ax_e, T_SWITCH; color=:black, linestyle=:dot, linewidth=1.0)
    axislegend(ax_e; position=:lb)

    fig, path = Dynamics.save(fig, "pyragas-lorenz")
    gain_table()
    return fig, path
end

main()
