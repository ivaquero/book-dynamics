# 受迫 Duffing 方程的相图与庞加莱截面
# 运行（仓库根目录）：julia --project julia/ch04_eq_duffing.jl
# 输出：images/eq-duffing.svg

using CairoMakie
using Dynamics

const P = (alpha=1.0, beta=-1.0, omega=1.25, gamma=0.5, k=0.3)
const T_SPAN = (0.0, 1000.0)
const Z0 = [1.0, 0.0]
const N_PERIOD = 2π / P.omega

"""按驱动周期频闪采样：每个周期内 200 步 RK4，取周期末的状态。"""
function poincare_samples(n_cycles; n_sub=200)
    u = Float64.(Z0)
    t = 0.0
    h = N_PERIOD / n_sub
    xs, ys = Float64[], Float64[]
    for _ in 1:n_cycles
        for _ in 1:n_sub
            k1 = duffing(u, P, t)
            k2 = duffing(u .+ (h / 2) .* k1, P, t + h / 2)
            k3 = duffing(u .+ (h / 2) .* k2, P, t + h / 2)
            k4 = duffing(u .+ h .* k3, P, t + h)
            u = u .+ (h / 6) .* (k1 .+ 2k2 .+ 2k3 .+ k4)
            t += h
        end
        push!(xs, u[1])
        push!(ys, u[2])
    end
    return xs, ys
end

function create_eq_duffing_plot()
    # 相图：与 python 侧 plot_phase 一致，t∈[0,1000] 上取 10000 点
    traj, _ = solve_traj(duffing, Z0, P, T_SPAN, 10001)

    fig = Figure(size=(820, 390))
    ax1 = Axis(fig[1, 1]; xlabel="x", ylabel="y", title="Phase portrait")
    lines!(ax1, traj[1, :], traj[2, :]; color=:red, linewidth=0.2)

    n_cycles = floor(Int, (T_SPAN[2] - T_SPAN[1]) / N_PERIOD)
    xs, ys = poincare_samples(n_cycles)
    ax2 = Axis(fig[1, 2]; xlabel="x", ylabel="y", title="Poincaré section")
    scatter!(ax2, xs, ys; color=:blue, markersize=2)

    return fig
end

function main()
    book_theme!()
    fig = create_eq_duffing_plot()
    return fig, Dynamics.save(fig, "eq-duffing")
end

main()
