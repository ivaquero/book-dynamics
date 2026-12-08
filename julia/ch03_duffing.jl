# Duffing 微扰：eps*x³ 项相对简谐振子的累积偏差
# 运行（仓库根目录）：julia --project julia/ch03_eq_duffing.jl
# 输出：images/eq-duffing-perturbation.svg

using CairoMakie
using Dynamics

function create_duffing_plot()
    eps = 0.01
    u0 = [1.0, 0.0]
    tspan = (0.0, 100.0)

    # 细步长积分后每 4 点取 1，得到 2000 个绘图点，贴近 python solve_ivp 的精度
    traj, ts = solve_traj(duffing_simple, u0, (eps=eps,), tspan, 8000)
    idx = 1:4:8000
    t, x = ts[idx], traj[1, idx]
    perturb = x .- cos.(t)

    fig = Figure(size=(540, 420))
    ax = Axis(fig[1, 1]; xlabel="t", ylabel="xₙ − x₀")
    lines!(ax, t, perturb)

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_duffing_plot()
    return fig, Dynamics.save(fig, "eq-duffing-perturbation")
end

main()
