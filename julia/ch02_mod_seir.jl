# SEIR 传染病模型：不同传播倍率 ϱ 下的感染曲线
# 运行（仓库根目录）：julia --project julia/ch02_mod_seir.jl
# 输出：images/mod-seir.svg

using CairoMakie
using Dynamics

const RHOS = (1, 0.6, 0.4)
const CURVE_COLORS = ("#1f77b4", "#ff7f0e", "#2ca02c")

function create_seir_plot()
    tspan = (0.0, 800.0)
    u0 = [999999.0, 0.0, 1.0, 0.0]  # (S, E, I, R)

    fig = Figure(size=(540, 420))
    ax = Axis(fig[1, 1]; xlabel="Time (days)", ylabel="Number",
              title="Number of Infection by Function of Time")

    for (rho, color) in zip(RHOS, CURVE_COLORS)
        p = (rho=rho, population=1e6, alpha=0.2, beta=0.266, gamma=1 / 14)
        traj, ts = solve_traj(SEIR, u0, p, tspan, 5000)
        # 与 python 侧一致：画状态向量第 2 个分量 E（潜伏者），标题沿用原文
        lines!(ax, ts, traj[2, :]; label="ϱ = $rho", color)
    end
    axislegend(ax; position=:rt)

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_seir_plot()
    return fig, Dynamics.save(fig, "mod-seir")
end

main()
