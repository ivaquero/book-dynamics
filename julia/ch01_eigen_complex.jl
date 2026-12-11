# 复特征值三情形相图
# 面板：a 不稳定螺点（α>0）、b 稳定螺点（α<0）、c 中心（α=0）。
# 运行（仓库根目录）：julia --project julia/ch01_eigen_complex.jl
# 输出：images/eigen-complex.svg

using CairoMakie
using Dynamics

const TRAJ_COLORS = ("#d62728", "#f28e2b", "#e6b800")

function traj!(ax, coefs, u0, tspan; color)
    p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
    sol, _ = solve_traj(derivatives, collect(u0), p, tspan, 6000)
    lines!(ax, sol[1, :], sol[2, :]; color, linewidth=1.05)
    trajectory_arrows!(ax, sol[1, :], sol[2, :]; color, at=(0.45, 0.72, 0.95))
    return ax
end

function circle!(ax, k; color)
    t = range(0, 2π; length=400)
    cx, cy = k .* cos.(t), k .* sin.(t)
    lines!(ax, cx, cy; color, linewidth=1.05)
    # 参数向为逆时针，箭头置于上、下两点示向
    trajectory_arrows!(ax, cx, cy; color, at=(0.12, 0.37, 0.62, 0.87))
    return ax
end

function create_plot()
    fig = Figure(size=(780, 325))
    axs = [Axis(fig[2, i]; aspect=DataAspect()) for i in 1:3]

    # a：不稳定螺点 α=0.5, β=1（dot θ = -β，顺时针），螺旋向外
    unstable = (0.5, 1.0, -1.0, 0.5)
    base_panel!(axs[1], unstable)
    for (u0, c) in zip([(0.2, 0.2), (0.8, 0.3), (-0.4, 0.7)], TRAJ_COLORS)
        traj!(axs[1], unstable, u0, (0.0, 9.0); color=c)
    end

    # b：稳定螺点 α=-0.5, β=-1（逆时针），螺旋向内
    stable = (-0.5, -1.0, 1.0, -0.5)
    base_panel!(axs[2], stable)
    for (u0, c) in zip([(3.2, 1.0), (-2.6, 2.4), (1.2, -3.3)], TRAJ_COLORS)
        traj!(axs[2], stable, u0, (0.0, 9.0); color=c)
    end

    # c：中心 α=0, β=1（逆时针），闭轨为同心圆
    center = (0.0, -1.0, 1.0, 0.0)
    base_panel!(axs[3], center)
    for (k, c) in zip((1.0, 2.0, 3.0), ("#d62728", "#e6b800", "#d62728"))
        circle!(axs[3], k; color=c)
    end

    for (i, s) in enumerate(("a", "b", "c")); panel_label!(fig, i, s); end
    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_plot()
    return fig, Dynamics.save(fig, "eigen-complex")
end

main()
