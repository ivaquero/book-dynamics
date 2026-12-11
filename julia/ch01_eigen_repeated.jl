# 重特征值两情形相图
# 面板：a 星形结点（λ=1，可对角化 A=I）、b 退化结点（λ=1，亏损 J=[[1,0],[1,1]]）。
# 运行（仓库根目录）：julia --project julia/ch01_eigen_repeated.jl
# 输出：images/eigen-repeated.svg

using CairoMakie
using Dynamics

const TRAJ_COLORS = ("#d62728", "#f28e2b", "#e6b800", "#d62728")

function traj!(ax, coefs, u0, tspan; color)
    p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
    sol, _ = solve_traj(derivatives, collect(u0), p, tspan, 4000)
    lines!(ax, sol[1, :], sol[2, :]; color, linewidth=0.8)
    trajectory_arrows!(ax, sol[1, :], sol[2, :]; color, at=(0.3, 0.66), len=0.55)
    return ax
end

"""过原点的任意方向射线（两端），λ>0 时箭头背离原点。"""
function ray_pair!(ax, ux, uy; color)
    lines!(ax, -3.5ux .* [1, -1], -3.5uy .* [1, -1]; color, linewidth=0.9)
    for s in (+1, -1)
        arrows2d!(ax, [s * 2.2 * ux], [s * 2.2 * uy], [s * 0.55 * ux], [s * 0.55 * uy];
            normalize=false, color, shaftwidth=0.9, tipwidth=2.2, tiplength=3.4)
    end
    return ax
end

function create_plot()
    fig = Figure(size=(560, 325))
    axs = [Axis(fig[2, i]; aspect=DataAspect()) for i in 1:2]

    # a：星形结点 A = I，任何方向都是特征方向；两轴与两对角线均示外向流动
    star = (1, 0, 0, 1)
    base_panel!(axs[1], star)
    eigen_ray!(axs[1], false; color="#8b1a1a", sense=+1)
    eigen_ray!(axs[1], true; color="#806000", sense=+1)
    ray_pair!(axs[1], 1 / sqrt(2), 1 / sqrt(2); color="#e6b800")
    ray_pair!(axs[1], 1 / sqrt(2), -1 / sqrt(2); color="#d62728")

    # b：退化结点 J = [[1,0],[1,1]]，唯一特征方向 (0,1)（竖线，外向）
    # 轨线 y = x(y0/x0 + ln(x/x0))：x0<0 支有极大、x0>0 支有极小，两端竖直
    degen = (1, 0, 1, 1)
    base_panel!(axs[2], degen)
    eigen_ray!(axs[2], true; color="#8b1a1a", sense=+1)
    for (u0, c) in zip([(0.35, -0.5), (0.9, -1.2), (-0.35, 0.5), (-0.9, 1.2)], TRAJ_COLORS)
        traj!(axs[2], degen, u0, (-6.0, 2.3); color=c)
    end

    for (i, s) in enumerate(("a", "b")); panel_label!(fig, i, s); end
    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_plot()
    return fig, Dynamics.save(fig, "eigen-repeated")
end

main()
