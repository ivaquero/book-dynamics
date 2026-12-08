# 重特征值两情形相图
# 面板：a 星形结点（λ=1，可对角化 A=I）、b 退化结点（λ=1，亏损 J=[[1,0],[1,1]]）。
# 运行（仓库根目录）：julia --project julia/ch01_eigen_repeated.jl
# 输出：images/eigen-repeated.svg

using CairoMakie
using Dynamics

const FIELD_COLOR = "#4c72b0"
const TRAJ_COLORS = ("#d62728", "#f28e2b", "#e6b800", "#d62728")

function base_panel!(ax, coefs)
    ax.xgridvisible = false
    ax.ygridvisible = false
    X, Y = gen_mesh((-3.5, 3.5, -3.5, 3.5), 15)
    p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
    u, v = derivatives((X, Y), p)
    vector_field!(ax, X, Y, u, v; color=FIELD_COLOR, shaftwidth=0.4, tipwidth=0.8, tiplength=2.0)
    hlines!(ax, [0.0]; color=:black, linewidth=0.6)
    vlines!(ax, [0.0]; color=:black, linewidth=0.6)
    text!(ax, 3.45, 0.05; text="x", align=(:right, :bottom), fontsize=11)
    text!(ax, 0.1, 3.45; text="y", align=(:left, :top), fontsize=11)
    ax.xticks = -3:3
    ax.yticks = -3:3
    xlims!(ax, -3.5, 3.5)
    ylims!(ax, -3.5, 3.5)
    return ax
end

function traj!(ax, coefs, u0, tspan; color)
    p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
    sol, _ = solve_traj(derivatives, collect(u0), p, tspan, 4000)
    lines!(ax, sol[1, :], sol[2, :]; color, linewidth=0.8)
    return ax
end

function panel_label!(fig, i, s)
    Label(fig[1, i]; text=s, fontsize=17, font=:bold, tellwidth=false,
            halign=:left, valign=:bottom)
    return fig
end

function create_plot()
    fig = Figure(size=(560, 325))
    axs = [Axis(fig[2, i]; aspect=DataAspect()) for i in 1:2]

    # a：星形结点 A = I，任何方向都是特征方向；标出两族对角轨线
    star = (1, 0, 0, 1)
    base_panel!(axs[1], star)
    lines!(axs[1], [-3.5, 3.5], [0, 0]; color="#8b1a1a", linewidth=0.8)
    lines!(axs[1], [0, 0], [-3.5, 3.5]; color="#806000", linewidth=0.8)
    lines!(axs[1], [-3.5, 3.5], [-3.5, 3.5]; color="#e6b800", linewidth=0.8)
    lines!(axs[1], [-3.5, 3.5], [3.5, -3.5]; color="#d62728", linewidth=0.8)

    # b：退化结点 J = [[1,0],[1,1]]，唯一特征方向 (0,1)（竖线）
    # 轨线 y = x(y0/x0 + ln(x/x0))：x0<0 支有极大、x0>0 支有极小，两端竖直
    degen = (1, 0, 1, 1)
    base_panel!(axs[2], degen)
    lines!(axs[2], [0, 0], [-3.5, 3.5]; color="#8b1a1a", linewidth=0.8)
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
