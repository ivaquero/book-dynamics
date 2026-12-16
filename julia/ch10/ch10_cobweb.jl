# Logistic 映射蛛网图 + 时间序列
# 运行（仓库根目录）：julia --project julia/ch10/ch10_cobweb.jl
# 输出：images/cobweb.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    r, x_init, steps = 4.0, 0.01, 50
    T_series, X_series, T_curve, X_curve = prepare_cobweb_data(r, x_init, steps)

    fig = Figure(size=(960, 420))
    ax1 = Axis(fig[1, 1]; xlabel="x", ylabel="T(x)", limits=(0, 1, 0, 1.1))
    x, y = x_init, 0.0
    for _ in 1:steps
        yn = logistic_map(x, r)
        lines!(ax1, [x, x], [y, yn]; color=:blue, linewidth=0.5)
        lines!(ax1, [x, yn], [yn, yn]; color=:blue, linewidth=0.5)
        x, y = yn, yn
    end
    lines!(ax1, T_curve, X_curve; color=:black)
    lines!(ax1, T_curve, T_curve; color=:grey)

    ax2 = Axis(fig[1, 2]; xlabel="t", ylabel="x", limits=(0, steps, 0, 1.1))
    lines!(ax2, T_series, X_series; color=:blue)
    scatter!(ax2, T_series, X_series; color=:black, markersize=3)
    return fig, Dynamics.save(fig, "cobweb")
end

main()
