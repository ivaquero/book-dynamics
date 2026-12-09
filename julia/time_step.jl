# 递归时滞方程的分段函数图
# 由 piecewise_time_functions 精确递推 x_j(t) = x_{j-1}(j-1) - ∫_{j-1}^t x_{j-1}(ξ-1) dξ，
# 基线（t = 0, 0.5, 1, 1.5, 2）为 1, 1, 0, -0.5, -0.5。

using CairoMakie
using Dynamics

const TMAX = 10

function main()
    funcs = piecewise_time_functions(TMAX)
    t = range(-1, TMAX; length=1000)
    y = [funcs[clamp(floor(Int, ti), 0, TMAX) + 1](ti) for ti in t]

    book_theme!()
    fig = Figure(size=(520, 340))
    ax = Axis(fig[1, 1]; xlabel="t", ylabel="x(t)", limits=(-1, TMAX, nothing, nothing))
    lines!(ax, collect(t), y; color=:blue, linewidth=1.4)
    out = Dynamics.save(fig, "time-step")
    println("基线：", [round(funcs[clamp(floor(Int, ti), 0, TMAX) + 1](ti); digits=6)
                       for ti in (0.0, 0.5, 1.0, 1.5, 2.0)])
    println("图已保存：", out)
end

main()
