# 递归时滞方程的分段函数图
# 由 piecewise_time_functions 精确递推 x_j(t) = x_{j-1}(j-1) - ∫_{j-1}^t x_{j-1}(ξ-1) dξ。
# funcs[k]（1 基）= x_{k-1}，定义在 [k-2, k-1]，故 t ∈ [m, m+1) 须取 floor(t)+2 段；
# 基线（t = 0, 0.5, 1, 1.5, 2）：1, 0.5, 0, -0.375, -0.5（与正文手算逐点一致）。

using CairoMakie
using Dynamics

const TMAX = 10

# 分段取值：t ∈ [−1, 0) 用历史段（下标 1），t ∈ [m, m+1)（m ≥ 0）用第 m+2 段。
segment_at(funcs, ti) = funcs[clamp(floor(Int, ti) + 2, 1, TMAX + 1)](ti)

function main()
    funcs = piecewise_time_functions(TMAX)
    t = range(-1, TMAX; length=1000)
    y = [segment_at(funcs, ti) for ti in t]

    book_theme!()
    fig = Figure(size=(520, 340))
    ax = Axis(fig[1, 1]; xlabel="t", ylabel="x(t)", limits=(-1, TMAX, nothing, nothing))
    lines!(ax, collect(t), y; color=:blue, linewidth=1.4)
    out = Dynamics.save(fig, "time-step")
    println("基线：", [round(segment_at(funcs, ti); digits=6)
                       for ti in (0.0, 0.5, 1.0, 1.5, 2.0)])
    println("图已保存：", out)
end

main()
