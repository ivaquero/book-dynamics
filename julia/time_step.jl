# 递归时滞方程 x'(t) = -x(t-1) 的步段解析解
# 由 piecewise_time_functions 精确递推 x_j(t) = x_{j-1}(j-1) - ∫_{j-1}^t x_{j-1}(ξ-1) dξ。
# funcs[k]（1 基）= x_{k-1}，定义在 [k-2, k-1]，故 t ∈ [m, m+1) 须取 floor(t)+2 段；
# 基线（t = 0, 0.5, 1, 1.5, 2）：1, 0.5, 0, -0.375, -0.5（与正文手算逐点一致）。
#
# 复现样式（原图为 Plots.jl GR 默认风）：绘图区 #EAEAF2 淡紫灰底、白色网格线、
# 无边框、内 tick；曲线 #4C72B0；xticks 0:2:10、yticks -0.4:0.2:1.0。
# 运行（仓库根目录）：julia --project julia/time_step.jl
# 输出：images/time-step.svg

using CairoMakie
using Dynamics

const TMAX = 10

# 分段取值：t ∈ [−1, 0) 用历史段（下标 1），t ∈ [m, m+1)（m ≥ 0）用第 m+2 段。
segment_at(funcs, ti) = funcs[clamp(floor(Int, ti) + 2, 1, TMAX + 1)](ti)

function main()
    funcs = piecewise_time_functions(TMAX)
    t = range(-1, TMAX; length=1000)
    y = [segment_at(funcs, ti) for ti in t]

    fig = Figure(size=(538, 460))
    ax = Axis(fig[1, 1];
        xlabel="t", ylabel="x(t)",
        limits=(-1.25, 10.5, -0.66, 1.14),
        xticks=0:2:10, yticks=collect(range(-0.4, 1.0; step=0.2)),
        backgroundcolor=RGBf(0.918, 0.918, 0.949),  # #EAEAF2
        xgridcolor=:white, ygridcolor=:white,
        xgridwidth=2.0, ygridwidth=2.0,
        xticklabelsize=16, yticklabelsize=16,
        xlabelsize=19, ylabelsize=19,
        xticksize=7, yticksize=7,
        xtickalign=1, ytickalign=1,
        xtickcolor=RGBf(0.15, 0.15, 0.15), ytickcolor=RGBf(0.15, 0.15, 0.15),
        xtickwidth=1.4, ytickwidth=1.4,
        leftspinevisible=false, rightspinevisible=false,
        topspinevisible=false, bottomspinevisible=false)

    lines!(ax, collect(t), y; color=RGBf(0.298, 0.447, 0.690), linewidth=2.3)  # #4C72B0

    out = Dynamics.save(fig, "time-step")
    println("基线：", [round(segment_at(funcs, ti); digits=6)
                       for ti in (0.0, 0.5, 1.0, 1.5, 2.0)])
    println("图已保存：", out)
end

main()
