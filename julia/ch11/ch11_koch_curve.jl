# 第 11 章「分形曲线」配图：三阶 Koch 曲线。
# 忠实复刻 book-probability/python/fractals.py 的 fractals/koch_curve：
# 海龟命令 0°/60°/−120°/60°，size=600、n=3、起点 (−300,−50)，蓝色实线。
# 运行（仓库根目录）：julia --project julia/ch11/ch11_koch_curve.jl
# 输出：images/koch-curve.png

using CairoMakie
using Dynamics

const NAME = "koch-curve"

function main()
    book_theme!()
    pts = turtle_walk(koch_cmds(600.0, 3), (-300.0, -50.0))

    fig = Figure(size=(800, 400))
    ax = Axis(fig[1, 1]; xlabel="x", ylabel="y", title="Koch Curve")
    lines!(ax, first.(pts), last.(pts); color=:blue, linewidth=2.0)
    ax.aspect = DataAspect()
    hidedecorations!(ax)
    hidespines!(ax)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
