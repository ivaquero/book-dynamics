# 第 11 章「分形曲线」配图：三阶 Koch 雪花。
# 忠实复刻 book-probability/python/fractals.py 的 fractals/koch_flake：
# 三条 Koch 边首尾相接，size=400、n=3、起点 (−200,100)，蓝色实线。
# 运行（仓库根目录）：julia --project julia/ch11/ch11_koch_flake.jl
# 输出：images/koch-flake.png

using CairoMakie
using Dynamics

const NAME = "koch-flake"

function main()
    book_theme!()
    pts = turtle_walk(snowflake_cmds(400.0, 3), (-200.0, 100.0))

    fig = Figure(size=(600, 600))
    ax = Axis(fig[1, 1]; title="Koch Snowflake")
    lines!(ax, first.(pts), last.(pts); color=:blue, linewidth=2.0)
    ax.aspect = DataAspect()
    hidedecorations!(ax)
    hidespines!(ax)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
