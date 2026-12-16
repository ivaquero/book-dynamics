# 第 11 章「迭代函数系统」配图：Barnsley 蕨的概率版 IFS。
# 忠实复刻 book-probability/python/fractals.py 的 fractals/fern：四条仿射映射按
# 0.85 / 0.07 / 0.07 / 0.01 抽取，5 万点，绿色散点，figsize 6×9。
# 运行（仓库根目录）：julia --project julia/ch11/ch11_fern_ifs.jl
# 输出：images/fern-ifs.png

using CairoMakie
using Dynamics

const NAME = "fern-ifs"

function main()
    book_theme!()
    xs, ys = barnsley_fern(50_000; seed=1)

    fig = Figure(size=(600, 900))
    ax = Axis(fig[1, 1]; title="Barnsley Fern")
    scatter!(ax, xs, ys; markersize=0.2, color=:green)
    hidedecorations!(ax)
    hidespines!(ax)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
