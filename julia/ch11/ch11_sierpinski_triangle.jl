# 第 11 章「IFS 与自相似」配图：递归填充三角形。
# 忠实复刻 book-probability/python/fractals.py 的 fractals/sierpinski_triangle：
# 顶点 (−100,−50)/(0,100)/(100,−50)、递归 3 层，每一深度用一种颜色填充。
# 运行（仓库根目录）：julia --project julia/ch11/ch11_sierpinski_triangle.jl
# 输出：images/sierpinski-triangle.png

using CairoMakie
using Dynamics

const NAME = "sierpinski-triangle"
const COLORMAP = (:blue, :red, :green, :white, :yellow, :violet, :orange)

function main()
    book_theme!()
    tris = sierpinski_triangles([(-100, -50), (0, 100), (100, -50)], 3)

    fig = Figure(size=(600, 600))
    ax = Axis(fig[1, 1]; title="Sierpinski Triangles")
    for (vertices, lvl) in tris
        poly!(ax, vertices; color=COLORMAP[lvl + 1],
            strokecolor=:black, strokewidth=0.3)
    end
    ax.aspect = DataAspect()
    hidedecorations!(ax)
    hidespines!(ax)
    autolimits!(ax)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
