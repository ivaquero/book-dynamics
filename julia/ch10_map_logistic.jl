# Logistic 映射 f(x)=μx(1-x) 示意：纯抛物线（按 μ=4 画，顶点即 μ/4），L 形轴框
# 复现 images/logistic.png 原图版式
# 运行（仓库根目录）：julia --project julia/ch10_map_logistic.jl
# 输出：images/logistic.svg

using CairoMakie
using Dynamics

function main()
    book_theme!()
    f(x) = 4.0 * x * (1 - x)

    fig = Figure(size = (520, 430))
    ax = Axis(fig[1, 1]; xlabel = "x", ylabel = rich("f", subscript("μ")),
              limits = ((-0.07, 1.1), (-0.07, 1.16)),
              xticks = [1], yticks = [],
              xticklabelsize = 16, ylabelsize = 17, xlabelsize = 17,
              rightspinevisible = false, topspinevisible = false,
              spinewidth = 1.0, ygridvisible = false, xgridvisible = false)

    rg = range(0, 1, 300)
    lines!(ax, rg, f.(rg); color = :black, linewidth = 1.4)

    # y 轴顶端 μ/4 标注（原图置于轴顶上方）
    text!(ax, Point2f(0.005, 1.02); text = "μ / 4",
          align = (:left, :bottom), fontsize = 17)
    # 原点 0（两轴共用起点，置于原点左下）
    text!(ax, Point2f(-0.012, -0.015); text = "0",
          align = (:right, :top), fontsize = 15)

    return fig, Dynamics.save(fig, "logistic")
end

main()
