# Mandelbrot 集边界结构示意图（对照原图 images/mandelbrot-boundary.png 复现）
# 解析线稿：主心形（周期 1  bulb，c(θ) = e^{iθ}/2 − e^{2iθ}/4）+ 周期 2 圆盘
# |c+1| = 1/4 + Re/Im 参考线；两叶在 c = −0.75 外切（正文 L215 的推导对象）。
# 运行（仓库根目录）：julia --project julia/ch11/ch11_mandelbrot_boundary.jl
# 输出：images/mandelbrot-boundary.png

using CairoMakie
using Dynamics

function main()
    book_theme!()

    fig = Figure(size = (625, 500))
    ax = Axis(fig[1, 1];
        limits = (-1.42, 0.42, -0.78, 0.78), aspect = DataAspect(),
        xlabel = "Re z", ylabel = "Im z",
        xticks = -1.25:0.25:0.25, yticks = -0.6:0.2:0.6,
        xticklabelsize = 19, yticklabelsize = 19,
        xlabelsize = 22, ylabelsize = 22,
        xticksize = 9, yticksize = 9,
        xtickalign = -1, ytickalign = -1,
        spinewidth = 1.6,
        xgridvisible = false, ygridvisible = false)

    # 主心形（周期 1 分量）
    θ = range(0, 2π; length = 800)
    cx = @. 0.5cos(θ) - 0.25cos(2θ)
    cy = @. 0.5sin(θ) - 0.25sin(2θ)
    lines!(ax, cx, cy; color = :black, linewidth = 2.3)

    # 周期 2 圆盘 |c + 1| = 1/4
    lines!(ax, -1.0 .+ 0.25cos.(θ), 0.25sin.(θ); color = :black, linewidth = 2.3)

    # 参考线（横贯视图）
    lines!(ax, [-1.42, 0.42], [0.0, 0.0]; color = :black, linewidth = 1.4)
    lines!(ax, [0.0, 0.0], [-0.78, 0.78]; color = :black, linewidth = 1.4)

    # 标注（原图字号大，两行居中于圆盘、单行居中于心形右半）
    text!(ax, Point2f(-1.0, 0.0); text = "Period\ntwo", fontsize = 25,
        align = (:center, :center))
    text!(ax, Point2f(-0.18, 0.0); text = "Period one", fontsize = 25,
        align = (:center, :center))

    return fig, Dynamics.save(fig, "mandelbrot-boundary")
end

main()
