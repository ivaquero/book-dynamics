# 庞加莱截面概念图：螺旋轨线自 Σ（正 x 轴）出发绕行，每圈交回截面一次
# 运行（仓库根目录）：julia --project julia/ch04/ch04_map_poincare.jl
# 输出：images/poincare-sec.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    traj, _ = solve_traj(poincare_derivatives, [1.0, 0.0], NamedTuple(),
                         (0.0, 6.4 * pi), 6001)
    xs, ys = traj[1, :], traj[2, :]

    fig = Figure(size = (620, 460))
    ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "y",
              limits = ((-1.15, 1.3), (-1.15, 1.15)), aspect = DataAspect(),
              xticklabelsize = 15, yticklabelsize = 15)

    lines!(ax, xs, ys; color = :black, linewidth = 1.3)

    # 截面射线 Σ：正 x 轴
    lines!(ax, [0.0, 1.1], [0.0, 0.0]; color = :black, linewidth = 1.8)

    # 数值求返回点：逆时针流在正 x 轴上 y 由负穿正（截面方向约定）
    hits = Float64[1.0]   # 起点 (1,0) 本身即 r0
    for i in firstindex(xs):(lastindex(xs) - 1)
        if ys[i] < 0 <= ys[i+1] && xs[i] > 0
            w = -ys[i] / (ys[i+1] - ys[i])
            push!(hits, xs[i] + w * (xs[i+1] - xs[i]))
        end
    end
    scatter!(ax, hits, zeros(length(hits)); color = :crimson, markersize = 5,
            marker = :circle, strokecolor = :white, strokewidth = 0.6)

    text!(ax, Point2f(1.12, 0.0); text = rich("Σ"),
          align = (:left, :bottom), fontsize = 17)
    text!(ax, Point2f(1.0, -0.055); text = rich("r", subscript("0")),
          align = (:center, :top), fontsize = 16)
    text!(ax, Point2f(hits[2], 0.05); text = rich("r", subscript("1")),
          align = (:center, :bottom), fontsize = 16)
    text!(ax, Point2f(-0.02, -0.055); text = "0",
          align = (:right, :top), fontsize = 15)

    return fig, Dynamics.save(fig, "poincare-sec")
end

main()
