# 第 11 章「IFS 与自相似」配图：递归四分方格。
# 忠实复刻 book-probability/python/fractals.py 的 fractals/sierpinski_square：
# 起点 (−100,−100)、边长 100、递归 3 层，最小方格蓝色、祖先方格浅灰。
# 运行（仓库根目录）：julia --project julia/ch11/ch11_sierpinski_square.jl
# 输出：images/sierpinski-square.png

using CairoMakie
using Dynamics

const NAME = "sierpinski-square"

function main()
    book_theme!()
    squares = sierpinski_squares(-100.0, -100.0, 100.0, 3)

    fig = Figure(size=(600, 600))
    ax = Axis(fig[1, 1]; title="Sierpinski Squares")
    for s in squares
        x, y, side = s.x, s.y, s.side
        col = s.level == 0 ? :blue : :lightgray
        lines!(ax, [x, x + side, x + side, x, x],
            [y, y, y + side, y + side, y]; color=col)
    end
    ax.aspect = DataAspect()
    hidedecorations!(ax)
    hidespines!(ax)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
