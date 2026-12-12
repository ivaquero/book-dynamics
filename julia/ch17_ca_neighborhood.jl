# 初等细胞自动机的邻域类型示意：一维半径 1、半径 2，二维 von Neumann 与 Moore 邻域。
# 中心细胞染深红，半径 1 的邻居浅蓝，半径 2 的外环更淡；被更新细胞只读这些格。
# 二维面板的染色格直接取自 CellularAutomata.neighborhood_offsets，与演化核同一来源。
# 运行（仓库根目录）：julia --project julia/ch17_ca_neighborhood.jl
# 输出：images/ca-neighborhood.svg

using CairoMakie
using Dynamics

const STROKE = colorant"#b8c3cd"
const CENTER = colorant"#8b1a1a"
const NEAR = colorant"#cfe0ef"
const FAR = colorant"#eef4fa"
const WHITE = colorant"#ffffff"
const LABELS = ("a", "b", "c", "d")

function cell!(ax, x, y; color)
    poly!(ax, [(x - 1, y - 1), (x, y - 1), (x, y), (x - 1, y)];
        color, strokecolor=STROKE, strokewidth=0.7)
    return nothing
end

function frame!(grid, r, c, xlims, ylims)
    ax = Axis(grid[r, c]; aspect=DataAspect())
    hidedecorations!(ax)
    hidespines!(ax)
    xlims!(ax, xlims...)
    ylims!(ax, ylims...)
    Label(grid[r, c, TopLeft()]; text="(" * LABELS[r * 2 - 2 + c] * ")",
        fontsize=14, font=:bold, tellwidth=false, tellheight=false,
        padding=(4, 0, 0, 2))
    return ax
end

"""一维条带：`n` 格、中心第 `c0` 格，半径 `r` 内的邻居按层次染色。"""
function strip!(ax, n, c0, r)
    for i in 1:n
        d = abs(i - c0)
        color = d == 0 ? CENTER : d > r ? WHITE : (d == 1 ? NEAR : FAR)
        cell!(ax, i, 1; color)
    end
    return ax
end

"""二维方格网格：`marks` 以 (i, j) 为键，未列出的格留白。"""
function square!(ax, n; marks)
    for i in 1:n, j in 1:n
        cell!(ax, i, j; color=get(marks, (i, j), WHITE))
    end
    return ax
end

"""由规则的邻域偏移集生成染色表：中心红、偏移蓝。"""
function marks_from_offsets(offsets; center=(3, 3))
    marks = Dict{Tuple{Int,Int},Any}(center => CENTER)
    for (di, dj) in offsets
        marks[(center[1] + di, center[2] + dj)] = NEAR
    end
    return marks
end

function note!(ax, x, y, s)
    text!(ax, x, y; text=s, fontsize=10, color=:dimgrey, align=(:center, :center))
    return nothing
end

function main()
    book_theme!()
    fig = Figure(size=(620, 430))
    grid = GridLayout(tight=true)
    fig[1, 1] = grid

    # a：一维，半径 r = 1（邻居 2 个，输入模式 2³ = 8 种）
    ax1 = frame!(grid, 1, 1, (0, 8), (-0.7, 2.1))
    strip!(ax1, 7, 4, neighborhood_radius(DCA(30; radius=1)))
    note!(ax1, 4, 1.75, "r = 1")

    # b：一维，半径 r = 2（邻居 4 个，输入模式 2⁵ = 32 种）
    ax2 = frame!(grid, 1, 2, (0, 10), (-0.7, 2.1))
    strip!(ax2, 9, 5, neighborhood_radius(DCA(30; radius=2)))
    note!(ax2, 5, 1.75, "r = 2")

    # c：von Neumann 邻域（上下左右 4 格）
    ax3 = frame!(grid, 2, 1, (-0.6, 5.6), (-1.2, 5))
    square!(ax3, 5; marks=marks_from_offsets(neighborhood_offsets(VonNeumann(1))))
    note!(ax3, 2.5, -0.7, "VonNeumann(1)")

    # d：Moore 邻域（含对角，共 8 格）
    ax4 = frame!(grid, 2, 2, (-0.6, 5.6), (-1.2, 5))
    square!(ax4, 5; marks=marks_from_offsets(neighborhood_offsets(Moore(1))))
    note!(ax4, 2.5, -0.7, "Moore(1)")

    return fig, Dynamics.save(fig, "ca-neighborhood")
end

main()
