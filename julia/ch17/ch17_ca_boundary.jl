# 一维元胞自动机的四种边界处理：周期、固定、绝热、反射。
# 实线格为内部 12 格（深灰 = 活，白 = 死），两端虚线格是边界外的“虚拟邻居”，
# 蓝色箭头指出该虚拟邻居的状态来自哪一格；固定边界的虚拟格恒取常量 0。
# 周期、固定、反射三面板的虚拟格状态不手写，而由 CellularAutomata 单步结果反推：
# 规则 240 的输出等于左邻居、规则 170 的输出等于右邻居，故第 1 格（第 N 格）
# 的下一状态就是其左（右）虚拟邻居的取值。绝热边界包内未提供，按定义直接取边界态。
# 运行（仓库根目录）：julia --project julia/ch17/ch17_ca_boundary.jl
# 输出：images/ca-boundary.png

using CairoMakie
using Dynamics

const STROKE = colorant"#b8c3cd"
const GHOST_STROKE = colorant"#8c98a4"
const LIVE = colorant"#2b2b2b"
const DEAD = colorant"#ffffff"
const LINK = colorant"#4c72b0"
const LABELS = ("a", "b", "c", "d")

const S = [1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1]   # 四幅面板共用同一初态
const N = length(S)
const COPY_LEFT = 240    # 输出 = 左邻居
const COPY_RIGHT = 170   # 输出 = 右邻居

paint(v) = v == 1 ? LIVE : DEAD

"""包内边界语义下，第 1 格的左虚拟邻居与第 N 格的右虚拟邻居。"""
function ghosts(boundary)
    left = next_state(DCA(COPY_LEFT), S; boundary)[begin]
    right = next_state(DCA(COPY_RIGHT), S; boundary)[end]
    return Int(left), Int(right)
end

function cell!(ax, x; color, ghost=false)
    xs, ys = [x - 1.0, x, x, x - 1], [0.0, 0, 1, 1]
    poly!(ax, [(xs[i], ys[i]) for i in eachindex(xs)]; color,
        strokecolor=ghost ? GHOST_STROKE : STROKE, strokewidth=0.7)
    ghost && lines!(ax, [xs..., xs[1]], [ys..., ys[1]];
        color=GHOST_STROKE, linestyle=:dash, linewidth=1.0)
    return nothing
end

function strip!(ax, gl, gr)
    cell!(ax, 0; color=paint(gl), ghost=true)
    for i in eachindex(S)
        cell!(ax, i; color=paint(S[i]))
    end
    cell!(ax, N + 1; color=paint(gr), ghost=true)
    return ax
end

function link!(ax, x_from, x_to)
    arrows2d!(ax, [x_from - 0.5], [1.4], [x_to - x_from], [0.0]; normalize=false,
        color=LINK, shaftwidth=1.1, tipwidth=3.2, tiplength=4.5)
    return nothing
end

function frame!(grid, r, c)
    ax = Axis(grid[r, c]; aspect=DataAspect())
    hidedecorations!(ax)
    hidespines!(ax)
    xlims!(ax, -0.7, N + 1.7)
    ylims!(ax, -0.35, 2.35)
    Label(grid[r, c, TopLeft()]; text="(" * LABELS[r*2-2+c] * ")",
        fontsize=14, font=:bold, tellwidth=false, tellheight=false,
        padding=(4, 0, 0, 2))
    return ax
end

function zero_label!(ax, x)
    text!(ax, x - 0.5, 0.5; text="0", fontsize=10, color=:dimgrey,
        align=(:center, :center))
    return nothing
end

function main()
    book_theme!()
    fig = Figure(size=(700, 330))
    grid = GridLayout(tight=true)
    fig[1, 1] = grid

    # a：周期边界——两端相接，左虚拟邻居即第 N 格，右虚拟邻居即第 1 格
    axa = frame!(grid, 1, 1)
    strip!(axa, ghosts(Periodic())...)
    arc = [(0.5 + (N + 1) * s / 100, 1.12 + 0.5 * sin(π * s / 100)) for s in 0:100]
    lines!(axa, first.(arc), last.(arc); color=LINK, linestyle=:dash, linewidth=0.9)

    # b：固定边界——边界外一律取常量 0
    axb = frame!(grid, 1, 2)
    strip!(axb, ghosts(ConstantBoundary(0))...)
    zero_label!(axb, 0)
    zero_label!(axb, N + 1)

    # c：绝热边界——虚拟邻居复制最近的边界格（包内无此取法，按定义给出）
    axc = frame!(grid, 2, 1)
    strip!(axc, S[begin], S[end])
    link!(axc, 1, 0)
    link!(axc, N, N + 1)

    # d：反射边界——虚拟邻居取镜像，即第二格的复制
    axd = frame!(grid, 2, 2)
    strip!(axd, ghosts(Reflecting())...)
    link!(axd, 2, 0)
    link!(axd, N - 1, N + 1)

    return fig, Dynamics.save(fig, "ca-boundary")
end

main()
