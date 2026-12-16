# 猞猁与野兔数量周期（1845–1935）
# 数据：data/pop-hare.csv
# 转写自 pop.ipynb「Hare-Lynx」
# 运行（仓库根目录）：julia --project julia/ch02/ch02_pop_hare_lynx.jl
# 输出：images/pop-hare-lynx.png

using CairoMakie
using Dynamics
using Printf

const _ZH = book_zh_enabled()

const _POP_DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data"))

"""按表头读取 CSV，返回 `(header, rows)`，单元格均为字符串。"""
function _read_pop_rows(name)
    lines = strip.(filter(l -> !isempty(strip(l)), readlines(joinpath(_POP_DATA_DIR, name))))
    header = strip.(split(lines[1], ','))
    rows = [strip.(split(line, ',')) for line in lines[2:end]]
    return header, rows
end

function create_hare_lynx_plot()
    _, rows = _read_pop_rows("pop-hare.csv")
    year = [parse(Float64, r[1]) for r in rows]
    hare = [parse(Float64, r[2]) for r in rows]
    lynx = [parse(Float64, r[3]) for r in rows]
    # 透明背景：Figure 与 Axis 均不绘制背景色块
    bg = :transparent
    green, dark, blue = "#5d955d", "#173627", "#4c98c8"

    fig = Figure(size=(800, 400); backgroundcolor=bg)
    ax = Axis(fig[1, 1];
        title=_ZH ? "猞猁与野兔数量周期（1845 - 1935）" :
              "Hare and lynx cycles (1845-1935)",
        backgroundcolor=bg, xgridvisible=false,
        ygridcolor="#d0c7b8", ygridwidth=1.2)

    scatterlines!(ax, year, hare; color=green, linewidth=2.5,
        marker=:circle, markersize=6, markercolor=blue,
        label=_ZH ? "野兔指数" : "hare")
    scatterlines!(ax, year, lynx; color=dark, linewidth=2.5,
        marker=:circle, markersize=6, markercolor=dark,
        label=_ZH ? "猞猁指数" : "lynx")

    for (x, y) in zip(year, hare)
        text!(ax, x + 1.0, y - 2; text=@sprintf("%g", y), color=green,
            fontsize=9, align=(:left, :center))
    end
    for (x, y) in zip(year, lynx)
        text!(ax, x + 1.0, y - 1; text=@sprintf("%g", y), color=dark,
            fontsize=9, align=(:left, :center))
    end
    xlims!(ax, 1841, 1939)
    ylims!(ax, 16, 112)
    axislegend(ax; position=:ct, orientation=:horizontal, framevisible=false,
        labelsize=10)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_hare_lynx_plot()
    return fig, Dynamics.save(fig, "pop-hare-lynx")
end

main()
