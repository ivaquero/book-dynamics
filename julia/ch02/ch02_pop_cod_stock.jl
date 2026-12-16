# 纽芬兰鳕鱼生物量变化（1960–2000）
# 数据：data/pop-cod.csv
# 转写自 pop.ipynb「Cod Stock」
# 运行（仓库根目录）：julia --project julia/ch02/ch02_pop_cod_stock.jl
# 输出：images/pop-cod-stock.png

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

function create_cod_stock_plot()
    _, rows = _read_pop_rows("pop-cod.csv")
    year = [parse(Float64, r[1]) for r in rows]
    biomass = [parse(Float64, r[2]) for r in rows]
    # 透明背景：Figure 与 Axis 均不绘制背景色块
    bg = :transparent

    fig = Figure(size=(800, 400); backgroundcolor=bg)
    ax = Axis(fig[1, 1];
        title=_ZH ? "纽芬兰鳕鱼生物量变化（1960 - 2000）" :
              "Newfoundland cod biomass (1960-2000)",
        backgroundcolor=bg, xgridvisible=false,
        ygridcolor="#d8d2c7", ygridwidth=1.3)

    lines!(ax, year, biomass; color="#0f3323", linewidth=3)
    scatter!(ax, year, biomass; color="#00507a", strokecolor="#0f3323",
        strokewidth=1.2, markersize=8)
    for (x, y) in zip(year, biomass)
        text!(ax, x + 1.05, y; text=@sprintf("%g", y), fontsize=10)
    end
    xlims!(ax, 1958, 2008)
    ylims!(ax, 0, 86)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_cod_stock_plot()
    return fig, Dynamics.save(fig, "pop-cod-stock")
end

main()
