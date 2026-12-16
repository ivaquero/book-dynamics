# 四种典型种群时间序列：稳定平衡、规则振荡、混沌乱跳、突然崩溃
# 数据：data/population.csv
# 转写自 pop.ipynb「种群数据」
# 运行（仓库根目录）：julia --project julia/ch02/ch02_pop_mode.jl
# 输出：images/pop-mode.png

using CairoMakie
using Dynamics

const _ZH = book_zh_enabled()

const _POP_DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data"))

"""按表头读取 CSV，返回 `(header, rows)`，单元格均为字符串。"""
function _read_pop_rows(name)
    lines = strip.(filter(l -> !isempty(strip(l)), readlines(joinpath(_POP_DATA_DIR, name))))
    header = strip.(split(lines[1], ','))
    rows = [strip.(split(line, ',')) for line in lines[2:end]]
    return header, rows
end

function create_population_modes_plot()
    _, rows = _read_pop_rows("population.csv")
    xs = [parse(Float64, r[1]) for r in rows]
    ys = [parse(Float64, r[2]) for r in rows]
    series = [r[3] for r in rows]
    label_en = Dict("稳定平衡" => "stable equilibrium", "规则振荡" => "regular oscillation",
        "混沌乱跳" => "chaotic jumps", "突然崩溃" => "sudden collapse")
    color_map = Dict(
        "稳定平衡" => "#A3A500",
        "规则振荡" => "#C77CFF",
        "混沌乱跳" => "#F8766D",
        "突然崩溃" => "#00BFC4",
    )

    fig = Figure(size=(500, 400); backgroundcolor=:white)
    ax = Axis(fig[1, 1];
        xlabel=_ZH ? "时间" : "time",
        ylabel=_ZH ? "种群数量" : "population",
        limits=(0.6, 10.4, -4, 84),
        xticks=[2.5, 5.0, 7.5, 10.0], yticks=0:20:80,
        topspinevisible=true, rightspinevisible=true,
        xgridcolor="#dedede", ygridcolor="#dedede")
    # 原图图例按中文名称排序：混沌乱跳、稳定平衡、突然崩溃、规则振荡
    for s in sort(unique(series))
        idx = findall(==(s), series)
        scatterlines!(ax, xs[idx], ys[idx]; color=color_map[s],
            linewidth=1.5, marker=:circle, markersize=6,
            label=_ZH ? s : label_en[s])
    end
    Legend(fig[0, 1], ax, "series"; orientation=:horizontal,
        framevisible=false, nbanks=1, labelsize=9, titleposition=:left)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_population_modes_plot()
    return fig, Dynamics.save(fig, "pop-mode")
end

main()
