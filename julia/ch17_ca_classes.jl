# Wolfram 四类行为的时空图：规则 250（I 类）、18（II 类）、30（III 类）、110（IV 类）。
# 环（周期边界）长 201，演化 140 步，初态按 p = 0.5 随机取活；时间自上而下增大。
# 规则号经随机初态的收敛性筛选：250 于第 7 步起整环全活（逐格周期 1）；
# 18 的斑图稀疏、多数格点很快定常或两拍振荡，但整条构型在 140 步内不严格重复；
# 30 与 110 无周期，其中 110 有 41 格落入周期 7 的背景、其余嵌着可长距离传播的结构，故列为复杂型。
# 像素图直接存 SVG 会把每格画成矩形（体积上百 MB），故沿用 ch11 的做法：
# 先渲染 PNG，再以 base64 内嵌进一层 SVG 外壳。
# 运行（仓库根目录）：julia --project julia/ch17_ca_classes.jl
# 输出：images/ca-four-classes.svg

using CairoMakie
using Dynamics
using Random
using Base64

const N = 201
const T = 140
const SEED = 20261212
const FIGSIZE = (760, 470)
const PX = 2
const RULES = (250, 18, 30, 110)
const CLASS = ("class I", "class II", "class III", "class IV")

"""随机初态：每格以 p = 0.5 置活，流由 SEED 固定，保证成图可复现。"""
function random_row(n::Integer; p=0.5, seed=SEED)
    rng = MersenneTwister(seed)
    return Int[rand(rng) < p ? 1 : 0 for _ in 1:n]
end

function panel!(fig, r, c, rule, cls)
    M = ca_evolve(rule, random_row(N), T)
    ax = Axis(fig[r, c]; aspect=DataAspect(), title="rule $rule   $cls",
        xgridvisible=false, ygridvisible=false,
        xticklabelsvisible=false, yticklabelsvisible=false,
        xticksvisible=false, yticksvisible=false, xticksize=0, yticksize=0,
        leftspinevisible=true, rightspinevisible=false,
        topspinevisible=true, bottomspinevisible=true, spinewidth=0.6,
        titlesize=12)
    image!(ax, (0, N), (0, T), Float64.(M); colormap=[:white, :black],
        colorrange=(0, 1), interpolate=false)
    ylims!(ax, T, 0)      # t = 0 置于顶部
    return ax
end

function embed_png_as_svg!(fig; w=FIGSIZE[1] * PX, h=FIGSIZE[2] * PX)
    png_path = joinpath(tempdir(), "dynam_ca_$(getpid()).png")
    CairoMakie.save(png_path, fig; px_per_unit=PX)
    b64 = base64encode(read(png_path))
    rm(png_path; force=true)
    svg = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="$w" height="$h" viewBox="0 0 $w $h">
<image width="$w" height="$h" href="data:image/png;base64,$b64"/>
</svg>
"""
    # 输出名写成字面量，供 julia/verify_figures.jl 的溯源正则识别
    path = Dynamics.figure_path("ca-four-classes"; fmt="svg")
    open(path, "w") do io
        write(io, svg)
    end
    return path
end

function main()
    book_theme!()
    fig = Figure(size=FIGSIZE)
    for (k, rule) in enumerate(RULES)
        panel!(fig, 1 + (k - 1) ÷ 2, 1 + (k - 1) % 2, rule, CLASS[k])
    end
    return fig, embed_png_as_svg!(fig)
end

main()
