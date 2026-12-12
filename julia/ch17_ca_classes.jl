# Wolfram 四类行为的时空图：规则 250（I 类）、18（II 类）、30（III 类）、110（IV 类）。
# 环（周期边界）长 201，演化 140 步，初态按 p = 0.5 随机取活；时间自上而下增大。
# 规则号经随机初态的收敛性筛选：250 于第 7 步起整环全活（逐格周期 1）；
# 18 的斑图稀疏、多数格点很快定常或两拍振荡，但整条构型在 140 步内不严格重复；
# 30 与 110 无周期，其中 110 有 41 格落入周期 7 的背景、其余嵌着可长距离传播的结构，故列为复杂型。
# 像素图直接存 SVG 会把每格画成矩形（体积上百 MB），故沿用 ch11 的做法：
# 先渲染 PNG，再以 base64 内嵌进一层 SVG 外壳。
# 成图之外，脚本末尾还打印题注用到的全部统计量（逐格周期分布、末 30 步密度、
# 整环首次全活与整环严格周期，以及规则 90 的两条恒等式），供正文数字溯源。
# 运行（仓库根目录）：julia --project julia/ch17_ca_classes.jl
# 输出：images/ca-four-classes.svg + stdout 统计表

using CairoMakie
using Dynamics
using Random
using Base64
using Printf
using Statistics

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

"""题注数字的出处：逐格周期分布（判据：末 2p 步以 p 为重复）、末 30 步密度、
整环首次全活与整环严格周期。与正文 §Wolfram 分类 的图注逐项对应。"""
function report_stats()
    init = random_row(N)
    println("初态活格数 = $(sum(init))/$(N)，p = 0.5，SEED = $(SEED)，T = $(T)")
    for (rule, cls) in zip(RULES, CLASS)
        M = ca_evolve(rule, copy(init), T)
        dens = [count(==(1), M[:, j]) / N for j in 1:T]
        cnt = Dict{Int, Int}()
        aper = 0
        for i in 1:N
            p = first_period(@view(M[i, :]))
            p === nothing ? (aper += 1) : (cnt[p] = get(cnt, p, 0) + 1)
        end
        @printf "规则 %3d（%s）：末 30 步密度 %.4f ± %.4f\n" rule cls mean(dens[(T - 29):T]) std(dens[(T - 29):T])
        @printf "    逐格周期分布 %s，未见周期 %d 格\n" sort(collect(cnt)) aper
        @printf "    首次整环全活 %s，整环严格周期(≤70) %s\n" something(findfirst(j -> all(M[:, j] .== 1), 1:T), "无") something(ring_period(M), "无")
    end
    # 规则 90：随机初态下的密度判据 + 第 11 章两条恒等式的逐点核验
    M90r = ca_evolve(90, copy(init), T)
    d90 = [count(==(1), M90r[:, j]) / N for j in 1:T]
    @printf "规则  90（III）：末 30 步密度 %.4f ± %.4f，整环严格周期(≤70) %s\n" mean(d90[(T - 29):T]) std(d90[(T - 29):T]) something(ring_period(M90r), "无")
    seed_one = let v = zeros(Int, N)
        v[(N + 1) ÷ 2] = 1
        v
    end
    M90 = ca_evolve(90, seed_one, 20)
    bad = 0
    for t in 0:19, d in -t:t
        (t + d) % 2 != 0 && continue
        val = M90[mod((N + 1) ÷ 2 - 1 + d, N) + 1, t + 1]
        val == mod(binomial(t, (t + d) ÷ 2), 2) || (bad += 1)
    end
    @printf "规则 90：x^t_{c+d} = C(t,(t+d)/2) mod 2 对 t ≤ 19 逐点核验，不符 %d 处\n" bad
    M90b = ca_evolve(90, random_row(N), 129)
    badm = 0
    for m in 0:7
        a = (1 << m)
        for i in 1:N
            lhs = M90b[i, a + 1]
            rhs = mod(M90b[mod(i - 1 - a, N) + 1, 1] + M90b[mod(i - 1 + a, N) + 1, 1], 2)
            lhs == rhs || (badm += 1)
        end
    end
    @printf "规则 90：x^{2^m} = 平移相加 对 m ≤ 7（N = %d）逐点核验，不符 %d 处\n" N badm
    # 规则 18 单粒：习题 9 的两条计数恒等式，以及 y_t = 2^{s_2(t-1)} 的失效时刻
    M18 = ca_seed(18, 129, 200)
    s2(m) = count(==(1), digits(m; base = 2))
    yt = [count(==(1), M18[:, t]) for t in 1:200]
    @printf "规则 18 单粒（环长 129）：y_t = 2^{s_2(t-1)} 首次失效于 t = %s\n" something(findfirst(t -> yt[t] != 2^s2(t - 1), 1:200), "200 步内无")
    cum = cumsum(yt)
    okk = all(cum[2^k] == 3^k for k in 1:6)
    @printf "    累计活格数 S(2^k) = 3^k 对 k ≤ 6 核验：%s（%s）\n" okk join([string(cum[2^k]) for k in 1:6], ", ")
    return nothing
end

# 逐格最小周期：末 2p 步内 s[j] == s[j+p] 全部成立，则判为该格已进入周期 p
function first_period(s::AbstractVector; maxp::Int = 60)
    t = length(s)
    for p in 1:min(maxp, t ÷ 2)
        all(s[j] == s[j + p] for j in (t - 2p + 1):(t - p)) && return p
    end
    return nothing
end

# 整环最小重复周期：最后 2p 步逐拍重现
function ring_period(M::AbstractMatrix; cap::Int = 70)
    n, t = size(M)
    for p in 1:min(cap, t ÷ 2)
        all(all(M[i, j] == M[i, j + p] for i in 1:n) for j in (t - 2p + 1):(t - p)) && return p
    end
    return nothing
end

main()
report_stats()
