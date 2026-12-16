### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 11
#> section = 1
#> order = 11
#> title = "第 11 章 复数型混沌"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ bf895dc4-a705-57b2-9512-b42c5fad0c3f
md"""
# 第 11 章 复数型混沌

对应 Typst 源文件：`11-复数型混沌.typ`。

代码来源：`julia/ch11/ch11_*.jl`（共 12 个脚本）。
"""

# ╔═╡ 08b6edba-90ad-52ca-8c38-675552cd4a0c
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ f079de27-6984-59fc-9874-fa0b324013c6
begin
    using CairoMakie
    using Dynamics
    using Printf
    using Random
    using LinearAlgebra
    using Base64
    using Statistics
    using Agents
    using CellularAutomata
    using DifferentialEquations
    const DE = DifferentialEquations
end

# ╔═╡ abeac012-6fbd-5c1b-af8c-b4be015ce9bf
begin
    # 课程脚本原本把图写到 images/；在 notebook 中改为临时目录，避免污染成书插图。
    const _FIGURE_TMP = mktempdir()
    function Dynamics.figure_path(name; fmt="png")
        return joinpath(_FIGURE_TMP, "$(name).$(fmt)")
    end
    _show_result(result) = result isa Tuple && !isempty(result) ? first(result) : result
    # 统一绘图主题（字体、网格、框线），后续所有图继承此设置。
    book_theme!()
    _FIGURE_TMP_READY = true
end

# ╔═╡ 410f5605-463d-52b9-9f8e-1bf7d9446575
md"""
### `ch11_cantor_koch.jl`
"""

# ╔═╡ 4b7452bd-4a48-5ed2-95b8-4a328049d879
let
    _FIGURE_TMP_READY
    # 第 11 章「分形与维数」配图：康托尔集的构造、Koch 曲线、Koch 岛与框格计数。
    # 重点是最后一格——用可闭合多边形的 shoelace 公式实测 Koch 岛的面积与周长，
    # 验证"周长趋于无穷而面积趋于 2"这对反直觉的闭式结果（正文给出推导）；
    # 再用框格计数在有限阶 Koch 曲线上证维数，并显示它在小尺度上如何崩溃。
    # 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch11/ch11_cantor_koch.jl
    # 输出：images/fractal-cantor-koch.png


    NAME = "fractal-cantor-koch"
    FIGSIZE = (700, 600)
    DEPTH = 6                  # Koch 曲线的构造阶数（最小段长 3 的 -6 次方）

    "Koch 生成元：一段换四段，凸起为 60° 折角（等边三角形的两边）"
    function koch!(seg::Vector{Point2d}, depth::Int, s::Real)
        c, sn = cos(π / 3), sin(π / 3)
        rot(v) = Point2d(c * v[1] - s * sn * v[2], s * sn * v[1] + c * v[2])
        for _ in 1:depth
            out = Point2d[seg[1]]
            for i in firstindex(seg):(lastindex(seg)-1)
                a, b = seg[i], seg[i+1]
                v = (b - a) / 3
                append!(out, [a + v, a + v + rot(v), a + v + v, b])
            end
            seg = out
        end
        return seg
    end

    "Minkowski 生成元：一段换五段，凸起为正方形（每段仍取原段的 1/3）"
    function mink!(seg::Vector{Point2d}, depth::Int, s::Real)
        for _ in 1:depth
            out = Point2d[seg[1]]
            for i in firstindex(seg):(lastindex(seg)-1)
                a, b = seg[i], seg[i+1]
                v = (b - a) / 3
                n = Point2d(s * (-v[2]), s * v[1])
                append!(out, [a + v, a + v + n, a + v + v + n, a + v + v, b])
            end
            seg = out
        end
        return seg
    end

    "折线长度（欧氏逐段求和）"
    polylength(seg) = sum(norm(seg[i+1] - seg[i]) for i in firstindex(seg):(lastindex(seg)-1))

    "简单多边形面积：shoelace 公式，取绝对值"
    function polyarea(poly)
        a = 0.0
        for i in firstindex(poly):(lastindex(poly)-1)
            j = i + 1
            a += poly[i][1] * poly[j][2] - poly[j][1] * poly[i][2]
        end
        return abs(a) / 2
    end

    "康托尔集第 k 阶的剩余区间"
    function cantor(k::Int)
        iv = [(0.0, 1.0)]
        for _ in 1:k
            nv = Tuple{Float64,Float64}[]
            for (a, b) in iv
                t = (b - a) / 3
                push!(nv, (a, a + t), (b - t, b))
            end
            iv = nv
        end
        return iv
    end

    "对折线做框格计数：沿曲线按不超过格子 1/3 的步长采样，统计被击中的格子数"
    function boxcount(seg::Vector{Point2d}, n::Integer)
        hit = falses(n, n)
        for i in firstindex(seg):(lastindex(seg)-1)
            a, b = seg[i], seg[i+1]
            len = norm(b - a)
            m = max(2, ceil(Int, len * 3n))
            for t in range(0.0, 1.0; length=m)
                p = a .+ t .* (b .- a)
                u = min(n, max(1, floor(Int, p[1] * n) + 1))
                v = min(n, max(1, floor(Int, p[2] * n) + 1))
                hit[u, v] = true
            end
        end
        return count(hit)
    end

    "双对数最小二乘拟合：返回 (斜率, 截距, 皮尔逊 r)"
    function loglogfit(xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real})
        u = -log.(Float64.(xs))         # ln(1/l)
        v = log.(Float64.(ys))          # ln N
        n = length(u)
        mu = sum(u) / n
        mv = sum(v) / n
        suu = sum(x -> (x - mu)^2, u)
        svv = sum(y -> (y - mv)^2, v)
        suv = sum((x - mu) * (y - mv) for (x, y) in zip(u, v))
        slope = suv / suu
        r = suv / sqrt(suu * svv)
        return slope, mv - slope * mu, r
    end

    function main()
        book_theme!()
        println("── 康托尔集：每步去掉中间三分之一 ──")
        for k in 0:4
            iv = cantor(k)
            measure = sum(x[2] - x[1] for x in iv)
            println("  第 $k 步：区间 $(2^k) 个，总长度 $(round(measure; digits=5))（闭式 (2/3)^$k = $(round((2 / 3)^k; digits=5))），维数 D = ln 2 / ln 3 = 0.6309")
        end
        println("  4/7 的三进制为循环 0.120102…，含数字 1，故 4/7 不属于康托尔集")
        println("── Koch 曲线（生成元 4 段，比例 1/3）──")
        curve = koch!(Point2d[(0.0, 0.0), (1.0, 0.0)], DEPTH, +1)
        @printf "  第 %d 阶：段数 %d，每段长 3^-6 = %.5f，实测长度 %.5f（闭式 (4/3)^6 = %.5f）\n" DEPTH length(curve)-1 3.0^-DEPTH polylength(curve) (4 / 3)^DEPTH
        @printf "  相似维数 D = ln 4 / ln 3 = %.4f\n" log(4) / log(3)

        println("── Koch 岛（正方形每边换成 5 段凸出，面积→2 而周长→∞）──")
        sq = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]
        for k in 0:5
            poly = Point2d[(a, b) for (a, b) in sq]
            poly = mink!(poly, k, -1)
            A, P = polyarea(poly), polylength(poly)
            Aexact = 1 + (4 / 5) * sum((5 / 9)^i for i in 1:k; init=0.0)
            @printf "  第 %d 阶：面积实测 %.5f（闭式 %.5f），周长实测 %.4f（闭式 4·(5/3)^%d = %.4f）\n" k A Aexact P k 4 * (5 / 3)^k
        end
        @printf "  面积上限闭式 1 + 4/9 + 5/9 = %.4f，相似维数 D = ln 5 / ln 3 = %.4f\n" 2.0 log(5) / log(3)

        println("── 框格计数（有限阶 Koch 曲线，第 $(DEPTH) 阶）──")
        ns = [12, 15, 18, 24, 38, 44, 72, 108]
        ls = Float64[]
        Ns = Int[]
        for n in ns
            push!(ls, 1 / n)
            push!(Ns, boxcount(curve, n))
            @printf "  l = 1/%3d → N(l) = %5d\n" n Ns[end]
        end
        slope, inter, r = loglogfit(ls, Ns)
        @printf "  全部点拟合：斜率 %.4f，截距 %.4f，r = %.4f\n" slope inter r
        sub = findall(n -> n <= 44, ns)
        s2, i2, r2 = loglogfit(ls[sub], Float64.(Ns[sub]))
        @printf "  仅取 l>=1/44（复现笔记量程）：斜率 %.4f，r = %.4f\n" s2 r2
        s3, i3, r3 = loglogfit(ls[5:end], Float64.(Ns[5:end]))
        @printf "  仅取最细四档：斜率 %.4f，r = %.4f（有限阶使小尺度端偏离）\n" s3 r3
        println("  最小段长 3^-6 = $(round(3.0^-DEPTH; digits=5))，格子数接近该尺度时计数退化为 1，方法崩溃")

        fig = Figure(size=FIGSIZE)
        ax1 = Axis(fig[1, 1]; title=L"\mathrm{Cantor},\ k = 4", ylabel="stage",
            xlabel=L"x", xticks=0:0.25:1)
        ylims!(ax1, -0.7, 4.7)
        for k in 0:4
            for (a, b) in cantor(k)
                lines!(ax1, [a, b], fill(Float64(k), 2); linewidth=4.5)
            end
        end
        ax2 = Axis(fig[1, 2]; title=L"\mathrm{Koch\ curve},\ k = 6",
            xlabel=L"x", ylabel=L"y")
        lines!(ax2, Point2d.(getindex.(curve, 1), getindex.(curve, 2)); linewidth=0.9)
        xlims!(ax2, -0.02, 1.02)
        ylims!(ax2, -0.1, 0.42)
        ax3 = Axis(fig[2, 1]; title=L"\mathrm{Koch\ island},\ k = 4",
            xlabel=L"x", ylabel=L"y")
        poly = mink!(Point2d[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)], 4, -1)
        lines!(ax3, poly; linewidth=0.9)
        xlims!(ax3, -0.3, 1.3)
        ylims!(ax3, -0.3, 1.3)
        ax4 = Axis(fig[2, 2]; title="box counting", xlabel=L"\ln(1/\ell)", ylabel=L"\ln N(\ell)")
        scatter!(ax4, -log.(ls), log.(Float64.(Ns)); markersize=7, color=:black)
        xx = LinRange(minimum(-log.(ls)), maximum(-log.(ls)), 20)
        lines!(ax4, xx, inter .+ slope .* xx; linewidth=1.3)
        lines!(ax4, xx, i2 .+ s2 .* xx; linewidth=1.0, linestyle=:dash)
        ref = log(4) / log(3)
        lines!(ax4, xx, (i2 + 0.45) .+ ref .* xx; linewidth=1.0, linestyle=:dot)
        text!(ax4, 2.62, 6.05; text="all fit   $(round(slope; digits=3))", fontsize=9)
        text!(ax4, 2.62, 5.65; text="coarse    $(round(s2; digits=3))", fontsize=9)
        text!(ax4, 2.62, 5.25; text="exact     $(round(ref; digits=3))", fontsize=9)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        return nothing
    end

    _show_result(main())
end

# ╔═╡ da062c5f-37bd-5b60-b8fa-51badf5b605c
md"""
### `ch11_chaos_game.jl`
"""

# ╔═╡ c5d59c7d-01fb-54d7-b013-55a68bbbced9
let
    _FIGURE_TMP_READY
    # 第 11 章「分形与维数」配图：迭代函数系统（IFS）与混沌游戏。
    # 三张吸引子加一张维数实测：等比 1/2 的三角形 IFS 给出谢尔宾斯基筛（D = ln 3 / ln 2）；
    # Barnsley 蕨用四条仿射映射的概率版混沌游戏生成，系数是经典取值，靠出图本身验证；
    # 第三张是"开集条件失效"的反例——同样的三个不动点但压缩比改成 2/3，
    # 三张副本彼此重叠，吸引子被填满成整个三角形（实测 D → 2），
    # 而相似维公式 3·(2/3)^D = 1 却给出 D = 2.709 > 2，从而说明该公式必须有无重叠前提。
    # 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch11/ch11_chaos_game.jl
    # 输出：images/fractal-chaos-game.png


    NAME = "fractal-chaos-game"
    FIGSIZE = (720, 620)
    NPART = 200_000              # 混沌游戏迭代次数（前 20 次丢弃以消除初值影响）
    NGRID = 512                  # 画点云用的栅格分辨率
    RNG = MersenneTwister(20261212)

    # 三角形三个顶点
    VTX = [(0.0, 0.0), (1.0, 0.0), (0.5, sqrt(3) / 2)]

    "Barnsley 蕨的四条仿射映射：(a,b,c,d,e,f) 表示 x' = a x + b y + e, y' = c x + d y + f"
    FERN = [
        (0.00, 0.00, 0.00, 0.16, 0.00, 0.00, 0.01),
        (0.85, 0.04, -0.04, 0.85, 0.00, 1.60, 0.85),
        (0.20, -0.26, 0.23, 0.22, 0.00, 1.60, 0.07),
        (-0.15, 0.28, 0.26, 0.24, 0.00, 0.44, 0.07),
    ]

    "等比 r、绕各定点缩放的 IFS：S_i(p) = r·p + (1-r)·v_i"
    function ifs_triangle(r::Real, n::Int)
        xs = Vector{Float64}(undef, n)
        ys = Vector{Float64}(undef, n)
        p = (0.3, 0.4)
        k = 1.0 - r
        for i in eachindex(xs, ys)
            v = VTX[rand(RNG, 1:3)]
            p = (r * p[1] + k * v[1], r * p[2] + k * v[2])   # k = 1 - r
            xs[i], ys[i] = p
        end
        return xs, ys
    end

    "概率版混沌游戏生成 Barnsley 蕨"
    function fern(n::Int)
        xs = Vector{Float64}(undef, n)
        ys = Vector{Float64}(undef, n)
        x, y = 0.0, 0.0
        cum = cumsum([m[7] for m in FERN])
        for i in eachindex(xs, ys)
            u = rand(RNG)
            j = searchsortedfirst(cum, u)
            a, b, c, d, e, f = FERN[j][1:6]
            x, y = a * x + b * y + e, c * x + d * y + f
            xs[i], ys[i] = x, y
        end
        return xs, ys
    end

    "把点云落进 NGRID×NGRID 计数矩阵（按给定窗口）"
    function grid(xs, ys, xlo, xhi, ylo, yhi, n=NGRID)
        M = zeros(Int, n, n)
        for i in eachindex(xs)
            xlo <= xs[i] <= xhi || continue
            ylo <= ys[i] <= yhi || continue
            gx = 1 + min(n, Int(floor((xs[i] - xlo) / (xhi - xlo) * n)) + 1 - 1)
            gy = 1 + min(n, Int(floor((ys[i] - ylo) / (yhi - ylo) * n)) + 1 - 1)
            M[gx, gy] += 1
        end
        return M
    end

    "点云框格计数：在 n×n 栅格里数被点命中的格子数"
    function boxcount_points(xs, ys, xlo, xhi, ylo, yhi, n::Int)
        hit = falses(n, n)
        sx = n / (xhi - xlo)
        sy = n / (yhi - ylo)
        for i in eachindex(xs)
            xlo <= xs[i] <= xhi || continue
            ylo <= ys[i] <= yhi || continue
            gx = min(n, Int(floor((xs[i] - xlo) * sx)) + 1)
            gy = min(n, Int(floor((ys[i] - ylo) * sy)) + 1)
            hit[gx, gy] = true
        end
        return count(hit)
    end

    function loglogfit(xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real})
        u = log.(Float64.(xs))
        v = log.(Float64.(ys))
        n = length(u)
        mu, mv = sum(u) / n, sum(v) / n
        suu = sum(x -> (x - mu)^2, u)
        svv = sum(y -> (y - mv)^2, v)
        suv = sum((x - mu) * (y - mv) for (x, y) in zip(u, v))
        return suv / suu, mv - suv / suu * mu, suv / sqrt(suu * svv)
    end

    # 用密度反色画点云：命中越多越黑，空格子留白
    function cloud!(ax, M)
        occ = 1.0 .- log1p.(Float64.(M)) ./ log1p(float(maximum(M)))
        image!(ax, occ'; colormap=:grays)
        hidedecorations!(ax)
        hidespines!(ax)
    end

    "栅格中中心落在三角形内的格子数，用于衡量重叠 IFS 是否已被填满"
    function cells_inside(n::Int, xlo, xhi, ylo, yhi)
        (x1, y1), (x2, y2), (x3, y3) = VTX
        den = (y2 - y3) * (x1 - x2) + (x3 - x2) * (y1 - y2)
        cnt = 0
        for i in 1:n, j in 1:n
            px = xlo + (i - 0.5) / n * (xhi - xlo)
            py = ylo + (j - 0.5) / n * (yhi - ylo)
            s1 = ((y2 - y3) * (px - x2) + (x3 - x2) * (py - y2)) / den
            s2 = ((y3 - y1) * (px - x1) + (x1 - x3) * (py - y1)) / den
            0 <= s1 <= 1 && 0 <= s2 <= 1 && s1 + s2 <= 1 && (cnt += 1)
        end
        return cnt
    end

    function main()
        book_theme!()

        sierp = ifs_triangle(0.5, NPART)
        brk = ifs_triangle(2 / 3, NPART)
        fernp = fern(NPART)

        ns = [4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128]

        println("── 谢尔宾斯基筛（IFS 三映射，压缩比 1/2，理论 D = ln 3 / ln 2 = 1.5850）──")
        Ns1 = [boxcount_points(sierp[1], sierp[2], -0.02, 1.02, -0.02, 0.90, n) for n in ns]
        for (n, N) in zip(ns, Ns1)
            @printf "  格数 n = %4d → 命中格 %7d\n" n N
        end
        s1, _, r1 = loglogfit(ns[3:end], Ns1[3:end])
        @printf "  实测斜率（n≥8）= %.4f，r = %.4f\n" s1 r1

        println("── 开集条件失效（同三映射但压缩比 2/3，相似维公式给 2.709，实际不可能超过 2）──")
        Ns2 = [boxcount_points(brk[1], brk[2], -0.02, 1.02, -0.02, 0.90, n) for n in ns]
        for (n, N) in zip(ns, Ns2)
            @printf "  格数 n = %4d → 命中格 %7d\n" n N
        end
        s2, _, r2 = loglogfit(ns[4:end], Ns2[4:end])
        @printf "  实测斜率（n≥12）= %.4f，r = %.4f；公式值 ln 3 / ln(3/2) = %.4f\n" s2 r2 log(3) / log(1.5)
        for n in [32, 64, 128]
            hit = boxcount_points(brk[1], brk[2], -0.02, 1.02, -0.02, 0.90, n)
            full = cells_inside(n, -0.02, 1.02, -0.02, 0.90)
            @printf "  n = %3d：命中 %d 格，N/n² = %.4f；若真被填满应为 %.4f（中心判据略低估，边界格计入使实测偏大）\n" n hit hit / n^2 full / n^2
        end

        println("── Barnsley 蕨（四映射，概率 0.01 / 0.85 / 0.07 / 0.07）──")
        fx, fy = fernp
        xlo, xhi = minimum(fx) - 0.05, maximum(fx) + 0.05
        ylo, yhi = minimum(fy) - 0.05, maximum(fy) + 0.05
        @printf "  点云范围：x ∈ [%.3f, %.3f]，y ∈ [%.3f, %.3f]\n" xlo xhi ylo yhi
        Ns3 = [boxcount_points(fx, fy, xlo, xhi, ylo, yhi, n) for n in ns]
        for (n, N) in zip(ns, Ns3)
            @printf "  格数 n = %4d → 命中格 %7d\n" n N
        end
        s3, _, r3 = loglogfit(ns[3:end], Ns3[3:end])
        @printf "  实测斜率（n≥8）= %.4f，r = %.4f（蕨的吸引子接近填满平面区域，D 接近 2）\n" s3 r3

        fig = Figure(size=FIGSIZE)
        for (idx, (ttl, pts, xw, yw, asp)) in enumerate([
            (L"\mathrm{Sierpinski},\ r = 1/2", sierp, (-0.02, 1.02), (-0.02, 0.90), 1.15),
            (L"\mathrm{Barnsley\ fern}", (fx, fy), (xlo, xhi), (ylo, yhi), 0.50),
            (L"\mathrm{overlapping},\ r = 2/3", brk, (-0.02, 1.02), (-0.02, 0.90), 1.15),
        ])
            r, c = idx <= 2 ? (1, idx) : (2, 1)
            ax = Axis(fig[r, c]; title=ttl, aspect=asp, xlabel=L"x", ylabel=L"y")
            cloud!(ax, grid(pts[1], pts[2], xw[1], xw[2], yw[1], yw[2]))
        end
        ax4 = Axis(fig[2, 2]; title="box counting", xlabel=L"\ln n", ylabel=L"\ln N(n)",
            limits=((1.2, 5.4), nothing))
        series = [("sierpinski", ns, Ns1, :crimson),
            ("fern", ns, Ns3, :navy),
            ("r = 2/3 fill", ns, Ns2, :darkgreen)]
        for (lbl, xs, ys, col) in series
            slope_i, _, _ = loglogfit(xs[3:end], ys[3:end])
            scatterlines!(ax4, log.(Float64.(xs)), log.(Float64.(ys)); markersize=5, color=col,
                label="$lbl  $(round(slope_i; digits=3))")
        end
        axislegend(ax4; position=:ct, labelsize=9, patchsize=(26, 9), margin=(6, 6, 6, 6))

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        return nothing
    end

    _show_result(main())
end

# ╔═╡ d6ac8338-a701-557e-b138-7adcf1cfa5ad
md"""
### `ch11_fern_ifs.jl`
"""

# ╔═╡ acdd4a61-f367-592e-8666-b70d06c678da
let
    _FIGURE_TMP_READY
    # 第 11 章「迭代函数系统」配图：Barnsley 蕨的概率版 IFS。
    # 忠实复刻 book-probability/python/fractals.py 的 fractals/fern：四条仿射映射按
    # 0.85 / 0.07 / 0.07 / 0.01 抽取，5 万点，绿色散点，figsize 6×9。
    # 运行（仓库根目录）：julia --project julia/ch11/ch11_fern_ifs.jl
    # 输出：images/fern-ifs.png


    NAME = "fern-ifs"

    function main()
        book_theme!()
        xs, ys = barnsley_fern(50_000; seed=1)

        fig = Figure(size=(600, 900))
        ax = Axis(fig[1, 1]; title="Barnsley Fern")
        scatter!(ax, xs, ys; markersize=0.2, color=:green)
        hidedecorations!(ax)
        hidespines!(ax)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        return nothing
    end

    _show_result(main())
end

# ╔═╡ e2eeb5c1-64ef-5101-a7aa-6fae38b23903
md"""
### `ch11_general_dim.jl`
"""

# ╔═╡ ad6aa98c-56d5-526a-aa79-3c62abaab8d8
let
    _FIGURE_TMP_READY
    # 第 11 章「多重分形」配图：二项测度的 τ(q)、D_q 与 f(α) 三条曲线。
    # 忠实复刻 book-probability/python/fractals.py 的 fractals/general_dim：
    # p1=1/9、p2=8/9、k=500、q∈[-20,20]、τ 取 1000 点、D_q 两段各 100 点。
    #
    # 符号约定警告：本脚本沿用原书的 τ 取正号、以 3 为底对数；本书第 11 章正文用
    # τ 取负号、以 2 为底（τ(0) = −D_0 = −1），两套数值不可直接比较。正文的多重
    # 分形三谱以 ch11_multifractal.jl 与书中数值表为准，本图仅作另一套约定的独立
    # 实现对照。
    #
    # 运行（仓库根目录）：julia --project julia/ch11/ch11_general_dim.jl
    # 输出：images/general-dim.png


    NAME = "general-dim"

    function main()
        book_theme!()
        c = general_dim_curves(; p1=1 / 9, p2=8 / 9, k=500,
            x_min=-20.0, x_max=20.0, tau_num=1000, dq_num=100)

        fig = Figure(size=(620, 720))
        ax1 = Axis(fig[1, 1]; xlabel=L"q", ylabel=L"τ(q)")
        lines!(ax1, c.xq, c.tau)
        ax2 = Axis(fig[2, 1]; xlabel="q", ylabel=L"D_q")
        lines!(ax2, c.x1, c.dq1)
        lines!(ax2, c.x2, c.dq2)
        ax3 = Axis(fig[3, 1]; xlabel=L"α", ylabel=L"f(α)")
        lines!(ax3, c.xa, c.f)

        @printf "τ(−20)=%.4f τ(20)=%.4f；D_q(−20)=%.4f D_q(20)=%.4f\n" c.tau[1] c.tau[end] c.dq1[1] c.dq2[end]
        @printf "f(α) 峰高=%.4f，α 跨度=[%.4f, %.4f]\n" maximum(c.f) minimum(c.xa) maximum(c.xa)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        return nothing
    end

    _show_result(main())
end

# ╔═╡ df45f48c-2109-5666-8288-daa62343ccd1
md"""
### `ch11_koch_curve.jl`
"""

# ╔═╡ e395641f-73f5-509f-945e-f950319e3667
let
    _FIGURE_TMP_READY
    # 第 11 章「分形曲线」配图：三阶 Koch 曲线。
    # 忠实复刻 book-probability/python/fractals.py 的 fractals/koch_curve：
    # 海龟命令 0°/60°/−120°/60°，size=600、n=3、起点 (−300,−50)，蓝色实线。
    # 运行（仓库根目录）：julia --project julia/ch11/ch11_koch_curve.jl
    # 输出：images/koch-curve.png


    NAME = "koch-curve"

    function main()
        book_theme!()
        pts = turtle_walk(koch_cmds(600.0, 3), (-300.0, -50.0))

        fig = Figure(size=(800, 400))
        ax = Axis(fig[1, 1]; xlabel="x", ylabel="y", title="Koch Curve")
        lines!(ax, first.(pts), last.(pts); color=:blue, linewidth=2.0)
        ax.aspect = DataAspect()
        hidedecorations!(ax)
        hidespines!(ax)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        return nothing
    end

    _show_result(main())
end

# ╔═╡ 39edea98-1f0b-5af4-bde6-f01311601853
md"""
### `ch11_koch_flake.jl`
"""

# ╔═╡ 9155cc72-8db5-53f0-b503-dab3422ea3cc
let
    _FIGURE_TMP_READY
    # 第 11 章「分形曲线」配图：三阶 Koch 雪花。
    # 忠实复刻 book-probability/python/fractals.py 的 fractals/koch_flake：
    # 三条 Koch 边首尾相接，size=400、n=3、起点 (−200,100)，蓝色实线。
    # 运行（仓库根目录）：julia --project julia/ch11/ch11_koch_flake.jl
    # 输出：images/koch-flake.png


    NAME = "koch-flake"

    function main()
        book_theme!()
        pts = turtle_walk(snowflake_cmds(400.0, 3), (-200.0, 100.0))

        fig = Figure(size=(600, 600))
        ax = Axis(fig[1, 1]; title="Koch Snowflake")
        lines!(ax, first.(pts), last.(pts); color=:blue, linewidth=2.0)
        ax.aspect = DataAspect()
        hidedecorations!(ax)
        hidespines!(ax)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        return nothing
    end

    _show_result(main())
end

# ╔═╡ e584eb55-43c8-5b3c-a37d-73ceadb49243
md"""
### `ch11_mandelbrot_boundary.jl`
"""

# ╔═╡ 65e04fb8-a729-5895-8d49-78f07ff3048a
let
    _FIGURE_TMP_READY
    # Mandelbrot 集边界结构示意图（对照原图 images/mandelbrot-boundary.png 复现）
    # 解析线稿：主心形（周期 1  bulb，c(θ) = e^{iθ}/2 − e^{2iθ}/4）+ 周期 2 圆盘
    # |c+1| = 1/4 + Re/Im 参考线；两叶在 c = −0.75 外切（正文 L215 的推导对象）。
    # 运行（仓库根目录）：julia --project julia/ch11/ch11_mandelbrot_boundary.jl
    # 输出：images/mandelbrot-boundary.png


    function main()
        book_theme!()

        fig = Figure(size=(625, 500))
        ax = Axis(fig[1, 1];
            limits=(-1.42, 0.42, -0.78, 0.78), aspect=DataAspect(),
            xlabel="Re z", ylabel="Im z",
            xticks=-1.25:0.25:0.25, yticks=-0.6:0.2:0.6,
            xticklabelsize=19, yticklabelsize=19,
            xlabelsize=22, ylabelsize=22,
            xticksize=9, yticksize=9,
            xtickalign=-1, ytickalign=-1,
            spinewidth=1.6,
            xgridvisible=false, ygridvisible=false)

        # 主心形（周期 1 分量）
        θ = range(0, 2π; length=800)
        cx = @. 0.5cos(θ) - 0.25cos(2θ)
        cy = @. 0.5sin(θ) - 0.25sin(2θ)
        lines!(ax, cx, cy; color=:black, linewidth=2.3)

        # 周期 2 圆盘 |c + 1| = 1/4
        lines!(ax, -1.0 .+ 0.25cos.(θ), 0.25sin.(θ); color=:black, linewidth=2.3)

        # 参考线（横贯视图）
        lines!(ax, [-1.42, 0.42], [0.0, 0.0]; color=:black, linewidth=1.4)
        lines!(ax, [0.0, 0.0], [-0.78, 0.78]; color=:black, linewidth=1.4)

        # 标注（原图字号大，两行居中于圆盘、单行居中于心形右半）
        text!(ax, Point2f(-1.0, 0.0); text="Period\ntwo", fontsize=25,
            align=(:center, :center))
        text!(ax, Point2f(-0.18, 0.0); text="Period one", fontsize=25,
            align=(:center, :center))

        return fig, Dynamics.save(fig, "mandelbrot-boundary")
    end

    _show_result(main())
end

# ╔═╡ 8c1a6842-fdb1-5998-8327-976534e6b834
md"""
### `ch11_multifractal.jl`
"""

# ╔═╡ a8a11a9f-f2d8-51a7-a804-c7fef39458e4
let
    _FIGURE_TMP_READY
    # 第 11 章「分形与维数」配图：二项测度（binomial measure）的多重分形谱，全流程实测。
    # 在 [0,1] 上做逐次二分：每次把左半份走权重 p1、右半份走权重 p2，第 k 层共 2^k 个格子，
    # 格子里的测度只依赖于"向左走了几步"，故 μ = p1^m p2^(k-m)。
    # 配分函数 Z_q(l) = Σ μ_i^q = (p1^q + p2^q)^k 有闭合形式，于是
    #   τ(q) = ln Z_q / ln l = −log2(p1^q + p2^q)          （与层数 k 无关）
    #   D_q  = τ(q)/(q−1)，  D_1 = −Σ p_i log2 p_i（q=1 取极限）
    #   α(q) = dτ/dq，       f(α) = q α − τ(q)             （Legendre 变换）
    # 脚本同时用真实测度向量做数值计算，并与解析值逐点比对，打印最大偏差。
    # 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch11/ch11_multifractal.jl
    # 输出：images/fractal-multifractal.png


    NAME = "fractal-multifractal"
    FIGSIZE = (700, 600)
    P1 = 1 / 9                   # 左分支权重
    P2 = 8 / 9                   # 右分支权重（P1 + P2 = 1）
    KLEVEL = 9                   # 画测度剖面用的层数（2^9 = 512 格）
    KTAU = 12                    # 算 τ(q) 用的层数（2^12 = 4096 格）
    QL = range(-4, 4; length=33) # 阶数 q 的取样

    "第 k 层的全部测度值（长度 2^k）：直接由比特串构造，不用随机数"
    function binomial_measure(k::Int)
        n = 2^k
        μ = Vector{Float64}(undef, n)
        for i in 0:(n-1)
            m = count_ones(i)                 # 向左的步数
            μ[i+1] = P1^m * P2^(k - m)
        end
        return μ
    end

    function count_ones(x::Int)
        c = 0
        while x > 0
            c += x & 1
            x >>= 1
        end
        return c
    end

    # ---------- 解析值 ----------
    tau_exact(q) = -log2(P1^q + P2^q)
    alpha_exact(q) = begin
        s = P1^q + P2^q
        -(P1^q * log2(P1) + P2^q * log2(P2)) / s
    end
    d_exact(q) = abs(q - 1) < 1e-12 ? alpha_exact(1.0) : tau_exact(q) / (q - 1)
    d1_entropy = -(P1 * log2(P1) + P2 * log2(P2))
    f_exact(q) = q * alpha_exact(q) - tau_exact(q)

    # ---------- 数值值（只用测度向量，不看解析式）----------
    function tau_numeric(k::Int, q::Float64)
        μ = binomial_measure(k)
        l = 2.0^-k
        Z = sum(μ_i^q for μ_i in μ)
        return log(Z) / log(l)
    end

    function alpha_numeric(ks::Int, q::Float64)
        h = 1e-3
        return (tau_numeric(ks, q + h) - tau_numeric(ks, q - h)) / (2h)
    end

    function main()
        book_theme!()

        μ = binomial_measure(KLEVEL)
        println("── 二项测度（p1 = 1/9，p2 = 8/9）第 $(KLEVEL) 层 ──")
        println("  格子数 2^$(KLEVEL) = $(length(μ))；测度总和 = $(round(sum(μ); digits=12))（应为 1）")
        println("  最大 μ = $(round(maximum(μ); digits=9))（全右，$(KLEVEL) 步），最小 μ = $(round(minimum(μ); digits=12))（全左）")
        @printf "  最厚/最薄之比 = %.3e，即 α 跨度 log2(9) = %.4f 到 log2(9/8) = %.4f\n" maximum(μ) / minimum(μ) log2(9.0) log2(9 / 8)

        ks = KTAU
        println("── τ(q) 的层数无关性（同一 q 换层重算）──")
        for q in [-3.0, -1.0, 0.0, 1.0, 2.0, 4.0]
            t9 = tau_numeric(9, q)
            t12 = tau_numeric(12, q)
            @printf "  q = %+4.1f：k=9 得 τ = %+.6f，k=12 得 τ = %+.6f，解析 %+.6f\n" q t9 t12 tau_exact(q)
        end

        qs = Float64.(collect(QL))
        tau_n = [tau_numeric(ks, q) for q in qs]
        tau_a = [tau_exact(q) for q in qs]
        println("  τ 数值 vs 解析：最大偏差 = $(round(maximum(abs.(tau_n .- tau_a)); digits=12))")

        alpha_n = [alpha_numeric(ks, q) for q in qs]
        alpha_a = [alpha_exact(q) for q in qs]
        println("  α 数值 vs 解析：最大偏差 = $(round(maximum(abs.(alpha_n .- alpha_a)); digits=8))")

        dq = [d_exact(q) for q in qs]
        println("── 广义维数谱（整数阶全表）──")
        println("      q         tau(q)         D_q           alpha         f(alpha)")
        for q in -4.0:1.0:4.0
            i = searchsortedfirst(qs, q)
            @printf "  %+4.1f   %+10.6f   %10.6f   %10.6f   %10.6f\n" q tau_exact(q) dq[i] alpha_exact(q) f_exact(q)
        end
        @printf "  校验：Z_q 直接对第 12 层真实测度求和，q = -4 时 tau = %.6f（解析 %.6f）\n" tau_numeric(12, -4.0) tau_exact(-4.0)
        @printf "  D_0 = %.4f（支撑是整个区间，应等于 1）\n" d_exact(0.0)
        @printf "  D_1 = %.4f（信息维 = 测度的熵 −Σ p log2 p = %.4f）\n" alpha_exact(1.0) d1_entropy
        @printf "  D_2 = %.4f（关联维，对最稀有事件敏感）\n" tau_exact(2.0)
        println("  单调性检查：D_q 随 q 增大而减小 —— ", all(diff(dq) .< 0) ? "满足" : "违反")
        println("  谱的凹凸：f(α) 对 α 是凹函数（Legendre 变换的必然结果）")

        # 逐层重算 D_2：二项测度是自相似的，Z_q 每层恰好乘一个常数因子，
        # 所以 τ(q) 与层数无关（下表的偏差全是浮点舍入），这与普通有限阶分形不同。
        println("── 层数无关性（二项测度每层严格自相似，故 τ(q) 不随 k 漂移，偏差均为舍入噪声）──")
        for k in 4:2:12
            t2 = tau_numeric(k, 2.0)
            @printf "  k = %2d（2^%2d 格）：D_2 = %.6f，相对解析值偏差 %.2e\n" k k t2 abs(t2 - tau_exact(2.0))
        end

        fig = Figure(size=FIGSIZE)
        ax1 = Axis(fig[1, 1]; title=L"\mathrm{binomial\ measure},\ k = 9",
            xlabel=L"\mathrm{cell\ index}", ylabel=L"\log_2 \mu_i")
        lines!(ax1, eachindex(μ), log2.(μ); linewidth=0.8)
        ax2 = Axis(fig[1, 2]; title=L"\tau(q)", xlabel=L"q", ylabel=L"\tau")
        lines!(ax2, qs, tau_a; linewidth=1.4)
        scatter!(ax2, qs[1:4:end], tau_n[1:4:end]; markersize=7, marker=:circle,
            strokecolor=:black, strokewidth=1.0, color=:white)
        ax3 = Axis(fig[2, 1]; title=L"D_q", xlabel=L"q", ylabel=L"D_q")
        lines!(ax3, qs, dq; linewidth=1.4)
        lines!(ax3, [minimum(qs), maximum(qs)], [1.0, 1.0]; linestyle=:dot, linewidth=0.8, color=:black)
        text!(ax3, -3.6, 1.10; text="D_0 = 1", fontsize=9)
        ax4 = Axis(fig[2, 2]; title=L"f(\alpha)", xlabel=L"\alpha", ylabel=L"f")
        lines!(ax4, alpha_a, [f_exact(q) for q in qs]; linewidth=1.6)
        a1 = alpha_exact(1.0)
        lines!(ax4, [a1, a1], [0.0, 0.55]; linestyle=:dot, linewidth=0.8, color=:black)
        text!(ax4, 0.30, 0.10; text="alpha(q=1) = D_1 = $(round(d1_entropy; digits=3))", fontsize=9)
        text!(ax4, 2.25, 0.95; text="f_max = D_0 = 1", fontsize=9)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        return nothing
    end

    _show_result(main())
end

# ╔═╡ 9abe276e-1d8c-5e66-b003-d97cf1d22148
md"""
### `ch11_set_julia.jl`
"""

# ╔═╡ b7b56b4a-6017-54eb-ac84-50eb4ce07c8d
let
    _FIGURE_TMP_READY
    # Julia 集：z → z² + (0.9+0.5i) 的逃逸时间图
    # 运行（仓库根目录）：julia --project julia/ch11/ch11_set_julia.jl
    # 输出：images/julia-set.png


    function main()
        book_theme!()
        julia = julia_set(complex(0.9, 0.5))
        fig = Figure(size=(560, 520))
        ax = Axis(fig[1, 1]; aspect=1)
        image!(ax, (-1.5, 1.5), (-1.5, 1.5), julia'; colormap=:gnuplot2)
        hidedecorations!(ax)
        hidespines!(ax)
        return fig, Dynamics.save(fig, "julia-set")
    end

    _show_result(main())
end

# ╔═╡ baf80897-3136-5eda-b4c4-9bceac75b202
md"""
### `ch11_set_mandelbrot.jl`
"""

# ╔═╡ 4c5300be-0ed9-5fc8-a698-a7241cebf640
let
    _FIGURE_TMP_READY
    # Mandelbrot 集：生成书稿引用的 images/mandelbrot-set.png
    # 运行（仓库根目录）：julia --project julia/ch11/ch11_set_mandelbrot.jl
    # 输出：images/mandelbrot-set.png（覆盖同名参考图，使书稿直接引用生成结果）
    #
    # 参考图的关键约定：
    #   显示域 [-2.5, 1.0] × [-1.5, 1.5]；1000×1000 网格、50 次迭代；
    #   逃逸计数以约 [10.25, 48.2] 归一化到 afmhot 色带（深红→橙→黄→白）；
    #   白底 1090×545 画布，中央 420×420 方形绘图区，白色网格线与深灰刻度。


    X_RANGE = (-2.5, 1.0)
    Y_RANGE = (-1.5, 1.5)
    N_POINTS = 1000
    N_ITER = 50
    CMIN, CMAX = 10.25, 48.2
    GRID_COLOR = RGBf(241 / 255, 241 / 255, 241 / 255)
    TEXT_COLOR = RGBf(38 / 255, 38 / 255, 38 / 255)

    """按参考图的无阈值规则计算逃逸计数 Q[j, i]。"""
    function escape_counts()
        xs = range(X_RANGE[1], X_RANGE[2]; length=N_POINTS)
        ys = range(Y_RANGE[1], Y_RANGE[2]; length=N_POINTS)
        Q = Matrix{Float64}(undef, N_POINTS, N_POINTS)
        for (j, yi) in enumerate(ys), (i, xr) in enumerate(xs)
            c = complex(xr, yi)
            z = c
            q = 0.0
            for _ in 1:N_ITER
                isfinite(abs(z)) || break
                q += 1
                z = z^2 + c
            end
            Q[j, i] = q
        end
        return xs, ys, Q
    end

    """参考图使用的 afmhot 连续色带：`2t`、`2t-1/2`、`2t-1` 三段裁剪。"""
    function afmhot_palette(n=256)
        colors = Vector{typeof(RGBf(0, 0, 0))}(undef, n)
        colors[1] = RGBf(10 / 255, 0, 0)  # 参考图最暗处不是纯黑
        for k in 2:n
            t = (k - 1) / (n - 1)
            colors[k] = RGBf(clamp(2t, 0, 1), clamp(2t - 0.5, 0, 1), clamp(2t - 1, 0, 1))
        end
        return colors
    end

    function main()
        xs, ys, Q = escape_counts()

        fig = Figure(size=(1090, 545), backgroundcolor=:white)
        ax = Axis(
            fig;
            # 参考图绘图区：像素 x=349..768、y=65..484（Makie 的 y 自下而上）
            bbox=BBox(349, 768, 61, 480),
            limits=(X_RANGE[1], X_RANGE[2], Y_RANGE[1], Y_RANGE[2]),
            aspect=nothing,
            backgroundcolor=:white,
            # 网格与边框在 image! 之后手工绘制，确保压在栅格图层之上
            xgridvisible=false, ygridvisible=false,
            bottomspinevisible=false, leftspinevisible=false,
            topspinevisible=false, rightspinevisible=false,
            xticks=range(X_RANGE[1], X_RANGE[2]; length=7),
            yticks=range(Y_RANGE[1], Y_RANGE[2]; length=6),
            xtickformat=vs -> [@sprintf("%.1f", v) for v in vs],
            ytickformat=vs -> [@sprintf("%.1f", v) for v in vs],
            xticklabelsize=20, yticklabelsize=20,
            xticklabelcolor=TEXT_COLOR, yticklabelcolor=TEXT_COLOR,
            xticklabelfont="Times New Roman", yticklabelfont="Times New Roman",
            xticksize=0, yticksize=0,
            xtickalign=0, ytickalign=0,
            xlabelvisible=false, ylabelvisible=false,
            xminorticksvisible=false, yminorticksvisible=false,
        )

        # Q 的下标是 [y, x]，image! 需要 [x, y]，故转置
        image!(
            ax, (xs[1], xs[end]), (ys[1], ys[end]), (Q' .- CMIN) ./ (CMAX - CMIN);
            colormap=cgrad(afmhot_palette()), colorrange=(0, 1), interpolate=false,
        )

        xlo, xhi = X_RANGE
        ylo, yhi = Y_RANGE
        for xv in range(xlo, xhi; length=7)
            lines!(ax, [xv, xv], [ylo, yhi]; color=GRID_COLOR, linewidth=1.5)
        end
        for yv in range(ylo, yhi; length=6)
            lines!(ax, [xlo, xhi], [yv, yv]; color=GRID_COLOR, linewidth=1.5)
        end

        # 参考图为 1090×545，直接落盘 PNG（渲染倍率 1）
        path = Dynamics.save_png!(fig, "mandelbrot-set"; px=1)
        return fig, path
    end

    _show_result(main())
end

# ╔═╡ cb102f61-304d-5a99-928a-5d0760b76d9a
md"""
### `ch11_sierpinski_square.jl`
"""

# ╔═╡ afadb1da-dc8c-5940-8bd9-0789b1a28088
let
    _FIGURE_TMP_READY
    # 第 11 章「IFS 与自相似」配图：递归四分方格。
    # 忠实复刻 book-probability/python/fractals.py 的 fractals/sierpinski_square：
    # 起点 (−100,−100)、边长 100、递归 3 层，最小方格蓝色、祖先方格浅灰。
    # 运行（仓库根目录）：julia --project julia/ch11/ch11_sierpinski_square.jl
    # 输出：images/sierpinski-square.png


    NAME = "sierpinski-square"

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

    _show_result(main())
end

# ╔═╡ 87a9a4cd-fb0f-5cb2-956e-e2d252d4fc8f
md"""
### `ch11_sierpinski_triangle.jl`
"""

# ╔═╡ ecc35c5e-348a-58c5-ac42-3527603d3fd1
let
    _FIGURE_TMP_READY
    # 第 11 章「IFS 与自相似」配图：递归填充三角形。
    # 忠实复刻 book-probability/python/fractals.py 的 fractals/sierpinski_triangle：
    # 顶点 (−100,−50)/(0,100)/(100,−50)、递归 3 层，每一深度用一种颜色填充。
    # 运行（仓库根目录）：julia --project julia/ch11/ch11_sierpinski_triangle.jl
    # 输出：images/sierpinski-triangle.png


    NAME = "sierpinski-triangle"
    COLORMAP = (:blue, :red, :green, :white, :yellow, :violet, :orange)

    function main()
        book_theme!()
        tris = sierpinski_triangles([(-100, -50), (0, 100), (100, -50)], 3)

        fig = Figure(size=(600, 600))
        ax = Axis(fig[1, 1]; title="Sierpinski Triangles")
        for (vertices, lvl) in tris
            poly!(ax, vertices; color=COLORMAP[lvl+1],
                strokecolor=:black, strokewidth=0.3)
        end
        ax.aspect = DataAspect()
        hidedecorations!(ax)
        hidespines!(ax)
        autolimits!(ax)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        return nothing
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ bf895dc4-a705-57b2-9512-b42c5fad0c3f
# ╔═╡ 08b6edba-90ad-52ca-8c38-675552cd4a0c
# ╔═╡ f079de27-6984-59fc-9874-fa0b324013c6
# ╔═╡ abeac012-6fbd-5c1b-af8c-b4be015ce9bf
# ╔═╡ 410f5605-463d-52b9-9f8e-1bf7d9446575
# ╔═╡ 4b7452bd-4a48-5ed2-95b8-4a328049d879
# ╔═╡ da062c5f-37bd-5b60-b8fa-51badf5b605c
# ╔═╡ c5d59c7d-01fb-54d7-b013-55a68bbbced9
# ╔═╡ d6ac8338-a701-557e-b138-7adcf1cfa5ad
# ╔═╡ acdd4a61-f367-592e-8666-b70d06c678da
# ╔═╡ e2eeb5c1-64ef-5101-a7aa-6fae38b23903
# ╔═╡ ad6aa98c-56d5-526a-aa79-3c62abaab8d8
# ╔═╡ df45f48c-2109-5666-8288-daa62343ccd1
# ╔═╡ e395641f-73f5-509f-945e-f950319e3667
# ╔═╡ 39edea98-1f0b-5af4-bde6-f01311601853
# ╔═╡ 9155cc72-8db5-53f0-b503-dab3422ea3cc
# ╔═╡ e584eb55-43c8-5b3c-a37d-73ceadb49243
# ╔═╡ 65e04fb8-a729-5895-8d49-78f07ff3048a
# ╔═╡ 8c1a6842-fdb1-5998-8327-976534e6b834
# ╔═╡ a8a11a9f-f2d8-51a7-a804-c7fef39458e4
# ╔═╡ 9abe276e-1d8c-5e66-b003-d97cf1d22148
# ╔═╡ b7b56b4a-6017-54eb-ac84-50eb4ce07c8d
# ╔═╡ baf80897-3136-5eda-b4c4-9bceac75b202
# ╔═╡ 4c5300be-0ed9-5fc8-a698-a7241cebf640
# ╔═╡ cb102f61-304d-5a99-928a-5d0760b76d9a
# ╔═╡ afadb1da-dc8c-5940-8bd9-0789b1a28088
# ╔═╡ 87a9a4cd-fb0f-5cb2-956e-e2d252d4fc8f
# ╔═╡ ecc35c5e-348a-58c5-ac42-3527603d3fd1
