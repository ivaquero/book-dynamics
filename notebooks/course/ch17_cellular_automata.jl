### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 17
#> section = 1
#> order = 17
#> title = "第 17 章 元胞自动机"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ a9f97d32-11c3-5151-8d13-e7752603f8f2
md"""
# 第 17 章 元胞自动机

对应 Typst 源文件：`17-元胞自动机.typ`。

代码来源：`julia/ch17/ch17_*.jl`（共 8 个脚本）。
"""

# ╔═╡ 4558bbc7-3286-5852-ac31-68851b72970a
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 39512287-8694-52ca-b1ca-c58ee9a07817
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

# ╔═╡ 39a78c4d-4c75-547b-bc4e-cc4f1422ea0b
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

# ╔═╡ 7f04ae27-6603-5c7c-a4e2-5610fd152623
md"""
### `ch17_ca_boundary.jl`
"""

# ╔═╡ 597f90eb-d090-50ce-8d7a-8829c089d67e
let
    _FIGURE_TMP_READY
    # 一维元胞自动机的四种边界处理：周期、固定、绝热、反射。
    # 实线格为内部 12 格（深灰 = 活，白 = 死），两端虚线格是边界外的“虚拟邻居”，
    # 蓝色箭头指出该虚拟邻居的状态来自哪一格；固定边界的虚拟格恒取常量 0。
    # 周期、固定、反射三面板的虚拟格状态不手写，而由 CellularAutomata 单步结果反推：
    # 规则 240 的输出等于左邻居、规则 170 的输出等于右邻居，故第 1 格（第 N 格）
    # 的下一状态就是其左（右）虚拟邻居的取值。绝热边界包内未提供，按定义直接取边界态。
    # 运行（仓库根目录）：julia --project julia/ch17/ch17_ca_boundary.jl
    # 输出：images/ca-boundary.png


    STROKE = colorant"#b8c3cd"
    GHOST_STROKE = colorant"#8c98a4"
    LIVE = colorant"#2b2b2b"
    DEAD = colorant"#ffffff"
    LINK = colorant"#4c72b0"
    LABELS = ("a", "b", "c", "d")

    S = [1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1]   # 四幅面板共用同一初态
    N = length(S)
    COPY_LEFT = 240    # 输出 = 左邻居
    COPY_RIGHT = 170   # 输出 = 右邻居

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

    _show_result(main())
end

# ╔═╡ cd8417eb-41aa-5b61-bc3b-4fe4ad72748f
md"""
### `ch17_ca_classes.jl`
"""

# ╔═╡ b7d27d82-edb5-52fb-ba42-21374d9c3df5
let
    _FIGURE_TMP_READY
    # Wolfram 四类行为的时空图：规则 250（I 类）、18（II 类）、30（III 类）、110（IV 类）。
    # 环（周期边界）长 201，演化 140 步，初态按 p = 0.5 随机取活；时间自上而下增大。
    # 规则号经随机初态的收敛性筛选：250 于第 7 步起整环全活（逐格周期 1）；
    # 18 的斑图稀疏、多数格点很快定常或两拍振荡，但整条构型在 140 步内不严格重复；
    # 30 与 110 无周期，其中 110 有 41 格落入周期 7 的背景、其余嵌着可长距离传播的结构，故列为复杂型。
    # 像素图直接存 SVG 会把每格画成矩形（体积上百 MB），故沿用 ch11 的做法：
    # 先渲染 PNG，再以 base64 内嵌进一层 SVG 外壳。
    # 成图之外，脚本末尾还打印题注用到的全部统计量（逐格周期分布、末 30 步密度、
    # 整环首次全活与整环严格周期，以及规则 90 的两条恒等式），供正文数字溯源。
    # 运行（仓库根目录）：julia --project julia/ch17/ch17_ca_classes.jl
    # 输出：images/ca-four-classes.png + stdout 统计表


    N = 201
    T = 140
    SEED = 20261212
    FIGSIZE = (760, 470)
    PX = 2
    RULES = (250, 18, 30, 110)
    CLASS = ("class I", "class II", "class III", "class IV")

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

    function main()
        book_theme!()
        fig = Figure(size=FIGSIZE)
        for (k, rule) in enumerate(RULES)
            panel!(fig, 1 + (k - 1) ÷ 2, 1 + (k - 1) % 2, rule, CLASS[k])
        end
        return fig, Dynamics.save_png!(fig, "ca-four-classes"; px=PX)
    end

    """题注数字的出处：逐格周期分布（判据：末 2p 步以 p 为重复）、末 30 步密度、
    整环首次全活与整环严格周期。与正文 §Wolfram 分类 的图注逐项对应。"""
    function report_stats()
        init = random_row(N)
        println("初态活格数 = $(sum(init))/$(N)，p = 0.5，SEED = $(SEED)，T = $(T)")
        for (rule, cls) in zip(RULES, CLASS)
            M = ca_evolve(rule, copy(init), T)
            dens = [count(==(1), M[:, j]) / N for j in 1:T]
            cnt = Dict{Int,Int}()
            aper = 0
            for i in 1:N
                p = first_period(@view(M[i, :]))
                p === nothing ? (aper += 1) : (cnt[p] = get(cnt, p, 0) + 1)
            end
            @printf "规则 %3d（%s）：末 30 步密度 %.4f ± %.4f\n" rule cls mean(dens[(T-29):T]) std(dens[(T-29):T])
            @printf "    逐格周期分布 %s，未见周期 %d 格\n" sort(collect(cnt)) aper
            @printf "    首次整环全活 %s，整环严格周期(≤70) %s\n" something(findfirst(j -> all(M[:, j] .== 1), 1:T), "无") something(ring_period(M), "无")
        end
        # 规则 90：随机初态下的密度判据 + 第 11 章两条恒等式的逐点核验
        M90r = ca_evolve(90, copy(init), T)
        d90 = [count(==(1), M90r[:, j]) / N for j in 1:T]
        @printf "规则  90（III）：末 30 步密度 %.4f ± %.4f，整环严格周期(≤70) %s\n" mean(d90[(T-29):T]) std(d90[(T-29):T]) something(ring_period(M90r), "无")
        seed_one = let v = zeros(Int, N)
            v[(N+1)÷2] = 1
            v
        end
        M90 = ca_evolve(90, seed_one, 20)
        bad = 0
        for t in 0:19, d in (-t):t
            (t + d) % 2 != 0 && continue
            val = M90[mod((N+1)÷2-1+d, N)+1, t+1]
            val == mod(binomial(t, (t + d) ÷ 2), 2) || (bad += 1)
        end
        @printf "规则 90：x^t_{c+d} = C(t,(t+d)/2) mod 2 对 t ≤ 19 逐点核验，不符 %d 处\n" bad
        M90b = ca_evolve(90, random_row(N), 129)
        badm = 0
        for m in 0:7
            a = (1 << m)
            for i in 1:N
                lhs = M90b[i, a+1]
                rhs = mod(M90b[mod(i-1-a, N)+1, 1] + M90b[mod(i-1+a, N)+1, 1], 2)
                lhs == rhs || (badm += 1)
            end
        end
        @printf "规则 90：x^{2^m} = 平移相加 对 m ≤ 7（N = %d）逐点核验，不符 %d 处\n" N badm
        # 规则 18 单粒：习题 9 的两条计数恒等式，以及 y_t = 2^{s_2(t-1)} 的失效时刻
        M18 = ca_seed(18, 129, 200)
        s2(m) = count(==(1), digits(m; base=2))
        yt = [count(==(1), M18[:, t]) for t in 1:200]
        @printf "规则 18 单粒（环长 129）：y_t = 2^{s_2(t-1)} 首次失效于 t = %s\n" something(findfirst(t -> yt[t] != 2^s2(t - 1), 1:200), "200 步内无")
        cum = cumsum(yt)
        okk = all(cum[2^k] == 3^k for k in 1:6)
        @printf "    累计活格数 S(2^k) = 3^k 对 k ≤ 6 核验：%s（%s）\n" okk join([string(cum[2^k]) for k in 1:6], ", ")
        return nothing
    end

    # 逐格最小周期：末 2p 步内 s[j] == s[j+p] 全部成立，则判为该格已进入周期 p
    function first_period(s::AbstractVector; maxp::Int=60)
        ax = axes(s, 1)
        half = (last(ax) - first(ax) + 1) ÷ 2
        for p in 1:min(maxp, half)
            all(s[j] == s[j+p] for j in (last(ax)-2p+1):(last(ax)-p)) && return p
        end
        return nothing
    end

    # 整环最小重复周期：最后 2p 步逐拍重现
    function ring_period(M::AbstractMatrix; cap::Int=70)
        ax1, ax2 = axes(M)
        half = (last(ax2) - first(ax2) + 1) ÷ 2
        for p in 1:min(cap, half)
            all(all(M[i, j] == M[i, j+p] for i in ax1) for j in (last(ax2)-2p+1):(last(ax2)-p)) && return p
        end
        return nothing
    end

    main()
    _show_result(report_stats())
end

# ╔═╡ 4d790adc-2fc4-5d82-a7fa-90de151851a8
md"""
### `ch17_ca_neighborhood.jl`
"""

# ╔═╡ 380dc4e3-f79e-5bee-83c4-a16f6b32a3a9
let
    _FIGURE_TMP_READY
    # 初等元胞自动机的邻域类型示意：一维半径 1、半径 2，二维 von Neumann 与 Moore 邻域。
    # 中心细胞染深红，半径 1 的邻居浅蓝，半径 2 的外环更淡；被更新细胞只读这些格。
    # 二维面板的染色格直接取自 CellularAutomata.neighborhood_offsets，与演化核同一来源。
    # 运行（仓库根目录）：julia --project julia/ch17/ch17_ca_neighborhood.jl
    # 输出：images/ca-neighborhood.png


    STROKE = colorant"#b8c3cd"
    CENTER = colorant"#8b1a1a"
    NEAR = colorant"#cfe0ef"
    FAR = colorant"#eef4fa"
    WHITE = colorant"#ffffff"
    LABELS = ("a", "b", "c", "d")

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
        Label(grid[r, c, TopLeft()]; text="(" * LABELS[r*2-2+c] * ")",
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

    _show_result(main())
end

# ╔═╡ ba08e0b0-5e1e-54ab-b726-1b1a0e30f22f
md"""
### `ch17_ising.jl`
"""

# ╔═╡ 3d8dbe64-c358-5bf8-bb60-7c16b611cd81
let
    _FIGURE_TMP_READY
    # 第 17 章「Ising 模型」一节配图：二维方格 Ising 的磁化强度与比热。
    # Metropolis 单旋翻转蒙特卡洛（J=1，k_B=1，周期边界），L=32，每个温度先 2000 拍
    # 平衡、再 4000 拍测量；比热由能量涨落 ⟨E²⟩−⟨E⟩² 除以 N T² 给出。
    # 与 Onsager 1944 的自发磁化精确式
    #   m*(T) = (1 - sinh^(-4)(2/T))^(1/8)   (T < T_c)
    # 逐点对比，T_c = 2/ln(1+√2)。临界点附近的偏离是有限尺寸圆化与临界减速所致，
    # 正文按脚本打印值引用。
    # 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch17/ch17_ising.jl
    # 输出：images/ising-critical.png


    SEED = 20261212
    L = 32
    NN = L * L
    BURN = 2000
    SAMPLES = 4000
    TS = [1.5, 1.8, 2.0, 2.1, 2.2, 2.27, 2.35, 2.5, 2.8, 3.2]
    TC = 2 / log(1 + sqrt(2))
    NAME = "ising-critical"

    function onsager_m(T::Real)
        T >= TC && return 0.0
        return (1 - sinh(2 / T)^-4)^0.125
    end

    function main()
        book_theme!()
        rng = MersenneTwister(SEED + 21)
        s = ones(Int8, L, L)

        "翻一个自旋前的 onsite 能量贡献 −s_i·Σ_邻居 s_j"
        function onsite(i::Int, j::Int)
            up, dn = s[mod1(i - 1, L), j], s[mod1(i + 1, L), j]
            lf, rt = s[i, mod1(j - 1, L)], s[i, mod1(j + 1, L)]
            return -Float64(s[i, j]) * (up + dn + lf + rt)
        end

        function sweep!(T::Real, n::Int)
            for _ in 1:n
                for _ in 1:NN
                    i, j = rand(rng, 1:L), rand(rng, 1:L)
                    dE = -2 * onsite(i, j)
                    if dE ≤ 0 || rand(rng) < exp(-dE / T)
                        s[i, j] = -s[i, j]
                    end
                end
            end
        end

        function measure(T::Real, n::Int)
            msum, esum, esq = 0.0, 0.0, 0.0
            for _ in 1:n
                sweep!(T, 1)
                mm = abs(sum(s)) / NN
                # onsite 求和对每条键计了两次，故真实 E/N 要再乘 1/2
                ee = 0.5 * sum(onsite(i, j) for i in 1:L, j in 1:L) / NN
                msum += mm
                esum += ee
                esq += ee * ee
            end
            nf = Float64(n)
            ebar = esum / nf
            ve = esq / nf - ebar^2
            return msum / nf, ebar, NN * ve / T^2      # C_V / N = N·var(E/N)/T²
        end

        ms, es, cvs = Float64[], Float64[], Float64[]
        println("  T      m(MC)     m(Onsager)   E/N      C_V/N")
        for T in TS
            sweep!(T, BURN)
            m, e, cv = measure(T, SAMPLES)
            push!(ms, m)
            push!(es, e)
            push!(cvs, cv)
            @printf "  %.2f   %.4f    %.4f       %.4f   %.4f\n" T m onsager_m(T) e cv
        end
        k = argmax(cvs)
        @printf "C_V 峰值位置 T = %.2f（T_c = %.5f，L=%d 有限尺寸圆化）\n" TS[k] TC L
        @printf "低温 T=1.5 处 |m_MC − m_Onsager| = %.4f\n" abs(ms[1] - onsager_m(TS[1]))
        @printf "T=2.27 略高于 T_c，实测 m = %.4f 而非 0：临界减速使 %d 拍内未完成重整化\n" ms[6] SAMPLES

        fig = Figure(size=(760, 300))
        ax1 = Axis(fig[1, 1]; xlabel="T", ylabel=L"m = \langle|\sigma|\rangle",
            title="magnetization vs Onsager exact", limits=(1.4, 3.3, 0, 1.05))
        tt = range(1.4, 3.3; length=200)
        lines!(ax1, tt, onsager_m.(tt); color=:black, linewidth=1.4, label=L"m^*(T)=(1-\sinh^{-4}(2/T))^{1/8}")
        scatter!(ax1, TS, ms; color=:crimson, markersize=6, label="Metropolis, L=32")
        vlines!(ax1, [TC]; color=:gray, linestyle=:dash, linewidth=0.9, label=L"T_c=2/\ln(1+\sqrt{2})")
        axislegend(ax1; position=:rb, fontsize=8.5)

        ax2 = Axis(fig[1, 2]; xlabel="T", ylabel=L"C_V/N", title="specific heat from energy fluctuations",
            limits=(1.4, 3.3, nothing, nothing))
        lines!(ax2, TS, cvs; color=:navy, linewidth=1.3)
        scatter!(ax2, TS, cvs; color=:navy, markersize=6)
        vlines!(ax2, [TC]; color=:gray, linestyle=:dash, linewidth=0.9, label=L"T_c")
        axislegend(ax2; position=:rt, fontsize=8.5)
        ax2.title = "peak C_V/N = $(round(cvs[k]; digits=3)) at T = $(round(TS[k]; digits=2))"

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        return nothing
    end

    _show_result(main())
end

# ╔═╡ f9af8ff6-d390-52eb-a443-ef0a422f1792
md"""
### `ch17_ising_wolff.jl`
"""

# ╔═╡ 9f602fd7-b455-53dc-93c8-b05bd7de320d
let
    _FIGURE_TMP_READY
    # 第 17 章「Ising 模型」配图：Wolff 簇算法。
    # 忠实复刻 book-probability/python/physics.py 的 physics/ising：
    # 3×3 格点、T=2.0、同向键以 1−exp(−2/T) 成簇、1000 步、seed=1337，
    # 横轴蒙特卡洛步、纵轴总磁化强度的蓝色散点。
    # 与 ch17_ising.jl 互补：那支脚本用 Metropolis 单自旋翻转扫温度求临界指数，
    # 本脚本只画 Wolff 簇更新单温度下的磁化强度涨落。
    # 运行（仓库根目录）：julia --project julia/ch17/ch17_ising_wolff.jl
    # 输出：images/ising-wolff.png


    NAME = "ising-wolff"

    function main()
        book_theme!()
        steps = 1000
        history = ising_wolff_history(; grid_size=3, temperature=2.0,
            num_steps=steps, seed=1337)

        fig = Figure(size=(800, 400))
        ax = Axis(fig[1, 1]; xlabel="Monte Carlo Steps", ylabel="Magnetization",
            title="Wolff Algorithm - 3x3 Ising Model at T=2.0")
        scatter!(ax, 1:steps, history; color=:blue, markersize=3)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        return nothing
    end

    _show_result(main())
end

# ╔═╡ e1c094f6-81e8-5e03-96fb-95c87d57af13
md"""
### `ch17_langton_ant.jl`
"""

# ╔═╡ 578fb670-41d5-5008-a442-6f17768398f1
let
    _FIGURE_TMP_READY
    # Langton 蚂蚁：验证正文 §Langton 蚂蚁与 Λ 法则 里那句"前约 10^4 步杂乱无章，
    # 随后进入每 104 步平移 (2, 2) 的高速公路，并在此后五十万步里重复四千余次"。
    #
    # 做法：在无限棋盘（用 Set 记黑格，避免边界反射干扰）上从空白单格起步，
    # 逐步记录 (x, y, 朝向)；随后扫描最长的"定常平移段"——满足
    # 第 t+104 拍与第 t 拍朝向相同、位移为同一常数的连续段。
    # 脚本打印：该段的起始步、周期长度、每周期净位移、连续周期数，以及
    # 自起始步起到末步按周期计共多少拍。
    #
    # 运行（仓库根目录）：julia --project julia/ch17/ch17_langton_ant.jl


    DIRS = ((1, 0), (0, 1), (-1, 0), (0, -1))   # 右、上、左、下
    STEPS = 500_000
    PERIOD = 104

    """单遍模拟：返回长度 STEPS 的 (x, y, 朝向) 序列，以及末态黑格数。"""
    function run_ant(steps::Int)
        x = y = 0
        d = 1
        black = Set{Tuple{Int,Int}}()
        states = Vector{Tuple{Int,Int,Int}}(undef, steps)
        for t in 1:steps
            if (x, y) in black
                d = mod1(d - 1, 4)          # 黑格：右转
                delete!(black, (x, y))
            else
                d = mod1(d + 1, 4)          # 白格：左转
                push!(black, (x, y))
            end
            x += DIRS[d][1]
            y += DIRS[d][2]
            states[t] = (x, y, d)
        end
        return states, length(black)
    end

    """最长的"平移周期段"：返回 (起始步, 连续周期数, 每周期位移)。"""
    function longest_highway(states::Vector, p::Int; t0min::Int=3_000)
        v = (0, 0)
        run = 0
        seg_t0 = 0
        best = (0, 0, (0, 0))
        for t in t0min:(lastindex(states)-p)
            a = states[t]
            b = states[t+p]
            vv = (b[1] - a[1], b[2] - a[2])
            if a[3] == b[3] && vv == v
                run += 1
            else
                run > best[2] && (best = (seg_t0, run, v))
                v = vv
                seg_t0 = t
                run = (a[3] == b[3]) ? 1 : 0
            end
        end
        run > best[2] && (best = (seg_t0, run, v))
        return best
    end

    function main()
        states, nblack = run_ant(STEPS)
        t0, nrun, disp = longest_highway(states, PERIOD)
        @printf "Langton 蚂蚁（空白单格起步，%d 步）\n" STEPS
        @printf "  最长平移周期段：自第 %d 步起，连续 %d 拍满足平移关系（覆盖至第 %d 步）\n" t0 nrun (t0 + nrun)
        @printf "  周期长度 = %d 步，每周期净位移 = (%d, %d)，即连续 %d 个完整周期\n" PERIOD disp[1] disp[2] div(nrun, PERIOD)
        @printf "  自第 %d 步至末步按 %d 步计共 %d 个周期；末态位置 = %s，黑格数 = %d\n" t0 PERIOD div(STEPS - t0, PERIOD) states[end] nblack
        @printf "  前 %d 步（约 10^4 量级）为过渡瞬态，无平移周期性\n" t0
        return nothing
    end

    _show_result(main())
end

# ╔═╡ 144a863c-6592-5715-853b-ef6a44c1538a
md"""
### `ch17_percolation.jl`
"""

# ╔═╡ 2519cf1e-c97e-53f6-86da-77f0ce58ee8d
let
    _FIGURE_TMP_READY
    # 第 17 章「渗流」一节配图：同一张多孔介质在四个填充率下的湿化结果。
    # 湿化过程用 CellularAutomata.jl 的 Life 规则实现——出生集 {1,…,4}、存活集 {0,…,4}、
    # von Neumann(1) 邻域，即"有活邻居就活、活了就恒活"的膨胀（dilation），再用多孔掩膜
    # 逐拍取交；取 von Neumann 而非 Moore 邻域是为了让湿化簇与 4 连通（最近邻）的
    # 标准格点渗流一致——脚本内用 BFS 独立复算并逐一核对两者给出同一个簇。
    # 同时扫描 L=64/128 的左右穿越概率定出实测 p_c，并对临界大簇做盒计数。
    # 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch17/ch17_percolation.jl
    # 输出：images/ca-percolation.png


    SEED = 20261212
    L = 48                     # 成图用的格阵边长
    PS = (0.40, 0.55, 0.592746, 0.70)
    FIGSIZE = (760, 210)
    PX = 3
    NAME = "ca-percolation"
    PC_EXACT = 0.592746        # 方格点 4 连通 site 渗流的数值公认阈值（未严格证明）

    # 膨胀规则（4 邻域）：死格有 ≥1 个活邻居即活；活格恒活（存活集含 0，孤立活格也不灭）
    DILATE = Life(((1, 2, 3, 4), (0, 1, 2, 3, 4)); neighborhood=VonNeumann(1))

    "随机多孔介质：每格以概率 p 打通"
    function porous(p::Real, n::Integer, rng)
        return [rand(rng) < p ? 1 : 0 for _ in 1:n, _ in 1:n]
    end

    """
    从最左列开始湿化：每拍先由 CellularAutomata.jl 推进一步膨胀，再与多孔介质取交
    （非多孔格永不湿）。返回 (湿格掩膜, 收敛拍数, 是否左右贯通)。
    """
    function wetify(porous::AbstractMatrix{Int}; maxsteps=20_000)
        ax1, ax2 = axes(porous)
        left, right = first(ax2), last(ax2)
        wet = zeros(Int, size(porous))
        for i in ax1
            porous[i, left] == 1 && (wet[i, left] = 1)
        end
        steps = 0
        while true
            grown = next_state(DILATE, wet; boundary=ConstantBoundary(0))
            nxt = [grown[i, j] == 1 && porous[i, j] == 1 ? 1 : 0 for i in ax1, j in ax2]
            steps += 1
            nxt == wet && break
            wet = nxt
            steps ≥ maxsteps && break
        end
        crosses = any(wet[i, right] == 1 for i in ax1)
        return wet, steps, crosses
    end

    "独立算法（4 邻域 BFS）复算与左列相连的开格集合，用于校验 CA 湿化"
    function bfs_cluster(porous::AbstractMatrix{Int})
        ax1, ax2 = axes(porous)
        left, right = first(ax2), last(ax2)
        n, m = last(ax1), last(ax2)
        seen = falses(size(porous))
        stack = Int[]
        for i in ax1
            porous[i, left] == 1 && !seen[i, left] && (seen[i, left]=true; push!(stack, i))
        end
        while !isempty(stack)
            k = pop!(stack)
            i, j = (k - 1) % n + 1, (k - 1) ÷ m + 1
            for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                ii, jj = i + di, j + dj
                (first(ax1) ≤ ii ≤ last(ax1) && left ≤ jj ≤ right) || continue
                (seen[ii, jj] || porous[ii, jj] != 1) && continue
                seen[ii, jj] = true
                push!(stack, ii + (jj - 1) * n)
            end
        end
        return seen
    end

    function panel!(fig, col, p, porous, wet; title)
        state = [porous[i, j] == 0 ? 0 : (wet[i, j] == 1 ? 2 : 1) for i in axes(porous, 1), j in axes(porous, 2)]
        ax = Axis(fig[1, col]; aspect=DataAspect(), title=title,
            xgridvisible=false, ygridvisible=false,
            xticklabelsvisible=false, yticklabelsvisible=false,
            xticksvisible=false, yticksvisible=false, xticksize=0, yticksize=0,
            leftspinevisible=true, rightspinevisible=false,
            topspinevisible=true, bottomspinevisible=true, spinewidth=0.6,
            titlesize=11)
        image!(ax, (0, size(porous, 2)), (0, size(porous, 1)), Float64.(state);
            colormap=[RGBf(0.88, 0.88, 0.88), RGBf(0.99, 0.99, 0.99), RGBf(0.12, 0.20, 0.45)],
            colorrange=(0, 2), interpolate=false)
        return ax
    end

    "像素图直接存 SVG 会把每格画成矩形，故先渲染 PNG，再包一层 base64 的 SVG 外壳。"
    function main()
        book_theme!()
        rng = MersenneTwister(SEED)
        fig = Figure(size=FIGSIZE)
        for (k, p) in enumerate(PS)
            por = porous(p, L, rng)
            wet, steps, crosses = wetify(por)
            seen = bfs_cluster(por)
            agree = all(wet .== Int.(seen))
            nf = count(==(1), wet)
            @printf "成图 L=%d  p=%.6f：湿化收敛于 %3d 拍，湿格 %5d/%d = %.4f，左右贯通 = %-5s（与 BFS 逐一相符 = %s）\n" L p steps nf (L*L) nf/(L*L) crosses agree
            panel!(fig, k, p, por, wet; title="p = $(round(p; digits=3))")
        end
        out = Dynamics.save_png!(fig, "ca-percolation"; px=PX)
        println("图已保存：", out)

        # ── 正文用的阈值扫描（BFS 判贯通，样本 400）──
        println("\n── 穿越概率与 p_c（L 递增，每点 400 个样本）──")
        for n in (64, 128)
            rng2 = MersenneTwister(SEED + 5)
            ps = range(0.46, 0.74; length=15)
            probs = Float64[]
            for p in ps
                c = 0
                for _ in 1:400
                    por = porous(p, n, rng2)
                    seen = bfs_cluster(por)
                    c += any(seen[i, n] for i in 1:n)
                end
                push!(probs, c / 400)
            end
            idx = findfirst(q -> q ≥ 0.5, probs)
            pc = ps[idx]
            if idx > 1
                p0, p1, q0, q1 = ps[idx-1], ps[idx], probs[idx-1], probs[idx]
                pc = p0 + (0.5 - q0) / (q1 - q0) * (p1 - p0)
            end
            @printf "  L=%-4d 实测 P_cross=0.5 处 p_c = %.4f（严格值 %.6f）\n" n pc PC_EXACT
            println("       p 值：", round.(ps; digits=3))
            println("       P_cross：", round.(probs; digits=3))
        end

        println("\n── 临界大簇的盒维数（L=256，p=p_c）──")
        rng3 = MersenneTwister(SEED + 7)
        por = porous(PC_EXACT, 256, rng3)
        seen = bfs_cluster(por)
        wmask = Int.(seen)
        ls = [2, 4, 8, 16, 32, 64]
        nb = [boxcount(wmask, l) for l in ls]
        @printf "  ℓ = %s\n  N = %s\n" join(ls, ", ") join(nb, ", ")
        for k in axes(ls, 1)[2:end]
            @printf "  ℓ∈[%2d,%2d] 局部斜率 = %.3f\n" ls[k-1] ls[k] log(nb[k-1]/nb[k]) / log(ls[k]/ls[k-1])
        end
        x = log.(1 ./ ls)
        y = log.(nb)
        mx, my = sum(x)/length(x), sum(y)/length(y)
        s = sum((x .- mx) .* (y .- my)) / sum((x .- mx) .^ 2)
        @printf "  全段拟合 d_f = %.3f（理论 91/48 = %.4f）；簇含 %d 格，占全阵 %.4f\n" s 91/48 count(==(1), wmask) count(==(1), wmask)/(256*256)

        println("\n── 湿化拍数随 p 的变化（L=128，临界慢化）──")
        rng4 = MersenneTwister(SEED + 3)
        for p in (0.45, 0.50, 0.55, PC_EXACT, 0.65, 0.75)
            por2 = porous(p, 128, rng4)
            w2, st, cr = wetify(por2)
            @printf "  p=%.6f：收敛 %4d 拍，湿格占比 %.4f，贯通 %s\n" p st count(==(1), w2)/(128*128) cr
        end

        neighborhood_contrast()
        return nothing
    end

    "边长 l 的盒子中，至少碰到一个湿格者计数"
    function boxcount(mask::AbstractMatrix{Int}, l::Integer)
        ax1, ax2 = axes(mask)
        nb = 0
        for i0 in first(ax1):l:last(ax1)
            for j0 in first(ax2):l:last(ax2)
                hit = false
                for i in i0:min(i0 + l - 1, last(ax1))
                    for j in j0:min(j0 + l - 1, last(ax2))
                        if mask[i, j] == 1
                            hit = true
                            break
                        end
                    end
                    hit && break
                end
                hit && (nb += 1)
            end
        end
        return nb
    end

    "邻域换成 Moore(1)（含对角，即 8 连通）时的湿化簇大小，用于说明「邻域即模型」"
    function moore_contrast(n::Int, p::Float64, seed::Int)
        D8 = Life(((1, 2, 3, 4, 5, 6, 7, 8), (0, 1, 2, 3, 4, 5, 6, 7, 8)))
        rng = MersenneTwister(seed)
        por = [rand(rng) < p ? 1 : 0 for _ in 1:n, _ in 1:n]
        wet = zeros(Int, n, n)
        for i in 1:n
            por[i, 1] == 1 && (wet[i, 1] = 1)
        end
        while true
            grown = next_state(D8, wet; boundary=ConstantBoundary(0))
            nxt = [grown[i, j] == 1 && por[i, j] == 1 ? 1 : 0 for i in 1:n, j in 1:n]
            nxt == wet && break
            wet = nxt
        end
        return count(==(1), por), count(==(1), wet), count(==(1), bfs_cluster(por))
    end

    "邻域 Moore(1)（含对角、8 连通）的湿化对照，用于说明「邻域即模型」。"
    function neighborhood_contrast()
        println("\n── 邻域对照（L=24，p=0.40，种子 2；同一片多孔介质）──")
        nop, w8, w4 = moore_contrast(24, 0.40, 2)
        @printf "  开格 %d：4 连通（von Neumann 邻域）湿化簇 = %d，8 连通（Moore 邻域）湿化簇 = %d\n" nop w4 w8
        println("  → 只改邻域、不改状态数与规则结构，连通性判据就换了一个模型（阈值亦随之改变）")
        return nothing
    end

    _show_result(main())
end

# ╔═╡ 3b4075cc-3ea6-587d-9c39-541200eb5181
md"""
### `ch17_sandpile.jl`
"""

# ╔═╡ fe3bdf01-a83a-5b09-a63c-8d0e1c7ecd2b
let
    _FIGURE_TMP_READY
    # 第 17 章「沙堆」一节配图：BTW 沙堆的雪崩尺寸分布（自组织临界）。
    # 规则：z ∈ {0,1,2,3}，每次随机选一格 +1，凡 z ≥ 4 的格倒落——自身减 4、四个最近邻各 +1，
    # 出界的粒子被耗散掉。一场驱动引发的倒落总次数即雪崩尺寸 S。
    # 注意：沙堆是守恒＋耗散、事件驱动的模型，倒落只在"越过阈值"的格点上发生，
    # 不属于胞自动机，故本脚本不借用 CellularAutomata.jl（同 Langton 蚂蚁一节）。
    # 三个尺寸 L=16/32/64 各跑一遍，图上只画 L=64；正文引用的数值来自本脚本的打印输出。
    # 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch17/ch17_sandpile.jl
    # 输出：images/sandpile-avalanche.png


    SEED = 20261212
    NB = ((1, 0), (-1, 0), (0, 1), (0, -1))
    NAME = "sandpile-avalanche"

    """
    从被驱动的格点开始松弛（其余格点此前已稳定），返回本场雪崩的倒落次数。
    边界开放：送给界外邻居的粒子直接离开系统（耗散）。
    """
    function relax!(z::Matrix{Int}, L::Int, i0::Int, j0::Int)
        toppled = 0
        active = Tuple{Int,Int}[(i0, j0)]
        while !isempty(active)
            nxt = Tuple{Int,Int}[]
            for (i, j) in active
                z[i, j] ≥ 4 || continue
                z[i, j] -= 4
                toppled += 1
                for (di, dj) in NB
                    ii, jj = i + di, j + dj
                    (1 ≤ ii ≤ L && 1 ≤ jj ≤ L) || continue
                    z[ii, jj] += 1
                    z[ii, jj] ≥ 4 && push!(nxt, (ii, jj))
                end
                z[i, j] ≥ 4 && push!(nxt, (i, j))
            end
            active = nxt
        end
        return toppled
    end

    "跑一个 L×L 的沙堆，返回（雪崩尺寸向量, 末态平均堆高）"
    function run_sp(L::Int, grains::Int, burn::Int, seed::Int)
        rng = MersenneTwister(seed)
        z = zeros(Int, L, L)
        sizes = Int[]
        for g in 1:grains
            i, j = rand(rng, 1:L), rand(rng, 1:L)
            z[i, j] += 1
            n = relax!(z, L, i, j)
            g > burn && n > 0 && push!(sizes, n)
        end
        return sizes, sum(z) / L / L
    end

    "y = a x^b 的指数 b（对数坐标最小二乘）"
    function logfit(x::AbstractVector, y::AbstractVector)
        mx, my = sum(x) / length(x), sum(y) / length(y)
        return sum((x .- mx) .* (y .- my)) / sum((x .- mx) .^ 2), my - mx * (sum((x .- mx) .* (y .- my)) / sum((x .- mx) .^ 2))
    end

    "累积分布 P(S ≥ s) 在中段幂律区间的指数 τ_size"
    function tau_size(sizes::Vector{Int}, L::Int)
        s = sort(sizes)
        ns = length(s)
        grid = exp10.(range(log10(4), log10(L^2 / 6); length=16))
        xs, ys = Float64[], Float64[]
        for e in grid
            k = searchsortedfirst(s, e)
            p = (ns - k + 1) / ns
            (0 < p < 1) && (push!(xs, log(e)); push!(ys, log(p)))
        end
        length(xs) < 4 && return NaN, 0.0, 0.0
        b, _ = logfit(xs, ys)
        return -b + 1, exp(xs[1]), exp(xs[end])
    end

    function main()
        book_theme!()
        println("── 三个尺寸的对照（同一套代码，只是 L 与投沙量改变）──")
        local L64, sizes64, rho64
        for (L, grains, burn) in ((16, 120_000, 20_000), (32, 250_000, 40_000), (64, 400_000, 40_000))
            sizes, rho = run_sp(L, grains, burn, SEED)
            τ, lo, hi = tau_size(sizes, L)
            s = sort(sizes)
            ns = length(s)
            i50, i90, i99 = firstindex(s) + (lastindex(s) - firstindex(s)) ÷ 2,
                           firstindex(s) + (lastindex(s) - firstindex(s)) * 9 ÷ 10,
                           firstindex(s) + (lastindex(s) - firstindex(s)) * 99 ÷ 100
            @printf "L=%-3d 投沙 %6d：雪崩 %6d 场，ρ = %.4f，⟨S⟩ = %6.2f，最大 S = %5d\n" L grains ns rho (sum(sizes)/ns) maximum(sizes)
            @printf "      P(S=1) = %.4f，P(S≥50) = %.4f，中位数 = %d，0.9 分位 = %d，0.99 分位 = %d\n" (count(==(1), sizes)/ns) (count(≥(50), sizes)/ns) s[i50] s[i90] s[i99]
            @printf "      拟合区间 s ∈ [4, %.0f] → τ_size = %.3f\n" (L^2 / 6) τ
            if L == 64
                sizes64 = sizes
                rho64 = rho
                L64 = L
            end
        end

        s = sort(sizes64)
        ns = length(s)
        println("\n── 成图用的 L=64 数据（ρ = $(round(rho64; digits=4))，共 $ns 场雪崩）──")
        τ, lo, hi = tau_size(sizes64, L64)
        grid = exp10.(range(log10(4), log10(L64^2 / 6); length=16))
        xs, ys = Float64[], Float64[]
        for e in grid
            k = searchsortedfirst(s, e)
            p = (ns - k + 1) / ns
            (0 < p < 1) && (push!(xs, log(e)); push!(ys, log(p)))
        end
        a, b0 = logfit(xs, ys)
        x0, x1 = exp(xs[1]), exp(xs[end])

        fig = Figure(size=(760, 300))
        ax1 = Axis(fig[1, 1]; xscale=log10, yscale=log10,
            xlabel="avalanche size s (topplings)", ylabel=L"P(S \geq s)",
            title="cumulative distribution (L=64)")
        lines!(ax1, exp.(xs), exp.(ys); color=:navy, linewidth=1.3, label="simulation (L=64)")
        scatter!(ax1, exp.(xs), exp.(ys); color=:navy, markersize=5)
        lines!(ax1, [x0, x1], [exp(b0 + a*log(x0)), exp(b0 + a*log(x1))];
            color=:red, linestyle=:dash, linewidth=1.1, label="fit slope $(round(a; digits=3))")
        axislegend(ax1; position=:lb, fontsize=9)

        ax2 = Axis(fig[1, 2]; xscale=log10, yscale=log10,
            xlabel="avalanche size s", ylabel="density p(s)", title="same data, probability density")
        edges = exp10.(range(0, log10(maximum(sizes64) + 1); length=22))
        centers = sqrt.(edges[1:(end-1)] .* edges[2:end])
        counts = [count(x -> lo ≤ x < hi, sizes64) for (lo, hi) in zip(edges[1:(end-1)], edges[2:end])]
        dens = counts ./ (ns * (edges[2:end] .- edges[1:(end-1)]))
        hist!(ax2, sizes64; bins=edges, normalization=:pdf, color=(:navy, 0.55))
        ok = findall(dens .> 0)
        keep = filter(k -> k > 1, ok)                       # 首箱含 S=1 的堆积，不参与拟合
        ap, bp = logfit(log.(centers[keep]), log.(dens[keep]))
        @printf "概率密度直方图自身拟合的斜率 = %.3f（应为 −τ_size ≈ −%.3f；首箱已剔除）\n" ap τ
        lines!(ax2, [x0, x1], [exp(bp) * x0^ap, exp(bp) * x1^ap]; color=:red, linestyle=:dash, linewidth=1.1,
            label="density fit slope $(round(ap; digits=3))")
        axislegend(ax2; position=:lt, fontsize=9)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        @printf "提示：双对数下「一条直线」只是幂律的必要条件，τ_size 对拟合区间、有限尺寸截断（约 L²/2）与更新方式都敏感\n"
        return nothing
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ a9f97d32-11c3-5151-8d13-e7752603f8f2
# ╔═╡ 4558bbc7-3286-5852-ac31-68851b72970a
# ╔═╡ 39512287-8694-52ca-b1ca-c58ee9a07817
# ╔═╡ 39a78c4d-4c75-547b-bc4e-cc4f1422ea0b
# ╔═╡ 7f04ae27-6603-5c7c-a4e2-5610fd152623
# ╔═╡ 597f90eb-d090-50ce-8d7a-8829c089d67e
# ╔═╡ cd8417eb-41aa-5b61-bc3b-4fe4ad72748f
# ╔═╡ b7d27d82-edb5-52fb-ba42-21374d9c3df5
# ╔═╡ 4d790adc-2fc4-5d82-a7fa-90de151851a8
# ╔═╡ 380dc4e3-f79e-5bee-83c4-a16f6b32a3a9
# ╔═╡ ba08e0b0-5e1e-54ab-b726-1b1a0e30f22f
# ╔═╡ 3d8dbe64-c358-5bf8-bb60-7c16b611cd81
# ╔═╡ f9af8ff6-d390-52eb-a443-ef0a422f1792
# ╔═╡ 9f602fd7-b455-53dc-93c8-b05bd7de320d
# ╔═╡ e1c094f6-81e8-5e03-96fb-95c87d57af13
# ╔═╡ 578fb670-41d5-5008-a442-6f17768398f1
# ╔═╡ 144a863c-6592-5715-853b-ef6a44c1538a
# ╔═╡ 2519cf1e-c97e-53f6-86da-77f0ce58ee8d
# ╔═╡ 3b4075cc-3ea6-587d-9c39-541200eb5181
# ╔═╡ fe3bdf01-a83a-5b09-a63c-8d0e1c7ecd2b
