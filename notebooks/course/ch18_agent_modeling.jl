### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 18
#> section = 1
#> order = 18
#> title = "第 18 章 多主体建模"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ 65c2ce41-0ddc-5042-a28b-8653a970a0de
md"""
# 第 18 章 多主体建模

对应 Typst 源文件：`18-多主体建模.typ`。

代码来源：`julia/ch18/ch18_*.jl`（共 3 个脚本）。
"""

# ╔═╡ 9cef7654-76fd-5909-a88a-49ba7671df6c
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 747390d8-4bdd-5233-8ff5-1d5d4dcc5f89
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

# ╔═╡ bee3797e-b340-5975-92b2-dce7706015f5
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

# ╔═╡ f1f01063-9d9c-5f6d-88de-4c10a193a042
md"""
### `ch18_boids.jl`
"""

# ╔═╡ 965f01e6-f3fd-576a-93cb-2294d29eb49b
let
    _FIGURE_TMP_READY
    # 第 18 章「鸟群 Boids」配图（基于 Agents.jl v7，不手写主循环）。
    # 框架负责：ContinuousSpace（周期边界、按间距分格的邻居索引）、nearby_agents 的邻居查询、
    # move_agent!(agent, model, dt) 的位置推进（内含 update_vel! 钩子）、run!(; mdata) 的逐步序参量、
    # abmplot! 的主体绘制。脚本只写 Reynolds 三力本身，以及周期边界下的最短映像位移。
    # 三个模型问题：三力各向的贡献（关掉某条力看秩序是否还成立）、极化度随时间的增长、
    # 以及把转向噪声当控制参量时出现的有序—无序突变（与第 17 章的临界现象对照）。
    # 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch18/ch18_boids.jl
    # 输出：images/abm-boids.png


    SEED = 20261212
    BOX = (100.0, 100.0)
    NB = 120                   # 主体（鸟）数
    STEPS = 300
    DT = 0.5                   # 推进步长：move_agent! 按 vel·dt 前进
    WC, WA, WS = 0.9, 1.2, 1.6 # 凝聚 / 对齐 / 分离三力的权重
    RR, RSEP = 12.0, 4.0       # 感知半径与分离半径
    NAME = "abm-boids"
    FIGSIZE = (760, 430)

    @agent struct Bird(ContinuousAgent{2,Float64})
    end

    "周期边界（环面）下的最短映像位移"
    function wrapped(d, model)
        ss = spacesize(model)
        return SVector(d[1] - ss[1] * round(d[1] / ss[1]), d[2] - ss[2] * round(d[2] / ss[2]))
    end

    "Reynolds 三力：凝聚（指向邻域质心）、对齐（趋向邻域平均速度）、分离（避开过近者）"
    function boid_step!(a, model)
        R, rsep = model.R, model.rsep
        cx = cy = ax_ = ay_ = sx = sy = 0.0
        nb = 0
        nsep = 0
        for b in nearby_agents(a, model, R)
            d = wrapped(b.pos .- a.pos, model)
            dd = sqrt(d[1]^2 + d[2]^2)
            dd > R && continue       # 邻居索引是近似搜索，这里做精确剔除
            nb += 1
            cx += d[1]
            cy += d[2]
            ax_ += b.vel[1]
            ay_ += b.vel[2]
            if dd < rsep && dd > 1e-9
                sx -= d[1] / (dd * dd)
                sy -= d[2] / (dd * dd)
                nsep += 1
            end
        end
        fx = fy = 0.0
        if nb > 0
            fx += model.wc * cx / nb + model.wa * (ax_ / nb - a.vel[1])
            fy += model.wc * cy / nb + model.wa * (ay_ / nb - a.vel[2])
        end
        fx += model.ws * sx
        fy += model.ws * sy
        vx = a.vel[1] + DT * fx
        vy = a.vel[2] + DT * fy
        if model.noise > 0
            ang = (2rand(abmrng(model)) - 1) * model.noise
            co, si = cos(ang), sin(ang)
            vx, vy = co * vx - si * vy, si * vx + co * vy
        end
        v = sqrt(vx^2 + vy^2)
        if v > model.vmax
            vx, vy = vx * model.vmax / v, vy * model.vmax / v
        elseif v < model.vmin && v > 0
            vx, vy = vx * model.vmin / v, vy * model.vmin / v
        end
        a.vel = SVector(vx, vy)
        move_agent!(a, model, DT)
        return
    end

    "极化度：群体平均速度方向的一致性，P = |Σv| / Σ|v| ∈ [0,1]"
    function polarization(model)
        sx = sy = 0.0
        tot = 0.0
        for a in allagents(model)
            sx += a.vel[1]
            sy += a.vel[2]
            tot += sqrt(a.vel[1]^2 + a.vel[2]^2)
        end
        return sqrt(sx^2 + sy^2) / tot
    end

    "邻域内平均同类邻居数（用于说明秩序也改变了相互作用结构）"
    function mean_neighbours(model)
        n = 0
        for a in allagents(model)
            n += count(b -> euclidean_distance(a.pos, b.pos, model) ≤ model.R, allagents(model)) - 1
        end
        return n / nagents(model)
    end

    function initialize(; R=RR, rsep=RSEP, wc=WC, wa=WA, ws=WS, vmax=3.0, vmin=1.0,
        noise=0.0, nb::Integer=NB, seed::Integer=SEED)
        space = ContinuousSpace(BOX; periodic=true)
        props = Dict(:R => R, :rsep => rsep, :wc => wc, :wa => wa, :ws => ws,
            :vmax => vmax, :vmin => vmin, :noise => noise)
        model = StandardABM(Bird, space; (agent_step!)=boid_step!, properties=props,
            rng=Xoshiro(seed), container=Vector)
        rng = abmrng(model)
        for _ in 1:nb
            th = rand(rng) * 2π
            sp = 0.5 * (vmax + vmin)
            add_agent!(model; vel=SVector(sp * cos(th), sp * sin(th)))
        end
        return model
    end

    "把一个模型画成速度场：位置为点、速度为箭头（Agents.jl v7 的 abmplot! 不支持方向场，故自绘）"
    function birdpanel!(ax, model)
        ag = collect(allagents(model))
        arrows2d!(ax, [a.pos[1] for a in ag], [a.pos[2] for a in ag],
            [a.vel[1] for a in ag], [a.vel[2] for a in ag];
            normalize=true, lengthscale=6, shaftwidth=0.55, tiplength=3.0, tipwidth=2.2, color=:navy)
        scatter!(ax, [a.pos[1] for a in ag], [a.pos[2] for a in ag]; markersize=3, color=:navy)
        return
    end

    function main()
        book_theme!()
        println("── 鸟群（Agents.jl ContinuousSpace，$(NB) 只，周期边界 $(BOX[1])×$(BOX[2])，dt=$(DT)）──")
        println("三力权重：凝聚 wc=$(WC)，对齐 wa=$(WA)，分离 ws=$(WS)；感知半径 R=$(RR)，分离半径 $(RSEP)")
        curves = Dict{String,Vector{Float64}}()
        for (nm, kw) in (("full", NamedTuple()), ("align only", (wc=0.0, ws=0.0)),
            ("no separation", (ws=0.0,)), ("no alignment", (wa=0.0,)),
            ("no cohesion", (wc=0.0,)))
            m = initialize(; kw...)
            p0 = polarization(m)
            _, mdf = run!(m, STEPS; mdata=[polarization])
            curves[nm] = mdf.polarization
            @printf "  %-16s P: 初值 %.3f → 第50拍 %.3f → 第100拍 %.3f → 终值 %.3f\n" nm p0 mdf.polarization[51] mdf.polarization[101] mdf.polarization[end]
        end
        println("── 噪声扫描（其余参数同上，各 3 个种子取均值）──")
        noises = Float64[]
        poss = Float64[]
        for η in (0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.6, 0.9, 1.5, 3.0)
            ps = Float64[]
            for rep in 1:3
                mm = initialize(noise=η, seed=SEED + 13rep)
                run!(mm, STEPS; mdata=[polarization])
                push!(ps, polarization(mm))
            end
            push!(noises, η)
            push!(poss, mean(ps))
            @printf "  η=%.2f → P = %.3f（三个种子 %.3f / %.3f / %.3f）\n" η mean(ps) ps[1] ps[2] ps[3]
        end
        m0 = initialize()
        @printf "  初值：邻域内平均邻居数 = %.2f（稀薄气体预期 N*pi*R^2/面积 = %.2f）\n" mean_neighbours(m0) NB * π * RR^2 / (BOX[1] * BOX[2])
        run!(m0, STEPS; mdata=[polarization, mean_neighbours])
        @printf "  终态：P = %.3f，邻域内平均邻居数 = %.2f\n" polarization(m0) mean_neighbours(m0)

        m1 = initialize()
        fig = Figure(size=FIGSIZE)
        ax1 = Axis(fig[1:2, 1]; title="t = 0", aspect=AxisAspect(1), xlabel="x", ylabel="y")
        xlims!(ax1, 0, BOX[1])
        ylims!(ax1, 0, BOX[2])
        birdpanel!(ax1, m1)
        ax2 = Axis(fig[1:2, 2]; title="t = $(STEPS)", aspect=AxisAspect(1), xlabel="x", ylabel="y")
        xlims!(ax2, 0, BOX[1])
        ylims!(ax2, 0, BOX[2])
        run!(m1, STEPS; mdata=[polarization])
        birdpanel!(ax2, m1)
        ax3 = Axis(fig[1, 3]; title="polarization vs time", xlabel="step", ylabel=L"P")
        for nm in ("full", "align only", "no alignment")   # 只画决定性的三条，其余数值见打印
            c = curves[nm]
            lines!(ax3, eachindex(c) .- 1, c; label=nm, linewidth=1.3)
        end
        axislegend(ax3; position=:lt, labelsize=8, patchcolor=(colorant"#ffffff", 0.9))
        ylims!(ax3, 0, 1.55)
        ax4 = Axis(fig[2, 3]; title="noise scan", xlabel=L"\eta", ylabel=L"P")
        lines!(ax4, noises, poss; linewidth=1.4)
        scatter!(ax4, noises, poss; markersize=7, color=:black)
        ylims!(ax4, 0, 1.02)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        println("提示：三条力里真正产生秩序的是「对齐」；关掉对齐后凝聚与分离只会把群体挤成一团而不产生统一方向")
        return nothing
    end

    _show_result(main())
end

# ╔═╡ 2905d008-ed63-5a7b-b486-7f9442e9b1ab
md"""
### `ch18_schelling.jl`
"""

# ╔═╡ 1a215c23-0381-51ef-b97a-3e46fef6909f
let
    _FIGURE_TMP_READY
    # 第 18 章「谢林分离模型」配图（基于 Agents.jl v7，不手写主循环）。
    # 框架负责：格点空间 GridSpaceSingle（一格至多一主体、非周期、metric=:chebyshev 时
    # r=1 的邻域恰为 Moore 八邻居）、主体容器与 id、随机调度 Schedulers.Randomly()、
    # 随机空位迁移 move_agent_single!、邻居查询 nearby_agents、逐步数据导出 run!(; mdata, adata)。
    # 脚本只写属于模型本身的两件事：满意度判据（agent_step!）与事后统计量。
    # 把 metric 换成 :manhattan，r=1 的邻域自动退化为 von Neumann 四邻居，用作「邻域即模型」对照。
    # 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch18/ch18_schelling.jl
    # 输出：images/abm-schelling.png


    SEED = 20261212
    GRID = (50, 50)            # 城市：2500 格即 2500 栋房子
    NAG = 2250                 # 主体数 → 空房比例恰为 10%
    MAXSTEPS = 400             # 未收敛时的步数上限
    NAME = "abm-schelling"
    FIGSIZE = (760, 430)

    # 主体继承 GridAgent{2}（自带 id 与 pos），只加两个模型字段：情绪与群体
    @agent struct House(GridAgent{2})
        mood::Bool = false           # 是否满意；初始一律设不满意
        group::Int                   # 群体标签 1 / 2
    end

    "谢林规则：邻域内同类数 ≥ min_to_be_happy 则满意，否则搬到随机空房并记一次搬迁"
    function schelling_step!(a, model)
        same = 0
        for b in nearby_agents(a, model)
            a.group == b.group && (same += 1)
        end
        if same ≥ model.min_to_be_happy
            a.mood = true
        else
            a.mood = false
            move_agent_single!(a, model)
            model.moves += 1
        end
        return
    end

    function initialize(; min_to_be_happy::Integer=3, grid=GRID, nagents::Integer=NAG,
        seed::Integer=SEED, metric::Symbol=:chebyshev)
        space = GridSpaceSingle(grid; periodic=false, metric)
        model = StandardABM(House, space;
            (agent_step!)=schelling_step!,
            properties=Dict(:min_to_be_happy => min_to_be_happy, :moves => 0),
            rng=Xoshiro(seed), container=Vector,
            scheduler=Schedulers.Randomly())
        # 群体标签用带种子的独立随机流打乱：若直接用全局随机流，四个 m 的初始城市会互不相同，
        # 阈值扫描就不再是控制变量实验（此处曾踩过一次，h0 在 0.500–0.509 之间无规律漂移）。
        groups = shuffle!(Xoshiro(seed + 1),
            vcat(fill(1, div(nagents, 2)), fill(2, nagents - div(nagents, 2))))
        for g in groups
            add_agent_single!(model; mood=false, group=g)
        end
        return model
    end

    "同质度 h：每个主体的「同类邻居 / 全部邻居」比例的均值（邻居一律由框架查询）"
    function homophily(model)
        tot = 0.0
        cnt = 0
        for a in allagents(model)
            same = 0
            nb = 0
            for b in nearby_agents(a, model)
                nb += 1
                b.group == a.group && (same += 1)
            end
            nb > 0 && (tot += same / nb; cnt += 1)
        end
        return tot / cnt
    end

    happyfrac(model) = count(a -> a.mood, allagents(model)) / nagents(model)

    "把主体投到矩阵上（0 空房，1/2 两类群体），供画快照与统计群落"
    function togrid(model, grid=GRID)
        g = zeros(Int, grid)
        for a in allagents(model)
            g[a.pos...] = a.group
        end
        return g
    end

    "同类 4 连通块的个数与最大块占比（事后分析，不属于动力学）"
    function clusters(g::AbstractMatrix{Int})
        n1, n2 = size(g)
        seen = falses(n1, n2)
        ncl = 0
        biggest = 0
        for i in 1:n1, j in 1:n2
            (g[i, j] == 0 || seen[i, j]) && continue
            ncl += 1
            sz = 0
            stack = Tuple{Int,Int}[(i, j)]
            seen[i, j] = true
            while !isempty(stack)
                (a, b) = pop!(stack)
                sz += 1
                for (da, db) in ((-1, 0), (1, 0), (0, -1), (0, 1))
                    ii, jj = a + da, b + db
                    (1 ≤ ii ≤ n1 && 1 ≤ jj ≤ n2 && !seen[ii, jj] && g[ii, jj] == g[i, j]) || continue
                    seen[ii, jj] = true
                    push!(stack, (ii, jj))
                end
            end
            biggest = max(biggest, sz)
        end
        return ncl, biggest / count(!=(0), g)
    end

    "跑到无人满意者为止（或触及上限），返回模型、每步同质度、每步满意人数、实际步数"
    function evolve(model)
        done(m, t) = happyfrac(m) ≥ 1.0 || t ≥ MAXSTEPS
        adf, mdf = run!(model, done; adata=[(:mood, sum)], mdata=[homophily, happyfrac],
            when=1, init=true)
        return model, mdf.homophily, adf.sum_mood, abmtime(model)
    end

    function main()
        book_theme!()
        println("── 谢林分离模型（Agents.jl 版）──")
        println("城市 $(GRID[1])×$(GRID[2])，主体 $(NAG)（空房 10%），非周期边界，邻域 = GridSpaceSingle(metric=:chebyshev, r=1) 即 Moore")
        curves = Dict{Int,Vector{Float64}}()
        nsteps = Dict{Int,Int}()
        for m in 1:4
            mod = initialize(min_to_be_happy=m)
            h0 = homophily(mod)
            mod, hv, happy, nt = evolve(mod)
            cl = clusters(togrid(mod))
            curves[m] = hv
            nsteps[m] = nt
            @printf "  min_to_be_happy=%d（个体只要求 %.0f%% 的邻居同类）：h %.4f → %.4f，%d 步收敛（数据 %d 行），累计搬迁 %d 次\n" m 100m/8 h0 hv[end] nt length(hv) mod.moves
            @printf "      群落数 %d，最大群落占 %.3f；最后一步满意者 %d / %d\n" cl[1] cl[2] happy[end] NAG
        end
        println("── 只换邻域距离：metric=:manhattan（r=1 即 von Neumann 四邻居，其余全同）──")
        mcurves = Dict{Int,Vector{Float64}}()
        for m in (1, 2)
            mod = initialize(min_to_be_happy=m; metric=:manhattan)
            h0 = homophily(mod)
            mod, hv, happy, nt = evolve(mod)
            mcurves[m] = hv
            @printf "  m=%d（四邻居，个体要求 %.0f%%）：h %.4f → %.4f，%d 步%s，累计搬迁 %d 次\n" m 100m/4 h0 hv[end] nt (nt ≥ MAXSTEPS ? "未收敛（触上限）" : "收敛") mod.moves
        end
        println("── 收敛最后几步（m=3）：每步都重算全体情绪，满意者单调上升到满 ──")
        mod3 = initialize(min_to_be_happy=3)
        _, hv3, happy3, _ = evolve(mod3)
        for k in max(firstindex(happy3), lastindex(happy3)-5):lastindex(happy3)
            @printf "  第 %3d 步：满意 %5d / %d，h = %.4f\n" k-1 happy3[k] NAG hv3[k]
        end

        fig = Figure(size=FIGSIZE)
        cmap = [colorant"#f2f2f2", colorant"#c0392b", colorant"#2471a3"]
        mod = initialize(min_to_be_happy=4)
        g0 = togrid(mod)
        ax = Axis(fig[1:2, 1]; title="initial state", aspect=AxisAspect(1), xticks=[], yticks=[])
        heatmap!(ax, float.(g0); colormap=cmap, colorrange=(0.0, 2.0), interpolate=false)
        evolve(mod)
        ax2 = Axis(fig[1:2, 2]; title="converged (m = 4)", aspect=AxisAspect(1), xticks=[], yticks=[])
        heatmap!(ax2, float.(togrid(mod)); colormap=cmap, colorrange=(0.0, 2.0), interpolate=false)
        ax3 = Axis(fig[1, 3]; title="homophily vs steps", xlabel="steps", ylabel=L"h")
        for m in 1:4
            n = length(curves[m])
            pl = lines!(ax3, 0:(n-1), curves[m]; label="m = $m", linewidth=1.3)
            n < MAXSTEPS && lines!(ax3, (n-1):MAXSTEPS, fill(curves[m][end], MAXSTEPS-n+2);
                linewidth=0.9, linestyle=:dot, color=pl.color[])
        end
        axislegend(ax3; position=:rb, labelsize=8, patchcolor=(colorant"#ffffff", 0.9))
        ylims!(ax3, 0.32, 1.0)
        ax4 = Axis(fig[2, 3]; title="manhattan metric (4 neighbors)", xlabel="steps",
            ylabel=L"h")
        for m in (1, 2)
            n = length(mcurves[m])
            pl = lines!(ax4, 0:(n-1), mcurves[m]; label="m = $m", linewidth=1.3)
            n < MAXSTEPS && lines!(ax4, (n-1):MAXSTEPS, fill(mcurves[m][end], MAXSTEPS-n+2);
                linewidth=0.9, linestyle=:dot, color=pl.color[])
        end
        axislegend(ax4; position=:rb, labelsize=8, patchcolor=(colorant"#ffffff", 0.9))
        ylims!(ax4, 0.32, 1.0)

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        println("提示：一步 = 全体主体各被随机顺序激活一次；这与元胞自动机的同步拍不同——调度轮是同步的，逐主体的搬家与随机空位选取是异步的")
        return nothing
    end

    _show_result(main())
end

# ╔═╡ 6cebd3b8-9593-5e93-98a6-ce46d71825b6
md"""
### `ch18_sugarscape.jl`
"""

# ╔═╡ 56e55b11-be94-5bc8-9574-be8e1ae6b7b1
let
    _FIGURE_TMP_READY
    # 第 18 章「糖域 SugarScape」配图（基于 Agents.jl v7 重写，不手写主循环）。
    # 框架负责：GridSpaceSingle 的一格一主体约束与占位查询、move_agent! 的迁移登记、
    # remove_agent!/add_agent_single! 的生死与补员、Schedulers.Randomly() 的随机作用顺序、
    # run!(; mdata) 的逐步人口轨迹。脚本只写糖域自己的规则：罗盘四向视野搜索、收获、代谢、再生。
    # 资源场（容量与含糖量两个矩阵）作为模型属性挂在 model 上，因此模型状态完整保存在模型内。
    # 三条实测线：能量收支与种群平台、洛伦兹曲线与基尼系数、财富互补分布对帕累托参考线的偏离。
    # 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch18/ch18_sugarscape.jl
    # 输出：images/abm-sugarscape.png


    SEED = 20261212
    GRID = (50, 50)
    N0 = 400                   # 初始与目标主体数（有寿命版靠补员维持）
    SRC = ((13, 13), (37, 37)) # 两个糖源中心
    RAD = 4                    # 切比雪夫半径；中心容量 5，同心环 4,3,2,1
    CAP0 = 5
    REGEN = 1
    STEPS = 500
    NAME = "abm-sugarscape"
    FIGSIZE = (760, 430)
    ALPHA8020 = log(5) / log(4)   # 让"最富 20% 占 80%"恰好成立的帕累托指数

    "糖地图容量场：两处糖源取并集，重叠处取较大值"
    function capacity(grid=GRID, sources=SRC, radius=RAD, cap0=CAP0)
        cap = zeros(Int, grid)
        for (si, sj) in sources
            for di in (-radius):radius, dj in (-radius):radius
                d = max(abs(di), abs(dj))
                ii, jj = si + di, sj + dj
                (1 ≤ ii ≤ grid[1] && 1 ≤ jj ≤ grid[2]) || continue
                cap[ii, jj] = max(cap[ii, jj], cap0 - d)
            end
        end
        return cap
    end

    @agent struct Forager(GridAgent{2})
        sugar::Int                   # 随身存糖，即财富
        metab::Int                   # 每步代谢消耗
        vision::Int                  # 罗盘四向各能看几格
        age::Int = 0
        life::Int = typemax(Int)     # 无寿命版设为无穷
    end

    "占位查询交给框架：GridSpaceSingle 用专用的 id_in_position，空格返回 0"
    isfree(pos, model) = id_in_position(pos, model) == 0

    """
    主体一步：沿罗盘四向各望向最多 vision 格，挑含糖最多且无人占用的格子
    （并列取更近，再并列随机）；走过去收干该格，再扣掉代谢；糖为负即饿死。
    """
    function forager_step!(a, model)
        smap = model.sugar
        best_s, best_d, cand = 0, 0, Tuple{Int,Int}[]
        for (di, dj) in ((-1, 0), (1, 0), (0, -1), (0, 1))
            for k in 1:a.vision
                pos = (a.pos[1] + k * di, a.pos[2] + k * dj)
                all(i -> 1 ≤ pos[i] ≤ GRID[i], 1:2) || break
                smap[pos...] <= 0 && continue
                isfree(pos, model) || continue
                v = smap[pos...]
                if v > best_s
                    best_s, best_d, cand = v, k, [pos]
                elseif v == best_s
                    if k < best_d
                        best_d, cand = k, [pos]
                    elseif k == best_d
                        push!(cand, pos)
                    end
                end
            end
        end
        if best_s > 0
            tgt = cand[rand(abmrng(model), eachindex(cand))]
            move_agent!(a, tgt, model)
            a.sugar += smap[tgt...]
            smap[tgt...] = 0
        end
        a.sugar -= a.metab
        a.age += 1
        if a.sugar < 0
            model.starve += 1
            remove_agent!(a, model)
        elseif a.age > a.life
            model.oldage += 1
            remove_agent!(a, model)
        end
        return
    end

    "模型一步：全场糖再生（受容量上限约束），有寿命版再把人口补回 N0"
    function sugar_step!(model)
        smap, cap = model.sugar, model.cap
        @inbounds for idx in eachindex(smap)
            smap[idx] = min(cap[idx], smap[idx] + model.regen)
        end
        if model.lifespan
            rng = abmrng(model)
            tries = 0
            while nagents(model) < model.n0 && tries < 200 * model.n0
                tries += 1
                add_agent_single!(model; sugar=rand(rng, 5:25), metab=rand(rng, model.metab),
                    vision=rand(rng, 1:6), age=0, life=rand(rng, 60:100))
            end
        end
        return
    end

    function initialize(; lifespan::Bool=true, metab=1:4, seed::Integer=SEED,
        grid=GRID, n0::Integer=N0, cap0=capacity())
        space = GridSpaceSingle(grid; periodic=false, metric=:chebyshev)
        props = Dict(:cap => cap0, :sugar => copy(cap0), :regen => REGEN,
            :lifespan => lifespan, :metab => metab, :n0 => n0,
            :starve => 0, :oldage => 0)
        model = StandardABM(Forager, space;
            (agent_step!)=forager_step!, (model_step!)=sugar_step!,
            properties=props, rng=Xoshiro(seed), scheduler=Schedulers.Randomly())
        rng = abmrng(model)
        for _ in 1:n0
            add_agent_single!(model; sugar=rand(rng, 5:25), metab=rand(rng, metab),
                vision=rand(rng, 1:6), age=0,
                life=lifespan ? rand(rng, 60:100) : typemax(Int))
        end
        return model
    end

    function gini(x::Vector{<:Real})
        s = sort(float.(x))
        n = length(s)
        return 1 - 2 * sum(cumsum(s)) / (n * sum(s))
    end

    "洛伦兹曲线：横轴按财富升序累积的人口比例，纵轴为累积财富比例"
    function lorenz(x::Vector{<:Real})
        s = sort(float.(x))
        return collect(eachindex(s)) ./ length(s), cumsum(s) / sum(s)
    end

    safemean(itr) = isempty(itr) ? NaN : mean(itr)

    "同一 α、同一规模重复抽样，看 80-20 份额这个统计量本身抖动多大"
    function pareto_check(alpha::Float64, m::Int, seed::Integer)
        rng = Xoshiro(seed)
        x = (1 .- rand(rng, m)) .^ (-1 / alpha)
        s = sort(x)
        k = ceil(Int, 0.2m)
        return sum(s[(end-k+1):end]) / sum(s), mean(x), median(x), count(>(mean(x)), x) / m
    end

    function main()
        book_theme!()
        cap = capacity()
        supply = sum(cap)
        println("── 糖地图（$(GRID[1])×$(GRID[2])，两处糖源，切比雪夫半径 $(RAD)，中心容量 $(CAP0)）──")
        @printf "  有糖格 %d 个；若每拍每格再生 %d 单位，全图每拍最多产出 %d 单位糖\n" count(>(0), cap) REGEN supply
        println("  采集侧的硬约束是动作数：主体每拍只移动一格、只清空一格，单格含糖至多 $(CAP0)，")
        println("  故代谢 3、4 者迟早饿死；但按总糖量算出的种群上限 $(round(Int, supply/2.5)) 并没有达到——见下")
        println("── 帕累托恒等式：80-20 ⟺ α = ln5/ln4 ──")
        @printf "  α = %.6f，理论份额 0.2^((α-1)/α) = %.6f\n" ALPHA8020 0.2^((ALPHA8020 - 1) / ALPHA8020)
        shs = Float64[]
        for r in 1:20
            s, = pareto_check(ALPHA8020, 200_000, SEED + 7r)
            push!(shs, s)
        end
        sh, mu, md, abv = pareto_check(ALPHA8020, 200_000, SEED)
        @printf "  单次抽样（20 万）：最富 20%% 占 %.4f，均值 %.2f，中位数 %.2f，高于均值者仅占 %.3f\n" sh mu md abv
        @printf "  20 次重复：份额最小 %.4f，最大 %.4f，跨度 %.4f——α∈(1,2) 时这个统计量本身就不稳\n" minimum(shs) maximum(shs) maximum(shs) - minimum(shs)
        sh3 = [pareto_check(3.0, 200_000, SEED + 7r)[1] for r in 1:20]
        @printf "  对照：α=3（均值与方差都有限）重复 20 次的跨度 = %.4f\n" maximum(sh3) - minimum(sh3)

        println("── 无寿命版：种群自行衰减（代谢 1–4，均值 2.5）──")
        m1 = initialize(lifespan=false)
        _, mdf1 = run!(m1, STEPS; mdata=[nagents])
        p1 = mdf1.nagents
        @printf "  轨迹：t=100 %d → 200 %d → 300 %d → 400 %d → 500 %d；后 100 拍均值 %.1f\n" p1[101] p1[201] p1[301] p1[401] p1[501] mean(p1[402:501])
        @printf "  累计饿死 %d，模型内剩余 %d\n" m1.starve nagents(m1)
        println("  存活者的代谢分布（检验「只有代谢 1 才活得下去」）：")
        for k in 1:4
            @printf "    metab=%d：%d 人\n" k count(a -> a.metab == k, allagents(m1))
        end
        @printf "  末态糖库存 %d / 全图容量 %d：即 %.0f%% 的糖根本没被吃掉，瓶颈不是总糖量而是可达性与竞争\n" sum(m1.sugar) supply 100sum(m1.sugar) / supply
        println("── 无寿命版对照：代谢只取 1–2（均值 1.5），其余全同 ──")
        m2 = initialize(lifespan=false; metab=1:2)
        _, mdf2 = run!(m2, STEPS; mdata=[nagents])
        p2 = mdf2.nagents
        @printf "  轨迹：t=100 %d → 300 %d → 500 %d\n" p2[101] p2[301] p2[501]
        println("  存活者的代谢分布：")
        for k in 1:2
            @printf "    metab=%d：%d 人\n" k count(a -> a.metab == k, allagents(m2))
        end
        println("── 有寿命版：60–100 岁 + 新生儿补员（总人口钉在 $(N0)）──")
        m3 = initialize(lifespan=true)
        _, mdf3 = run!(m3, STEPS; mdata=[nagents])
        w3 = Float64[a.sugar for a in allagents(m3)]
        @printf "  末拍人口 %d；累计饿死 %d，老死 %d，即 %.1f%% 的死因是饥饿而非寿终（平均寿命约 %.0f 拍，远低于设定的 60–100）\n" mdf3.nagents[end] m3.starve m3.oldage 100m3.starve / (m3.starve + m3.oldage) N0 * STEPS / (m3.starve + m3.oldage)
        @printf "  财富：均值 %.1f，中位数 %.1f，最大 %d，基尼系数 %.3f\n" mean(w3) median(w3) maximum(w3) gini(w3)
        k20 = ceil(Int, 0.2length(w3))
        s3 = sort(w3, rev=true)
        @printf "  最富 20%%（前 %d 人）占有财富 %.1f%%（帕累托法则宣称 80%%）\n" k20 100sum(s3[1:k20]) / sum(w3)
        print("  按视力的平均财富：")
        for v in 1:6
            @printf "v=%d:%.1f  " v safemean(Float64[a.sugar for a in allagents(m3) if a.vision == v])
        end
        println()

        fig = Figure(size=FIGSIZE)
        ax1 = Axis(fig[1:2, 1]; title="sugar map + agents", aspect=AxisAspect(1),
            xlabel="j", ylabel="i")
        heatmap!(ax1, float.(m3.cap); colormap=:YlOrBr, colorrange=(0.0, 5.0),
            interpolate=false)
        scatter!(ax1, [a.pos[2] for a in allagents(m3)], [a.pos[1] for a in allagents(m3)];
            color=:black, markersize=2.2)
        ax2 = Axis(fig[1, 2]; title="population (no lifespan)", xlabel="step", ylabel=L"N",
            xscale=log10)
        lines!(ax2, 1:STEPS, p1[2:end]; label="metabolism 1-4", linewidth=1.4)
        lines!(ax2, 1:STEPS, p2[2:end]; label="metabolism 1-2", linewidth=1.4)
        axislegend(ax2; position=:rb, labelsize=8, patchcolor=(colorant"#ffffff", 0.9))
        ax3 = Axis(fig[1, 3]; title="Lorenz curve (Gini = $(round(gini(w3), digits=3)))",
            xlabel="cumulative population", ylabel="cumulative wealth")
        lp, lc = lorenz(w3)
        lines!(ax3, [0.0; lp], [0.0; lc]; color=:black, linewidth=1.6)
        lines!(ax3, [0, 1], [0, 1]; linestyle=:dash, color=:grey, linewidth=1.2)
        scatter!(ax3, [0.8, 1.0], [sum(s3[1:k20]) / sum(w3), 1.0]; color=:crimson, markersize=6)
        text!(ax3, 0.42, 0.16; text="top 20% hold $(round(100sum(s3[1:k20])/sum(w3), digits=1))%",
            fontsize=9, color=:crimson)
        text!(ax3, 0.60, 0.66; text="equality", fontsize=8, color=:grey, rotation=0.8)
        ax4 = Axis(fig[2, 2:3]; title="wealth tail vs Pareto slope", xscale=log10, yscale=log10,
            xlabel=L"x", ylabel=L"P(X \geq x)")
        xs = unique(sort(w3))
        ccdf = [count(>=(x), w3) / length(w3) for x in xs]
        keep = findall(y -> y > 0, ccdf)
        scatter!(ax4, xs[keep], ccdf[keep]; color=:steelblue, markersize=3.5)
        xref = exp.(range(log(2); length=60, stop=log(maximum(w3) + 1)))
        lines!(ax4, xref, [min(1.0, (2 / x)^ALPHA8020) for x in xref];
            color=:crimson, linewidth=1.4, label="pareto alpha = log_4 5")
        axislegend(ax4; position=:rt, labelsize=8, patchcolor=(colorant"#ffffff", 0.9))

        out = Dynamics.save(fig, NAME)
        println("图已保存：", out)
        println("提示：糖域确实造出了不平等（洛伦兹曲线明显偏离对角线），但财富上界受糖源再生钳制，尾部接不上幂律——这两件事应当分开说")
        return nothing
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ 65c2ce41-0ddc-5042-a28b-8653a970a0de
# ╔═╡ 9cef7654-76fd-5909-a88a-49ba7671df6c
# ╔═╡ 747390d8-4bdd-5233-8ff5-1d5d4dcc5f89
# ╔═╡ bee3797e-b340-5975-92b2-dce7706015f5
# ╔═╡ f1f01063-9d9c-5f6d-88de-4c10a193a042
# ╔═╡ 965f01e6-f3fd-576a-93cb-2294d29eb49b
# ╔═╡ 2905d008-ed63-5a7b-b486-7f9442e9b1ab
# ╔═╡ 1a215c23-0381-51ef-b97a-3e46fef6909f
# ╔═╡ 6cebd3b8-9593-5e93-98a6-ce46d71825b6
# ╔═╡ 56e55b11-be94-5bc8-9574-be8e1ae6b7b1
