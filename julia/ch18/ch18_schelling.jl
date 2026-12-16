# 第 18 章「谢林分离模型」配图（基于 Agents.jl v7，不手写主循环）。
# 框架负责：格点空间 GridSpaceSingle（一格至多一主体、非周期、metric=:chebyshev 时
# r=1 的邻域恰为 Moore 八邻居）、主体容器与 id、随机调度 Schedulers.Randomly()、
# 随机空位迁移 move_agent_single!、邻居查询 nearby_agents、逐步数据导出 run!(; mdata, adata)。
# 脚本只写属于模型本身的两件事：满意度判据（agent_step!）与事后统计量。
# 把 metric 换成 :manhattan，r=1 的邻域自动退化为 von Neumann 四邻居，用作「邻域即模型」对照。
# 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch18/ch18_schelling.jl
# 输出：images/abm-schelling.png

using Agents
using CairoMakie
using Dynamics
using Random
using Printf
using Statistics

const SEED = 20261212
const GRID = (50, 50)            # 城市：2500 格即 2500 栋房子
const NAG = 2250                 # 主体数 → 空房比例恰为 10%
const MAXSTEPS = 400             # 未收敛时的步数上限
const NAME = "abm-schelling"
const FIGSIZE = (760, 430)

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
    ax1, ax2 = axes(g)
    seen = falses(size(g))
    ncl = 0
    biggest = 0
    for i in ax1, j in ax2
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
                (ii in ax1 && jj in ax2 && !seen[ii, jj] && g[ii, jj] == g[i, j]) || continue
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
    for k in max(firstindex(happy3), lastindex(happy3) - 5):lastindex(happy3)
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

main()
