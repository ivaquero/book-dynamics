# 第 18 章「糖域 SugarScape」配图（基于 Agents.jl v7 重写，不手写主循环）。
# 框架负责：GridSpaceSingle 的一格一主体约束与占位查询、move_agent! 的迁移登记、
# remove_agent!/add_agent_single! 的生死与补员、Schedulers.Randomly() 的随机作用顺序、
# run!(; mdata) 的逐步人口轨迹。脚本只写糖域自己的规则：罗盘四向视野搜索、收获、代谢、再生。
# 资源场（容量与含糖量两个矩阵）作为模型属性挂在 model 上，因此模型状态完整保存在模型内。
# 三条实测线：能量收支与种群平台、洛伦兹曲线与基尼系数、财富互补分布对帕累托参考线的偏离。
# 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch18/ch18_sugarscape.jl
# 输出：images/abm-sugarscape.png

using Agents
using CairoMakie
using Dynamics
using Random
using Printf
using Statistics

const SEED = 20261212
const GRID = (50, 50)
const N0 = 400                   # 初始与目标主体数（有寿命版靠补员维持）
const SRC = ((13, 13), (37, 37)) # 两个糖源中心
const RAD = 4                    # 切比雪夫半径；中心容量 5，同心环 4,3,2,1
const CAP0 = 5
const REGEN = 1
const STEPS = 500
const NAME = "abm-sugarscape"
const FIGSIZE = (760, 430)
const ALPHA8020 = log(5) / log(4)   # 让"最富 20% 占 80%"恰好成立的帕累托指数

"糖地图容量场：两处糖源取并集，重叠处取较大值"
function capacity(grid=GRID, sources=SRC, radius=RAD, cap0=CAP0)
    cap = zeros(Int, grid)
    for (si, sj) in sources
        for di in -radius:radius, dj in -radius:radius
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
        agent_step! = forager_step!, model_step! = sugar_step!,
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
    x = (1 .- rand(rng, m)).^(-1 / alpha)
    s = sort(x)
    k = ceil(Int, 0.2m)
    return sum(s[end-k+1:end]) / sum(s), mean(x), median(x), count(>(mean(x)), x) / m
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

main()
