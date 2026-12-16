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

using Printf

const DIRS = ((1, 0), (0, 1), (-1, 0), (0, -1))   # 右、上、左、下
const STEPS = 500_000
const PERIOD = 104

"""单遍模拟：返回长度 STEPS 的 (x, y, 朝向) 序列，以及末态黑格数。"""
function run_ant(steps::Int)
    x = y = 0
    d = 1
    black = Set{Tuple{Int, Int}}()
    states = Vector{Tuple{Int, Int, Int}}(undef, steps)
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
function longest_highway(states::Vector, p::Int; t0min::Int = 3_000)
    v = (0, 0)
    run = 0
    seg_t0 = 0
    best = (0, 0, (0, 0))
    for t in t0min:(lastindex(states) - p)
        a = states[t]
        b = states[t + p]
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

main()
