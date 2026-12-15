# 元胞自动机：对 CellularAutomata.jl 的薄封装
#
# 演化核（规则表、单步更新、边界条件、邻域形状）一律由 CellularAutomata.jl 提供，
# 本文件只做三件事：统一本书脚本的输出形状、给出 Wolfram 编号的便捷入口、
# 补一个正文 §Langton 蚂蚁与 Λ 法则 需要的查表统计量。
#
# 包内约定（与 `maps.jl` 一致）：状态取 0/1（1 为活）；一维 `ca_evolve` 返回
# `n × t` 矩阵（`M[i, j]` 为第 `i` 格在第 `j` 步的状态），二维规则返回
# `rows × cols × t`，时间恒在最后一维。注意 `CellularAutomata.CellularAutomaton`
# 把时间放在第一维，本书不采用该形状，以免与 `image!` 的 `[x, y]` 约定打架。

using CellularAutomata

# 导出表集中在 `Dynamics.jl` 的 ca 分节：规则、边界与邻域原语直接透出，
# 脚本统一 `using Dynamics` 即可取用。

"""
    ca_evolve(rule, init, t; kwargs...)

演化 `t` 步（含初态），返回时间在最末维的历史数组。`kwargs...` 透传给
`CellularAutomata.rollout`，可用 `boundary`（默认 `Periodic()`）与
`scheme`（默认 `Synchronous()`，或 `Stochastic(rate)` 配 `rng`）。
"""
function ca_evolve(rule::AbstractCellularAutomatonRule, init::AbstractArray, t::Integer;
    kwargs...)
    t >= 1 || throw(ArgumentError("演化步数须为正，收到 $t"))
    return rollout(rule, init, t - 1; save=true, kwargs...)
end

"""
    ca_evolve(rule::Integer, init, t; states=2, radius=1, kwargs...)

按 Wolfram 编号一步构造初等规则并演化，等价于
`ca_evolve(DCA(rule; states, radius), init, t; kwargs...)`。
"""
function ca_evolve(rule::Integer, init::AbstractArray, t::Integer; states::Int=2,
    radius=1, kwargs...)
    return ca_evolve(DCA(rule; states, radius), init, t; kwargs...)
end

"""
    ca_seed(rule, n, t; x0=nothing, states=2, radius=1, kwargs...)

单粒初态（第 `x0` 格为 1，余为 0，`x0` 缺省取正中）的时空历史，
用于展示规则的自相似生长轮廓。
"""
function ca_seed(rule, n::Integer, t::Integer; x0::Union{Integer,Nothing}=nothing,
    kwargs...)
    init = zeros(Int, n)
    init[x0 === nothing ? div(n, 2) + 1 : Int(x0)] = 1
    return ca_evolve(rule, init, t; kwargs...)
end

"""
    ca_lambda(rule::Integer; states=2, radius=1)

Langton 的 Λ 参数（正文用大写 Λ，函数名保留 `lambda`）：查表中不返回背景态（0）
的比例，即 `Λ = 1 - n_q / s^n`。取值越大，规则越倾向产生活细胞、构形越混沌。
"""
function ca_lambda(rule::Integer; states::Int=2, radius=1)
    tab = rule_lookup_table(DCA(rule; states, radius))
    return count(!iszero, tab) / length(tab)
end
