using Test
using Dynamics
using CairoMakie
using DynamicPolynomials
using LinearAlgebra
using Random

include("contract.jl")

# 契约基线覆盖边界：baselines/*.jl 固化的是「包 API 的确定性数值」。
# ch05 的分岔阈值依赖 BifurcationKit 迭代延拓、ch16 是脚本内随机数积分，
# 二者无确定性的包 API 数值可固化；ch15 无对应章节脚本。它们的包 API
# （分岔右端、根计数、离散映射、延迟方程）已在 ch04/ch12 基线中覆盖。


# 分主题测试：各文件在 Main 作用域 include，共享 using 与 contract.jl 宏。
include("basics.jl")
include("contracts.jl")
include("api.jl")
include("ca.jl")
include("repro.jl")
include("coverage.jl")
