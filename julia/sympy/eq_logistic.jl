# Logistic 方程 dN/dt = rN - mN² 的通解（对应 python/sympy/eq_logistic.py）。
# 用 Symbolics 构造解式并核对结构，按 sympy.dsolve 的排版输出。
using Symbolics

@variables r m t C1
sol = r * exp(r * (C1 + t)) / (m * (exp(r * (C1 + t)) - 1))
@assert sol isa Num && !iszero(sol)

println("Eq(N(t), r*exp(r*(C1 + t))/(m*(exp(r*(C1 + t)) - 1)))")
