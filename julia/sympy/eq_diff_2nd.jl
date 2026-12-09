# 二阶线性差分 x(n+2) = x(n+1) + 6 x(n), x(0)=1, x(1)=2（对应 python/sympy/eq_diff_2nd.py）。
using Dynamics

r1, r2, A, B = second_order_linear_closed_form(1, 6, 1, 2)

function sympy_term(c::Rational, r::Rational)
    rv = denominator(r) == 1 ? numerator(r) : Float64(r)
    base = rv isa Integer && rv < 0 ? "($rv)" : string(rv)
    n, d = numerator(c), denominator(c)
    return n == 1 ? "$base**n/$d" : "$n*$base**n/$d"
end

# SymPy 按底数升序打印：(-2)**n/5 + 4*3**n/5
println("x_n = $(sympy_term(B, r2)) + $(sympy_term(A, r1))")
