# 符号计算工具
# Symbolics.jl 负责表达式与符号代入；DynamicPolynomials.jl + Groebner.jl 负责理想运算。
using Symbolics: Num, @variables, expand, substitute
using DynamicPolynomials
using Groebner

# ---------------------------------------------------------------------------
# 差分方程闭式解
# ---------------------------------------------------------------------------

"""一阶线性差分 `x(n+1) = a x(n)` 的闭式 `x(n) = x0*a^n`（返回系数与公比）。"""
first_order_difference(a, x0) = (x0, a)

"""二阶线性差分 `x(n+2) = a x(n+1) + b x(n)` 的闭式系数。

返回 `(r1, r2, A, B)`，使 `x(n) = A*r1^n + B*r2^n`。判别式为完全平方时
保留精确有理数；否则返回浮点根。
"""
function second_order_linear_closed_form(a::Integer, b::Integer, x0::Integer, x1::Integer)
    disc = a * a + 4b
    s = isqrt(disc)
    if s * s == disc
        r1, r2 = (a + s) // 2, (a - s) // 2
        A = (x1 - x0 * r2) // (r1 - r2)
        return r1, r2, A, x0 - A
    end
    r1 = (a + sqrt(Float64(disc))) / 2
    r2 = (a - sqrt(Float64(disc))) / 2
    A = (x1 - x0 * r2) / (r1 - r2)
    return r1, r2, A, x0 - A
end

# ---------------------------------------------------------------------------
# 帐篷映射（精确有理数）
# ---------------------------------------------------------------------------

"""帐篷映射，支持 `Rational` 精确运算；`x == 1//2` 时返回 `nothing`（与 Python 一致）。"""
function tent_map_rational(x::Rational, mu::Integer)
    half = 1 // 2
    x < half && return mu * x
    x > half && return mu * (1 - x)
    return nothing
end

# ---------------------------------------------------------------------------
# Holling–Tanner 不动点与雅可比
# ---------------------------------------------------------------------------

"""Holling–Tanner 模型在给定 `N` 时的全部不动点，按 SymPy `solve` 的顺序返回。

`dx = x(1-x/7) - (6/7)xy/(1+x)`，`dy = 0.2y(1-Ny/x)`；由 `y=0` 得 `(0,0)`、`(7,0)`，
由 `y=x/N` 得二次方程 `x² - 6(1-1/N)x - 7 = 0` 的两根。
"""
function holling_tanner_fixed_points(N::Float64)
    a = 6.0 * (1.0 - 1.0 / N)
    disc = a * a + 28.0
    xp = (a + sqrt(disc)) / 2
    xm = (a - sqrt(disc)) / 2
    return [(xm, xm / N), (xp, xp / N), (7.0, 0.0)]
end

"""Holling–Tanner 右端在 `(x, y, N)` 处的雅可比矩阵。"""
function holling_tanner_jacobian(x::Float64, y::Float64, N::Float64)
    omega = 6.0 / 7.0
    phi = 0.2
    return [
        1 - 2x / 7 - omega * y / (1 + x)^2  -omega * x / (1 + x)
        phi * N * y^2 / x^2                 phi - 2phi * N * y / x
    ]
end

# ---------------------------------------------------------------------------
# 幂级数
# ---------------------------------------------------------------------------

"""`x' + t x = t³, x(0)=1` 的幂级数系数 `a_0..a_{n-1}`（精确有理数）。

递推：`(k+1)a_{k+1} + a_{k-1} = δ_{k,3}`，`a_{-1}=0`。
"""
function power_series_coefficients(n::Integer)
    a = zeros(Rational{Int}, n)
    a[1] = 1
    for k in 0:(n - 2)
        rhs = k == 3 ? 1 : 0
        prev = k >= 1 ? a[k] : 0
        a[k + 2] = (rhs - prev) // (k + 1)
    end
    return a
end

"""同一方程解析解 `x(t) = t² - 2 + 3exp(-t²/2)` 的前 `n` 个幂级数系数。"""
function analytic_solution_coefficients(n::Integer)
    a = zeros(Rational{Int}, n)
    fact = 1
    for m in 0:((n - 1) ÷ 2)
        m > 0 && (fact *= m)
        k = 2m
        coeff = 3 * (-1)^m // (2^m * fact)
        m == 0 && (coeff += -2)
        m == 1 && (coeff += 1)
        a[k + 1] = coeff
    end
    return a
end

# ---------------------------------------------------------------------------
# 理想运算（DynamicPolynomials / Groebner）
# ---------------------------------------------------------------------------

"""字典序 Groebner 基；`vars` 指定变量顺序，缺省时从多项式推断。"""
function groebner_lex(polys; vars=nothing)
    vs = vars === nothing ? collect(union([variables(p) for p in polys]...)) : collect(vars)
    return groebner(polys; ordering=Lex(vs...))
end

"""多除式约化，返回 `(商式数组, 余式)`；语义等同 `sympy.reduced`。"""
polynomial_divrem(f, polys) = divrem(f, polys)

"""多项式 S-多项式：`lcm(LM(f), LM(g)) * (f/LT(f) - g/LT(g))`，字典序。

等价于 `(lcm/LM_f)*f/LC_f - (lcm/LM_g)*g/LC_g`，全程精确有理运算。
"""
function s_polynomial(f, g)
    lf, lg = leading_monomial(f), leading_monomial(g)
    m = lcm(lf, lg)
    scaled(f, m, lm) = map_coefficients(c -> c // leading_coefficient(f), f) * div(m, lm)
    return scaled(f, m, lf) - scaled(g, m, lg)
end

"""取单项式 `m` 的系数；不存在时返回 0。避免依赖未直接声明的 MultivariatePolynomials。"""
function poly_coeff(p, m)
    cs = coefficients(p)
    isempty(cs) && return 0
    # 单项式可能只携带实际出现的变量，按 p 的变量表补齐指数向量。
    pv = variables(p)
    target = zeros(Int, length(pv))
    for (v, e) in zip(variables(m), exponents(m))
        idx = findfirst(==(v), pv)
        idx === nothing || (target[idx] = e)
    end
    for (mm, c) in zip(monomials(p), cs)
        exponents(mm) == target && return c
    end
    return zero(cs[1])
end

"""取多项式常数项。"""
function constant_coeff(p)
    cs = coefficients(p)
    isempty(cs) && return 0
    for (m, c) in zip(monomials(p), cs)
        all(iszero, exponents(m)) && return c
    end
    return zero(cs[1])
end

"""把有理系数多项式整数化（乘分母最小公倍数）。"""
function integerize(p)
    cs = coefficients(p)
    isempty(cs) && return p
    d = lcm([denominator(c) for c in cs]...)
    return d == 1 ? p : d * p
end

"""SymPy 风格打印多项式：`5970075*x + 160356*y**10 - 162599547*y**6`。"""
function sympy_poly_string(p)
    vs = variables(p)
    isempty(vs) && return string(coefficients(p)[1])
    # 按指数向量字典序降序排列（x ≻ y ≻ z），与 SymPy 打印顺序一致。
    items = [(exponents(m), c) for (m, c) in zip(monomials(p), coefficients(p)) if !iszero(c)]
    sort!(items; by = t -> Tuple(t[1]), rev = true)
    parts = String[]
    for (exps, c) in items
        factors = String[]
        for i in eachindex(vs)
            exps[i] == 0 && continue
            push!(factors, exps[i] == 1 ? string(vs[i]) : "$(vs[i])**$(exps[i])")
        end
        mono = isempty(factors) ? "1" : join(factors, "*")
        neg = c < 0
        ac = neg ? -c : c
        cstr = if ac == 1
            ""
        elseif ac isa Rational
            denominator(ac) == 1 ? "$(numerator(ac))*" : "$(numerator(ac))/$(denominator(ac))*"
        else
            "$ac*"
        end
        body = mono == "1" ? (isempty(cstr) ? "1" : cstr[1:end-1]) : cstr * mono
        if isempty(parts)
            push!(parts, neg ? "-$body" : body)
        else
            push!(parts, neg ? "- $body" : "+ $body")
        end
    end
    isempty(parts) && return "0"
    return join(parts, " ")
end

"""按 SymPy 风格打印 `reduced` 的结果 `(Q, r)`。"""
function sympy_reduced_string(qs, r)
    qstr = "[" * join([sympy_poly_string(q) for q in qs], ", ") * "]"
    return "($qstr, $(sympy_poly_string(r)))"
end

# ---------------------------------------------------------------------------
# 递归时滞分段函数与 Julia 集不稳定度
# ---------------------------------------------------------------------------

const POLY_RAT = Rational{Int}

"""以系数向量 `c`（`c[i]` 为 `t^(i-1)` 的系数）求多项式在 `t` 处的值。"""
poly_eval(c::Vector{POLY_RAT}, t::Number) = sum(c[i] * t^(i - 1) for i in eachindex(c))

"""返回 `p(t + s)` 的系数（二项式展开）。"""
function poly_shift(c::Vector{POLY_RAT}, s::Integer)
    out = zeros(POLY_RAT, length(c))
    for i in eachindex(c)
        k = i - 1
        for j in 0:k
            out[j + 1] += c[i] * binomial(k, j) * POLY_RAT(s)^(k - j)
        end
    end
    return out
end

"""多项式不定积分（常数项取 0）的系数。"""
poly_integrate(c::Vector{POLY_RAT}) =
    pushfirst!(POLY_RAT[c[i] / i for i in eachindex(c)], POLY_RAT(0))

"""递归时滞方程 `x_j(t) = x_{j-1}(j-1) - ∫_{j-1}^t x_{j-1}(ξ-1) dξ` 的各段系数。

`coeffs[j+1]` 即 `x_j(t)` 的系数，`j = 0, …, tmax`。用有理数递推，
避免符号积分依赖；结果与 SymPy 的逐段积分完全一致。
"""
function piecewise_time_coefficients(tmax::Integer=10)
    polys = Vector{Vector{POLY_RAT}}([[POLY_RAT(1)]])
    for j in 1:tmax
        prev = polys[end]
        at_lower = poly_eval(prev, j - 1)
        integ = poly_integrate(poly_shift(prev, -1))
        integ_lower = poly_eval(integ, j - 1)
        cur = POLY_RAT[-v for v in integ]
        cur[1] += at_lower + integ_lower
        push!(polys, cur)
    end
    return polys
end

"""返回可调用的分段函数列表（对应 Python `build_piecewise_time_lambdas`）。"""
function piecewise_time_functions(tmax::Integer=10)
    coeffs = piecewise_time_coefficients(tmax)
    return [t -> Float64(poly_eval(coeffs[j + 1], t)) for j in 0:tmax]
end

"""Julia 集示例中的稳定度 `2·|0.5 + √(0.25 − (a + b·i))|`。"""
julia_unstable_measure(a::Real, b::Real) = 2 * abs(0.5 + sqrt(complex(0.25 - (a + b * im))))
