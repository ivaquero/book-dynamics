# 幂级数解与解析解对比（对应 python/sympy/series.py）。
# Python 侧调用 plt.show()；这里输出同样的符号表达式并保存 SVG。
using Dynamics
using CairoMakie

ratstr(c::Rational) = denominator(c) == 1 ? string(numerator(c)) : "$(numerator(c))/$(denominator(c))"

function term_str(c::Rational{Int}, k::Int)
    k == 0 && return ratstr(c)
    num, den = numerator(c), denominator(c)
    base = k == 1 ? "t" : "t**$k"
    a = abs(num)
    body = if den == 1
        a == 1 ? base : "$a*$base"
    else
        a == 1 ? "$base/$den" : "$a*$base/$den"
    end
    return (num < 0 ? "-" : "") * body
end

function series_expr(a::Vector{Rational{Int}})
    terms = String[]
    for (i, c) in enumerate(a)
        iszero(c) && continue
        push!(terms, term_str(c, i - 1))
    end
    reverse!(terms)  # SymPy 按幂次降序打印
    parts = String[]
    for (i, s) in enumerate(terms)
        if i == 1
            push!(parts, s)
        else
            push!(parts, startswith(s, "-") ? "- " * s[2:end] : "+ " * s)
        end
    end
    return join(parts, " ")
end

a_series = power_series_coefficients(8)
println("Eq(x(t), $(series_expr(a_series)))")
println("Eq(x(t), t**2 - 2 + 3*exp(-t**2/2))")

t = range(0, 5; length=1000)
xs = [evalpoly(ti, Float64.(a_series)) for ti in t]
xa = [ti^2 - 2 + 3exp(-ti^2 / 2) for ti in t]

fig = Figure(size=(520, 380))
ax = Axis(fig[1, 1]; xlabel="t", ylabel="x")
lines!(ax, t, xs; label="Truncated series")
lines!(ax, t, xa; label="Analytic")
axislegend(ax; position=:rt)
Dynamics.save(fig, "series-ode")
