# 一阶线性差分 x(n+1) = 1.03 x(n), x(0) = 10000（对应 python/sympy/eq_diff_1st.py）。
using Dynamics

a, x0 = 103 // 100, 10000
x5 = x0 * a^5

function commafy(n::Integer)
    s = string(n)
    io = IOBuffer()
    for (i, ch) in enumerate(s)
        (i > 1 && (length(s) - i + 1) % 3 == 0) && print(io, ",")
        print(io, ch)
    end
    String(take!(io))
end

println("x_n = $(x0)*$(Float64(a))**n")
println("x(5) = $(commafy(round(Int, Float64(x5))))")

# x_n = 10000*1.03**n
# x(5) = 11,593
