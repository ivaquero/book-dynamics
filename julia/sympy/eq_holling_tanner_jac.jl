# Holling–Tanner 模型不动点、雅可比与特征值（对应 python/sympy/eq_holling_tanner_jac.py）。
# Python 侧还输出特征向量；这里保留 point / jac / eigenvals，数值与 SymPy 一致。
using Dynamics
using LinearAlgebra
using Printf

function symnum(x::Float64)
    isinteger(x) && return @sprintf("%.14f", x)  # SymPy Float(7.0) 打印为 7.00000000000000
    return @sprintf("%.15g", x)
end
function symnum(z::Complex{Float64})
    r, i = real(z), imag(z)
    iszero(i) && return symnum(r)
    sign = i < 0 ? "-" : "+"
    return "$(symnum(r)) $sign $(symnum(abs(i)))*I"
end

function sympy_matrix(M)
    rows = ["[" * join([symnum(M[i, j]) for j in axes(M, 2)], ", ") * "]" for i in axes(M, 1)]
    return "Matrix([" * join(rows, ", ") * "])"
end

function result_for(N::Float64)
    entries = String[]
    for (x, y) in holling_tanner_fixed_points(N)
        J = holling_tanner_jacobian(x, y, N)
        vals = eigvals(J)
        push!(entries,
            "{'point': ($(symnum(x)), $(symnum(y))), 'jac': $(sympy_matrix(J)), " *
            "'eigenvals': [$(join([symnum(v) for v in vals], ", "))]}")
    end
    return "[" * join(entries, ", ") * "]"
end

println(result_for(0.5))
println(result_for(1.0))
