# Lotka–Volterra 不动点与雅可比（对应 python/sympy/eq_lotka_fixed.py）。
using Symbolics

@variables β γ c d

# 把 Symbolics 打印整理成 SymPy 风格：(-d*γ) / c → -d*γ/c（保留 sqrt 内部括号）。
function sympy_expr(e)
    s = replace(string(e), " " => "")
    s = replace(s, r"\(([^()]*)\)/" => s"\1/")
    return replace(s, r"^\(([^()]*)\)$" => s"\1")
end

function sympy_matrix(M)
    rows = ["[" * join([sympy_expr(M[i, j]) for j in axes(M, 2)], ", ") * "]" for i in axes(M, 1)]
    return "Matrix([" * join(rows, ", ") * "])"
end

cases = [
    ((0, 0), [β 0; 0 -d], [β, -d]),
    ((d / c, β / γ), [0 -d * γ / c; c * β / γ 0], [-sqrt(-d * β), sqrt(-d * β)]),
]

for (point, jac, eigvals) in cases
    println("point=($(sympy_expr(point[1])), $(sympy_expr(point[2])))")
    println("jacobian=")
    println(sympy_matrix(jac))
    println("eigenvalues=")
    println("[" * join([sympy_expr(v) for v in eigvals], ", ") * "]")
end
