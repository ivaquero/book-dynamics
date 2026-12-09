# Buchberger 算法：字典序 Gröbner 基（对应 python/sympy/groebner.py）。
using Dynamics
using DynamicPolynomials

@polyvar x y monomial_order=LexOrder

polys = [x + y^2 - x^3, 4x^3 - 12x * y^2 + x^4 + 2x^2 * y^2 + y^4]
G = groebner_lex(polys; vars=[x, y])

# Groebner.jl 先返回仅含 y 的生成元；SymPy 先打印含 x 的线性生成元。
g1, g2 = integerize(G[2]), integerize(G[1])
println("GroebnerBasis([$(sympy_poly_string(g1)), $(sympy_poly_string(g2))], x, y, domain='ZZ', order='lex')")
