# 多元多项式约化（对应 python/sympy/polynomial.py）。
using Dynamics
using DynamicPolynomials

@polyvar x y z monomial_order=LexOrder
f = x^4 + y^4 + z^4

println(sympy_reduced_string(polynomial_divrem(f, [x^2 + y, z^2 * y - 1, y - z^2])...))
println(sympy_reduced_string(polynomial_divrem(f, [y - z^2, z^2 * y - 1, x^2 + y])...))
