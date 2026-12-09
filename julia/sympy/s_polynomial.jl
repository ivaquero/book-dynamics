# S-多项式
using Dynamics
using DynamicPolynomials

@polyvar x y z monomial_order=LexOrder

f = x - 13 * y^2 - 12 * z^3
g = x^2 - x * y + 92 * z

println(sympy_poly_string(s_polynomial(f, g)))
